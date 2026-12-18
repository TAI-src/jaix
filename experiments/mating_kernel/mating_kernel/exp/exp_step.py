from abc import ABC
from mating_kernel.exp.tasks.task_factory import TaskFactory
from mating_kernel.exp.utils.task import Task
from ttex.config import Config, ConfigurableObject
import argparse
from mating_kernel.exp.utils.hash import hash_dict
from mating_kernel.exp.utils.mk_suite import MKSuiteConfig
import time
from mating_kernel.exp.utils.task import TaskState
from pathlib import Path
from mating_kernel.exp.slurm.create_scripts import SlurmConfig
from mating_kernel.exp.tasks.batcher import BatcherConfig
import os
import logging

logger = logging.getLogger(__name__)


class ExecutionConfig(Config):
    def __init__(
        self,
        batching_config: BatcherConfig,
        slurm_config: SlurmConfig | None = None,
        log_level: int = 40,  # logging level
    ):
        super().__init__()
        self.batching_config = batching_config
        self.slurm_config = slurm_config
        self.log_level = log_level


class TaskConfig(Config):
    def __init__(
        self, seed: int, mk_suite_config: MKSuiteConfig | None = None, reps: int = 1
    ):
        super().__init__()
        self.seed = seed
        self.reps = reps
        self.mk_suite_config = mk_suite_config

    def to_hash(self) -> str:
        conf_dict = self.to_dict()
        return hash_dict(conf_dict)


class ExperimentStep(ConfigurableObject):
    config_class = TaskConfig

    def __init__(self, config: TaskConfig, name: str, exp_id: str, out_dir: str | Path):
        self.name = name
        super().__init__(config)
        self.task_id = config.to_hash()
        self.exp_id = exp_id
        self.out_dir = Path(out_dir)

    def validate_exec_config(self, exec_config: ExecutionConfig):
        raise NotImplementedError(
            "Not implemented: ExperimentStep.validate_exec_config() must be implemented in subclasses."
        )

    def generate_tasks(self) -> list[Task]:
        """
        Generate a list of tasks for the experiment step.
        """
        task = Task(
            task_id=self.task_id,
            exp_id=self.exp_id,
            seed=self.task_config.seed,
            exp_step_dir=self.out_dir,
        )
        return [task]

    def run_batch(self, batch: list[Task], **kwargs) -> list[str | Path]:
        """
        Run a list of tasks and return a list of lists of file names.
        """
        output_files = []
        for task in batch:
            # if we are on slurm, we can also set the id
            task.slurm_id = os.getenv("SLURM_JOB_ID", None)
            task.start_time = time.time()
            try:
                task_files = self.run_task(task, **kwargs)
            except Exception as e:
                # TODO: Make specific exception handling and logging
                logger.error(f"Task {task.uid} failed with error: {e}")
                task_files = None
            task.end_time = time.time()
            task.time_taken = task.end_time - task.start_time
            task.out_files = task_files
            task.state = TaskState.CD if task_files else TaskState.F
            task_file = TaskFactory.to_file(
                task, kwargs.get("out_dir") / task.uid / f"task_{task.uid}.json"
            )
            output_files.append(task_file)
        if len(output_files) != len(batch):
            raise ValueError(
                f"Number of output files {len(output_files)} does not match number of tasks {len(batch)}."
            )
        return output_files

    def run_task(self, task: Task, **kwargs) -> list[str | Path]:
        """
        Run a single task and return a list of file names.
        """
        # TODO: Add interrupt logic
        raise NotImplementedError(
            "ExperimentStep cls must implement the run_task() method to run a single task."
        )


class ExperimentStepConfig(Config):
    def __init__(
        self,
        name: str,
        experiment_step_class: type[ExperimentStep],
        exec_config: ExecutionConfig,
        task_config: TaskConfig,
    ):
        super().__init__()
        self.name = name
        self.experiment_step_class = experiment_step_class
        self.exec_config = exec_config
        self.task_config = task_config
