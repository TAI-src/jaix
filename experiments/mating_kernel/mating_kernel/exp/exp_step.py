import logging
import os
import time
from pathlib import Path

from ttex.config import Config, ConfigurableObject

from mating_kernel.exp.slurm import SlurmConfig
from mating_kernel.problems.mk_suite import MKSuiteConfig
from mating_kernel.tasks.batcher import BatcherConfig
from mating_kernel.tasks.task import Task, TaskState
from mating_kernel.tasks.task_factory import TaskFactory
from mating_kernel.utils.hash_dict import hash_dict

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

    def __init__(
        self,
        config: TaskConfig,
        name: str,
        exp_id: str,
        exp_dir: str | Path,
    ):
        self.name = name
        super().__init__(config)
        self.task_id = config.to_hash()
        self.exp_id = exp_id
        self.exp_dir = Path(exp_dir)

    def validate_exec_config(self, exec_config: ExecutionConfig) -> bool:
        raise NotImplementedError(
            "Not implemented: ExperimentStep.validate_exec_config() must be implemented in subclasses."
        )

    def task_work_dir(self, task: Task) -> Path:
        raise NotImplementedError(
            "Not implemented: ExperimentStep.task_work_dir() must be implemented in subclasses."
        )

    def _generate_tasks(self) -> list[Task]:
        """
        Can be overridden in subclasses to generate multiple tasks for a single experiment step.
        """
        task = Task(
            task_id=self.task_id,
            exp_id=self.exp_id,
            seed=self.seed,
            exp_step_name=self.name,
        )
        return [task]

    def generate_tasks(self) -> list[Task]:
        """
        Generate a list of tasks for the experiment step.
        """
        tasks = self._generate_tasks()
        if self.mk_suite_config is not None:
            tasks = [
                tlist
                for task in tasks
                for tlist in TaskFactory.sweep_suite(task, self.mk_suite_config)
            ]
        if self.reps > 1:
            tasks = [
                tlist
                for task in tasks
                for tlist in TaskFactory.sweep_seeds(task, self.reps)
            ]
        for i, task in enumerate(tasks):
            task.task_pos = i
            task.work_dir = self.task_work_dir(task)

        return tasks

    def run_batch(self, batch: list[Task], **kwargs) -> list[Task]:
        """
        Run a list of tasks and return a list of lists of file names.
        """
        logger.info(f"Running batch of {len(batch)} tasks.")
        for task in batch:
            task = self.run_task(task, **kwargs)
        return batch

    def _run_task(self, task: Task, **kwargs) -> list[str | Path]:
        """
        Need to be implemented in subclasses. This method should contain the logic to run a single task.
        """
        raise NotImplementedError(
            "Not implemented: ExperimentStep._run_task() must be implemented in subclasses."
        )

    def run_task(self, task: Task, **kwargs) -> Task:
        """
        Run a single task and return a list of file names.
        """
        # TODO: Add interrupt logic
        # Issue URL: https://github.com/TAI-src/jaix/issues/344
        if task.work_dir is None:
            raise ValueError(
                "Task work_dir is not set. Please set it before running the task."
            )
        if task.task_file is None:
            raise ValueError(
                "Task task_file is not set. Please set it before running the task."
            )
        logger.info(f"Running task {task.uid} with seed {task.seed}.")
        os.makedirs(task.work_dir, exist_ok=True)
        # if we are on slurm, we can also set the id
        task.slurm_id = os.getenv("SLURM_JOB_ID", None)
        task.start_time = time.perf_counter()
        task.state = TaskState.R
        task.commit()
        try:
            task_files = self._run_task(task, **kwargs)
            task.state = TaskState.CD
            task.out_files = task_files
        except RuntimeError as e:
            logger.error(f"Task {task.uid} failed with error: {e}")
            task.out_files = []
            task.state = TaskState.F
        except Exception as e:
            logger.error(f"Task {task.uid} failed with unexpected error: {e}")
            task.out_files = []
            task.state = TaskState.F
            raise
        finally:
            task.end_time = time.perf_counter()
            task.seconds_taken = task.end_time - task.start_time
            task.commit()
        return task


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
