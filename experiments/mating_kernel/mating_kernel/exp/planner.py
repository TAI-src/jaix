from ttex.config import Config, ConfigurableObject
from ttex.config import ConfigurableObjectFactory as COF
from mating_kernel.exp.exp_step import (
    ExecutionConfig,
    ExperimentStep,
    ExperimentStepConfig,
)
from pathlib import Path
import os
from mating_kernel.exp.tasks.task_factory import TaskFactory
from mating_kernel.exp.tasks.batcher import Batcher, BatcherConfig
from mating_kernel.exp.utils.hash import hash_dict
import shutil
from mating_kernel.exp.utils.task import Task, TaskState
from mating_kernel.exp.slurm.create_scripts import ScriptGenerator
import logging
import pandas as pd
import time

logger = logging.getLogger(__name__)


class ExperimentConfig(Config):
    def __init__(
        self,
        h_name: str,  # human readable name for the experiment
        out_dir: str | Path,  # output directory for the experiment
        exp_steps: list[ExperimentStepConfig],  # list of experiment steps
        force_recompute: bool = False,  # whether to force recompute of the experiment
        slurm: bool = False,  # whether to use slurm for execution
    ):
        # TODO: add classes as names?
        super().__init__()
        self.h_name = h_name
        self.force_recompute = force_recompute
        self.out_dir = Path(out_dir)
        self.exp_steps = exp_steps
        self.slurm = slurm


class Experiment(ConfigurableObject):
    config_class = ExperimentConfig

    def __init__(self, config: ExperimentConfig):
        super().__init__(config)
        steps_dict = {
            exp_step_conf.name: exp_step_conf.task_config.to_hash()
            for exp_step_conf in self.exp_steps
        }
        self.exp_id = hash_dict(steps_dict)
        self.out_dir = Path(self.out_dir) / self.h_name
        os.makedirs(self.out_dir, exist_ok=False)
        # TODO: check unique exp_id

    def setup(self):
        """
        Setup the experiment plan.
        """
        # TODO: Make all the folders etc
        for step_name, step_config in self.experiment_steps.items():
            step_config.validate_exec_config()
            # TODO: make the tasks and record the state
            step_config.setup()  # TODO: this must include generating the script

    def get_all_tasks(self, exp_step: ExperimentStep) -> list[Task]:
        tasks = exp_step.generate_tasks()
        # sweep over suite if needed
        if exp_step.mk_suite_config is not None:
            tasks = [
                TaskFactory.sweep_suite(task, exp_step.mk_suite_config)
                for task in tasks
            ]
        # Seed and repeat tasks according to the reps in the task config
        tasks = [
            TaskFactory.sweep_seeds(task, exp_step.seed, exp_step.reps)
            for task in tasks
        ]
        return tasks

    def filter_tasks(
        self,
        exp_step: ExperimentStep,
        tasks: list[Task],
        force_recompute: bool = False,
    ) -> list[Task]:

        os.makedirs(exp_step.out_dir, exist_ok=True)
        registered_tasks = []
        skipped_tasks = []
        for task in tasks:
            # check if there is already a task file for this task
            existing_tasks = TaskFactory.from_dir(Task, task.out_dir)
            if len(existing_tasks) == 1:
                if (
                    existing_tasks[0].uid != task.uid
                ):  # Task file exists but does not match the expected task id
                    raise ValueError(
                        f"Existing task file {existing_tasks[0].uid} does not match expected task id {task.uid}."
                    )
                if (
                    existing_tasks[0].state == TaskState.CD and not force_recompute
                ):  # Task is already completed, skip it
                    skipped_tasks.append(task.uid)
                    continue
                else:
                    shutil.rmtree(task.out_dir, ignore_errors=True)
            elif (
                len(existing_tasks) > 1
            ):  # More than one task file found for this task, something went wrong
                raise ValueError(
                    f"Multiple existing tasks found for {task.uid} in {task.out_dir}. This should not happen."
                )

            registered_tasks.append(task)

        logger.info(
            f"Registered {len(registered_tasks)} tasks for experiment step {exp_step.name}."
        )
        logger.info(
            f"Skipped {len(skipped_tasks)} tasks for experiment step {exp_step.name} because they were already completed."
        )
        logger.debug(f"Skipped tasks: {skipped_tasks}")

        return registered_tasks

    def batch_tasks(
        self, tasks: list[Task], batching_config: BatcherConfig
    ) -> list[list[Task]]:
        # Now batch the tasks according to the batching config
        batches = Batcher.batch(tasks, batching_config)
        for batch_id, batch in enumerate(batches):
            for task in batch:
                os.makedirs(task.out_dir, exist_ok=False)
                TaskFactory.to_file(task, task.out_dir / f"task_{task.uid}.json")
        return batches

    def _prep_exp_step(self, exp_step_conf: ExperimentStepConfig) -> ExperimentStep:
        exp_step_out_dir = self.out_dir / exp_step_conf.name
        exp_step = COF.create(
            exp_step_conf.experiment_step_class,
            exp_step_conf.task_config,
            exp_step_conf.name,
            self.exp_id,
            exp_step_out_dir,
        )
        exp_step.validate_exec_config(exp_step_conf.exec_config)
        return exp_step

    def plan(self, **kwargs):
        # TODO: Generate the plan for the experiment
        # check what exists yet and what needs to be done
        for exp_step_conf in self.exp_steps:
            exp_step = self._prep_exp_step(exp_step_conf)
            tasks = self.get_all_tasks(exp_step)

            tasks = self.filter_tasks(exp_step, tasks)
            batches = self.batch_tasks(
                exp_step, exp_step_conf.exec_config.batching_config
            )
            ScriptGenerator.create_start_scripts(
                config_path="",  # TODO: pass the config path here
                exp_step=exp_step,
                n_batches=len(batches),
                slurm=exp_step_conf.exec_config.slurm,
                **kwargs,
            )

    def check(self):
        results = []
        for exp_step_conf in self.exp_steps:
            exp_step = self._prep_exp_step(exp_step_conf)
            tasks = TaskFactory.from_dir(Task, exp_step.out_dir)
            for task in tasks:
                results.append(
                    {
                        "exp_step": exp_step.name,
                        "task_id": task.uid,
                        "state": task.state,
                        "duration": task.time_taken,
                        "slurm_id": task.slurm_id,
                    }
                )
            if exp_step_conf.exec_config.slurm:
                # TODO: check the slurm sacct for the tasks and update their state accordingly
                pass
        df = pd.DataFrame(results)
        # Describe the results
        exp_step_summary = df.groupby("exp_step").agg(
            number_of_tasks=("task_id", "count"),
            completed_tasks=("state", lambda x: (x == TaskState.CD).sum()),
            planned_tasks=("state", lambda x: (x == TaskState.PL).sum()),
            missing_tasks=(
                "state",
                lambda x: (~x.isin([TaskState.CD, TaskState.PL])).sum(),
            ),
            average_duration=("duration", "mean"),
        )
        logger.info(f"Experiment Summary:\n{exp_step_summary}")
        summary_file = f"experiment_summary_{time.time()}.csv"
        df.to_csv(self.out_dir / summary_file, index=False)

    def execute_step(self, step_name: str, batch_id: int, **kwargs):
        """
        Execute a single step of the experiment plan.
        """
        for exp_step_conf in self.exp_steps:
            if exp_step_conf.name != step_name:
                continue
            exp_step_out_dir = self.out_dir / exp_step_conf.name
            exp_step = self._prep_exp_step(exp_step_conf)
            tasks = TaskFactory.from_dir(
                Task, exp_step.out_dir, batch_id=batch_id
            )  # Load existing tasks from the directory
            exp_step.run_batch(tasks, **kwargs)  # Run the batch of tasks
