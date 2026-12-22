import logging
import os
from datetime import datetime
from enum import Enum
from pathlib import Path

from ttex.config import Config, ConfigurableObject
from ttex.config import ConfigurableObjectFactory as COF

from mating_kernel.exp.exp_step import (
    ExecutionConfig,
    ExperimentStep,
    ExperimentStepConfig,
)
from mating_kernel.tasks.batcher import Batcher, BatcherConfig
from mating_kernel.tasks.task import Task, TaskState
from mating_kernel.tasks.task_factory import TaskFactory
from mating_kernel.tasks.task_stats import get_task_df, get_task_stats
from mating_kernel.utils.execution_num import get_execution_num
from mating_kernel.utils.hash_dict import hash_dict
from mating_kernel.utils.log_level import set_log_level
from mating_kernel.exp.utils.create_script import ScriptGenerator
from mating_kernel.exp.slurm import SlurmConfig

logger = logging.getLogger(__name__)


class ExperimentMode(Enum):
    RUN = "run"
    STATE = "state"
    PLAN = "plan"


class ExperimentConfig(Config):
    def __init__(
        self,
        h_name: str,  # human readable name for the experiment
        out_dir: str | Path,  # output directory for the experiment
        exp_steps: list[ExperimentStepConfig],  # list of experiment steps
        default_log_level: int = 30,  # default logging level
        force_recompute: bool = False,  # whether to force recompute of the experiment
    ):
        # TODO: add classes as names?
        # Issue URL: https://github.com/TAI-src/jaix/issues/353
        super().__init__()
        self.h_name = h_name
        self.force_recompute = force_recompute
        self.out_dir = str(out_dir)
        self.default_log_level = default_log_level
        self.exp_steps = exp_steps


class Experiment(ConfigurableObject):
    config_class = ExperimentConfig

    def __init__(self, config: ExperimentConfig):
        super().__init__(config)
        self.exp_id = Experiment.get_exp_id(self.exp_steps)
        self.out_dir: Path = Path(self.out_dir) / self.h_name
        self.task_dir = self.out_dir / "tasks"
        self.results_dir = self.out_dir / "results"
        self.scripts_dir = self.out_dir / "scripts"
        self.log_dir = self.out_dir / "logs"

        self.exp_steps_instances: dict[str, tuple[ExperimentStep, ExecutionConfig]] = {}
        for exp_step_config in self.exp_steps:
            exp_step = COF.create(
                exp_step_config.experiment_step_class,
                exp_step_config.task_config,
                name=exp_step_config.name,
                exp_id=self.exp_id,
                exp_dir=self.results_dir,
            )
            if not exp_step.validate_exec_config(exp_step_config.exec_config):
                raise ValueError(
                    f"Invalid execution configuration for experiment step {exp_step.name}"
                )
            assert (
                exp_step.name not in self.exp_steps_instances
            ), f"Duplicate experiment step name: {exp_step.name}"
            self.exp_steps_instances[exp_step.name] = (
                exp_step,
                exp_step_config.exec_config,
            )

        # Initial validation done, set up folders for the experiment
        self._setup_dirs()
        logger.info(
            f"Initialized Experiment {self.h_name} with ID {self.exp_id}. Output directory: {self.out_dir}"
        )

    @staticmethod
    def get_exp_id(exp_steps: list[ExperimentStepConfig]) -> str:
        steps_dict = {
            exp_step_conf.name: exp_step_conf.task_config.to_hash()
            for exp_step_conf in exp_steps
        }
        return hash_dict(steps_dict)

    def _setup_dirs(self):
        os.makedirs(self.out_dir, exist_ok=True)
        os.makedirs(self.task_dir, exist_ok=True)
        os.makedirs(self.results_dir, exist_ok=True)
        os.makedirs(self.scripts_dir, exist_ok=True)
        os.makedirs(self.log_dir, exist_ok=True)

    def _task_dir(
        self,
        exp_step: ExperimentStep,
        increment: bool = False,
    ) -> Path:
        task_folder_name = f"{exp_step.name}_{exp_step.task_id}-"
        exec_num = get_execution_num(self.task_dir, f"{task_folder_name}")
        if (
            increment
        ):  # i.e., we are planning a new execution of this experiment step, so we need to increment the execution number
            exec_num += 1
        task_folder = self.task_dir / f"{task_folder_name}{exec_num}"
        return task_folder

    def run(
        self, mode: ExperimentMode, exp_step_name: str | None = None, **kwargs
    ) -> Path | str:
        # TODO: add kwargs and experiment-step specific execution parameters
        # Issue URL: https://github.com/TAI-src/jaix/issues/352

        # Identify the experiment step to run based on the provided name (if provided)
        exp_step = None
        exec_config = None
        if exp_step_name:
            if exp_step_name not in self.exp_steps_instances:
                raise ValueError(
                    f"Experiment step {exp_step_name} not found in the experiment."
                )
            else:
                exp_step, exec_config = self.exp_steps_instances[exp_step_name]
                set_log_level(exec_config.log_level, initial_setup=False)
        if (
            mode == ExperimentMode.PLAN
            and exp_step is not None
            and exec_config is not None
        ):
            if "python_path" not in kwargs or "script_path" not in kwargs:
                raise ValueError(
                    "python_path and script_path must be provided for planning an experiment step."
                )
            task_dir, num_batches = self.plan_step(
                exp_step, exec_config.batching_config, **kwargs
            )
            self.create_start_scripts(
                exp_step=exp_step,
                python_path=str(kwargs.get("python_path")),
                script_path=str(kwargs.get("script_path")),
                num_batches=num_batches,
                slurm_config=exec_config.slurm_config,
            )
            return task_dir

        elif mode == ExperimentMode.STATE:
            last_only = kwargs.get("last_only", True)
            return self.state(last_only=last_only)
        elif mode == ExperimentMode.RUN and exp_step is not None:
            batch_id = kwargs.get("batch_id", None)
            if batch_id is None:
                raise ValueError(
                    "batch_id must be provided for running an experiment step."
                )
            return self.execute_step(exp_step, batch_id=batch_id)
        else:
            raise ValueError(
                f"Invalid mode {mode} or experiment step name {exp_step_name} for running the experiment."
            )

    def create_start_scripts(
        self,
        exp_step: ExperimentStep,
        python_path: str,
        script_path: str,
        num_batches: int,
        slurm_config: SlurmConfig | None = None,
    ):
        start_command = f"PYTHONUNBUFFERED=1 {python_path} {script_path} --exp_step_name {exp_step.name} --mode {ExperimentMode.RUN.value}"
        local_script_path = self.scripts_dir / f"run_{exp_step.name}_local.sh"
        ScriptGenerator.generate_local_script(
            command=start_command,
            local_script_path=local_script_path,
            num_batches=num_batches,
        )
        if slurm_config is not None:
            slurm_script_path = self.scripts_dir / f"run_{exp_step.name}_slurm.sh"
            job_name = f"{self.h_name}_{exp_step.name}"
            ScriptGenerator.generate_slurm_script(
                command=start_command,
                slurm_script_path=slurm_script_path,
                config=slurm_config,
                job_name=job_name,
                log_dir=self.log_dir / job_name,
                num_batches=num_batches,
            )

    def plan_step(
        self,
        exp_step: ExperimentStep,
        batching_config: BatcherConfig,
    ) -> tuple[Path, int]:
        # TODO: potentially add more filter options for tasks later
        # Issue URL: https://github.com/TAI-src/jaix/issues/351
        last_task_dir = self._task_dir(exp_step, increment=False)
        if last_task_dir.exists() and not self.force_recompute:
            # This experiment step has been planned (and executed) before
            # We plan based on this to retain previous info
            # TODO: For now, the only failed state is TaskState.F, but we may want to add more failed states later. Filtering for TaskState.F is a temporary solution until we have a more robust way of handling failed tasks.
            # Issue URL: https://github.com/TAI-src/jaix/issues/350
            tasks = TaskFactory.from_dir(Task, last_task_dir, state=TaskState.F)
        else:
            # TODO: identify the correct experiment step for force_recompute
            # Issue URL: https://github.com/TAI-src/jaix/issues/349
            # plan all tasks for the experiment step
            tasks = exp_step.generate_tasks()
        # Create new task directory for this execution of the experiment step
        new_task_dir = self._task_dir(exp_step, increment=True)
        os.makedirs(new_task_dir, exist_ok=False)
        # Assign tasks to batches
        batches = Batcher.batch(tasks, batching_config)
        for task in tasks:
            task.plan(task_file=str(new_task_dir / f"{task.uid}.json"), commit=True)
        logger.info(
            f"Planned {len(tasks)} tasks for experiment step {exp_step.name} into {len(batches)} batches."
        )

        return new_task_dir, len(batches)

    def state(self, last_only: bool = True) -> Path | str:
        tasks = TaskFactory.from_dir(Task, self.task_dir)
        df = get_task_df(tasks, last_only=last_only)
        state_file = self.out_dir / f"exp_state_{datetime.now():%Y%m%d_%H%M%S}.csv"
        df.to_csv(state_file)
        # Describe the results
        exp_state_summary = get_task_stats(df)
        logger.info(f"Experiment State Summary:\n{exp_state_summary}")
        return state_file

    def execute_step(self, exp_step: ExperimentStep, batch_id: int) -> Path | str:
        """
        Execute a single step of the experiment plan.
        """
        task_dir = self._task_dir(exp_step)
        tasks = TaskFactory.from_dir(Task, task_dir, batch_id=batch_id)
        batch = exp_step.run_batch(tasks)
        completed_tasks = TaskFactory.filter_tasks(batch, state=TaskState.CD)
        logger.info(
            f"Completed {len(completed_tasks)} tasks out of {len(batch)} in batch {batch_id} for experiment step {exp_step.name}."
        )
        if len(completed_tasks) < len(batch):
            failed_tasks = TaskFactory.filter_tasks(batch, state=TaskState.F)
            logger.warning(
                f"{len(failed_tasks)} tasks failed in batch {batch_id} for experiment step {exp_step.name}."
            )
        return task_dir
