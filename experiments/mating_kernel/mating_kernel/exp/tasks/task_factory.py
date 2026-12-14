import json
from pathlib import Path
import logging
from mating_kernel.exp.tasks.task import Task, ProblemTask, SeededTask
from mating_kernel.problems.problem_info import ProblemInfo
from mating_kernel.exp.tasks.suite_config import MKSuite, MKSuiteConfig
import numpy as np

logger = logging.getLogger(__name__)


class TaskFactory:
    @staticmethod
    def from_file(task_model, file_path: str | Path) -> Task:
        """
        Load a Task from a JSON file.
        """
        data = json.loads(Path(file_path).read_text())
        logger.debug(f"Loaded task {data.get('uid', 'unknown')} from {file_path}")
        return task_model.model_validate(data)  # TODO: potentially exclude

    @staticmethod
    def to_file(task: Task, file_path: str | Path) -> None:
        """
        Write a Task to a JSON file.
        """
        data = task.model_dump(mode="json")  # TODO: potentially exclude
        Path(file_path).write_text(json.dumps(data, indent=2))
        logger.debug(f"Saved task {task.uid} to {file_path}")

    @staticmethod
    def from_config(config) -> list[Task]:
        """
        Create a list of Tasks from a configuration object.
        """
        # TODO: implement this method to create tasks based on the provided configuration
        # TODO: also add sacct to remove ones that are already done (optionally, if not to recompute)
        raise NotImplementedError("TaskFactory.from_config() is not implemented yet.")

    @staticmethod
    def from_sacct(sacct_path: str | Path, filter_state: int | None) -> list[Task]:
        """
        Load a list of Tasks from a sacct output file.
        """
        # load the sacct output csv
        file_path = Path(sacct_path)
        # TODO:implement reading and checking
        #

    @staticmethod
    def sweep_suite(task: Task, suite_config: MKSuiteConfig) -> list[ProblemTask]:
        """
        For each Problem in a suite, create a new Task with the same settings as the original Task.
        """
        suite = MKSuite(suite_config)
        task_data = task.model_dump(mode="json")
        task_list = []
        for pinfo in suite.problem_info_list:
            task_update = {
                "pinfo": pinfo.model_dump(mode="json"),
                "suite_config": suite_config.to_dict(),
            }
            new_task_data = {**task_data, **task_update}
            problem_task = ProblemTask.model_validate(new_task_data)
            task_list.append(problem_task)
        return task_list

    @staticmethod
    def sweep_seeds(task: Task, reps: int = 1, seed: int | None = None) -> list[Task]:
        """
        Create a list of Tasks with different seeds based on the original Task.
        """
        rng = np.random.default_rng(seed)
        seeds = rng.integers(low=0, high=2**32 - 1, size=reps)
        task_list = []
        task_data = task.model_dump(mode="json")
        for s in seeds:
            task = Task.model_validate({**task_data, "seed": int(s)})
            task_list.append(task)
        return task_list
