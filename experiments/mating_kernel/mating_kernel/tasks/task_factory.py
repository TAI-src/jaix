import json
import logging
import os
from pathlib import Path

import numpy as np
from mating_kernel.problems.mk_suite import MKSuite, MKSuiteConfig
from mating_kernel.tasks.task import Task
from pydantic import ValidationError

logger = logging.getLogger(__name__)


class TaskFactory:
    task_file_format = "json"

    @staticmethod
    def from_file(task_model: type[Task], file_path: str | Path) -> Task:
        """
        Load a Task from a JSON file.
        """
        file_path = Path(file_path)
        if not file_path.exists():
            raise FileNotFoundError(f"File {file_path} does not exist.")
        data = json.loads(Path(file_path).read_text())
        task = task_model.model_validate(data)
        logger.debug(f"Loaded task {data.get('uid', 'unknown')} from {file_path}")
        return task

    @classmethod
    def to_file(cls, task: Task, file_path: str | Path) -> str | Path:
        """
        Write a Task to a JSON file.
        """
        file_path = Path(file_path)
        os.makedirs(file_path.parent, exist_ok=True)
        if cls.task_file_format != "json":
            raise NotImplementedError(
                f"Task file format {cls.task_file_format} not supported."
            )
        else:  # JSON format
            data = task.model_dump(mode="json")
            file_path.write_text(json.dumps(data, indent=2))
        logger.debug(f"Saved task {task.uid} to {file_path}")
        return file_path

    @staticmethod
    def filter_tasks(tasks: list[Task], **kwargs) -> list[Task]:
        """
        Filter a list of Tasks based on specified criteria.
        The criteria are provided as keyword arguments,
        where the key is the attribute name and the value is the expected value for that attribute.

        Only returns tasks that match all specified criteria.
        """
        filtered_tasks = []
        for task in tasks:
            skip_task = False
            for key, value in kwargs.items():
                if getattr(task, key, None) != value:
                    skip_task = True
                    break  # Skip tasks that don't match the specified criteria
            if not skip_task:
                filtered_tasks.append(task)
        logger.debug(
            f"Filtered {len(filtered_tasks)} tasks from {len(tasks)} based on criteria."
        )
        return filtered_tasks

    @classmethod
    def from_dir(
        cls, task_model: type[Task], dir_path: str | Path, **kwargs
    ) -> list[Task]:
        """
        Load a list of Tasks from a directory containing JSON files.
        """
        tasks = []
        dir_path = Path(dir_path)
        for file_path in dir_path.rglob(f"*.{cls.task_file_format}"):
            try:
                task = cls.from_file(task_model, file_path)
            except ValidationError as e:
                logger.debug(
                    f"Failed to validate task data from {file_path}: {e}. Probably not a valid task file. Skipping."
                )
                continue
            tasks.append(task)
        tasks = cls.filter_tasks(tasks, **kwargs)
        logger.debug(f"Loaded {len(tasks)} tasks from {dir_path}")
        return tasks

    @staticmethod
    def sweep_suite(task: Task, suite_config: MKSuiteConfig) -> list[Task]:
        """
        For each Problem in a suite, create a new Task with the same settings as the original Task.
        """
        suite = MKSuite(suite_config)
        task_list = []
        for pinfo in suite.problem_info_list:
            new_task = task.model_copy(deep=True)
            new_task.pid = pinfo.uuid
            new_task.pinfo = pinfo
            task_list.append(new_task)
        return task_list

    @staticmethod
    def sweep_seeds(task: Task, seed: int | None = None, reps: int = 1) -> list[Task]:
        """
        Create a list of Tasks with different seeds based on the original Task.
        """
        seed = task.seed if task.seed is not None else seed
        rng = np.random.default_rng(seed)
        seeds = rng.integers(low=0, high=2**32 - 1, size=reps)
        task_list = []
        for s in seeds:
            new_task = task.model_copy(deep=True)
            new_task.seed = int(s)
            task_list.append(new_task)
        return task_list
