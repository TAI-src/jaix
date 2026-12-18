import json
from pathlib import Path
import logging
from mating_kernel.exp.tasks.task import Task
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
    def to_file(task: Task, file_path: str | Path) -> str | Path:
        """
        Write a Task to a JSON file.
        """
        data = task.model_dump(mode="json")  # TODO: potentially exclude
        Path(file_path).write_text(json.dumps(data, indent=2))
        logger.debug(f"Saved task {task.uid} to {file_path}")
        return file_path

    @staticmethod
    def from_dir(
        task_model, dir_path: str | Path, batch_id: int | None = None
    ) -> list[Task]:
        """
        Load a list of Tasks from a directory containing JSON files.
        """
        tasks = []
        dir_path = Path(dir_path)
        for file_path in dir_path.glob("*.json"):
            try:
                task = TaskFactory.from_file(task_model, file_path)
            except Exception as e:
                # TODO: specify the exception type and handle it appropriately
                logger.warning(f"Failed to load task from {file_path}: {e}")
                continue
            if batch_id is not None and task.batch_id != batch_id:
                continue  # Skip tasks that don't match the specified batch_id

            tasks.append(task)
        logger.debug(f"Loaded {len(tasks)} tasks from {dir_path}")
        return tasks

    @staticmethod
    def sweep_suite(task: Task, suite_config: MKSuiteConfig) -> list[Task]:
        """
        For each Problem in a suite, create a new Task with the same settings as the original Task.
        """
        suite = MKSuite(suite_config)
        task_data = task.model_dump(mode="json")
        task_list = []
        for pinfo in suite.problem_info_list:
            new_task_data = {**task_data, "pid": pinfo.uuid}
            problem_task = Task.model_validate(new_task_data)
            task_list.append(problem_task)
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
        task_data = task.model_dump(mode="json")
        for s in seeds:
            task = Task.model_validate({**task_data, "seed": int(s)})
            task_list.append(task)
        return task_list
