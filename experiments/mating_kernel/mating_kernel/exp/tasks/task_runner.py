from abc import ABC
from mating_kernel.exp.tasks.task import Task
from mating_kernel.exp.tasks.task_factory import TaskFactory
from pathlib import Path


class TaskRunner(ABC):

    @classmethod
    def _run(cls, task: Task, out_dir: str | Path, **kwargs) -> list[str]:
        raise NotImplementedError(
            "Not implemented: TaskRunner._run() must be implemented in subclasses."
        )

    @staticmethod
    def run(cls, task: Task, out_dir: str | Path, **kwargs):
        # make folder for the task
        task_dir, task_file_path = TaskRunner.prep_files(task, out_dir, **kwargs)
        out_files = cls._run(task, task_dir, **kwargs)
        task.out_files = out_files
        task.state = 0  # Mark the task as done
        TaskFactory.to_file(task, task_file_path)  # Save the updated task to file

    @staticmethod
    def prep_files(task: Task, out_dir: str | Path, **kwargs):
        task_dir = Path(out_dir) / task.uid
        task_dir.mkdir(parents=True, exist_ok=True)
        task_file_path = task_dir / f"task_{task.uid}.json"
        return task_dir, task_file_path

    # TODO: check state here and skip potentially, or force recompute if specified in kwargs
    # Doing this here because the slurm jobscripts are precomputed and we don't want to overwrite them if they already exist.
    # We could add an additional mode in the slurm jobscript that adjusts the batches


class BatchRunner(ABC):
    @staticmethod
    def run(task_runner: TaskRunner, tasks: list[Task], out_dir: str | Path, **kwargs):
        for task in tasks:
            task_runner.run(task, out_dir, **kwargs)
