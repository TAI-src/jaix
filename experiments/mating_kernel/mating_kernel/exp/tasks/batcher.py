from mating_kernel.exp.tasks.task import Task
from collections import defaultdict


class Batcher:
    @staticmethod
    def by_num(tasks: list[Task], num_batches: int) -> list[list[Task]]:
        """
        Split tasks into batches of approximately equal size.
        """
        if num_batches <= 0:
            raise ValueError("num_batches must be a positive integer.")
        batch_size = max(1, len(tasks) // num_batches)
        # TODO: check if the rounding works as expected
        return Batcher.by_size(tasks, batch_size)

    @staticmethod
    def by_size(tasks: list[Task], batch_size: int) -> list[list[Task]]:
        """
        Split tasks into batches of a specified size.
        """
        if batch_size <= 0:
            raise ValueError("batch_size must be a positive integer.")
        return [tasks[i : i + batch_size] for i in range(0, len(tasks), batch_size)]

    @staticmethod
    def by_attributes(tasks: list[Task], attributes: list[str]) -> list[list[Task]]:
        """
        Split tasks into batches based on unique combinations of specified attributes.
        """
        if not attributes:
            raise ValueError("attributes must be a non-empty list of attribute names.")
        # Create a dictionary to hold batches keyed by attribute combinations
        batch_dict = defaultdict(list)
        for task in tasks:
            key = tuple(getattr(task, attr) for attr in attributes)
            batch_dict[key].append(task)
        return list(batch_dict.values())
