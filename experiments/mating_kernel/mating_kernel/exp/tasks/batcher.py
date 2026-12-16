from mating_kernel.exp.tasks.task import Task
from collections import defaultdict
from ttex.config import Config


class BatcherConfig(Config):
    def __init__(
        self,
        *,
        num_batches: int | None = None,
        batch_size: int | None = None,
        attributes: list[str] | None = None,
    ):
        super().__init__()
        # only one of num_batches, batch_size, or attributes should be specified
        if sum(x is not None for x in [num_batches, batch_size, attributes]) > 1:
            raise ValueError(
                "At most one of num_batches, batch_size, or attributes must be specified."
            )
        self.num_batches = num_batches
        self.batch_size = batch_size
        self.attributes = attributes


class Batcher:
    @staticmethod
    def batch(tasks: list[Task], config: BatcherConfig) -> list[list[Task]]:
        if config.num_batches is not None:
            batches = Batcher.by_num(tasks, config.num_batches)
        elif config.batch_size is not None:
            batches = Batcher.by_size(tasks, config.batch_size)
        elif config.attributes is not None:
            batches = Batcher.by_attributes(tasks, config.attributes)
        else:
            # Everything is None, return all tasks in a single batch
            batches = [tasks]
        # Set batch_id for each task in the batches
        for batch_id, batch in enumerate(batches):
            for batch_pos, task in enumerate(batch):
                task.batch_id = batch_id
                task.batch_pos = batch_pos
        return batches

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
