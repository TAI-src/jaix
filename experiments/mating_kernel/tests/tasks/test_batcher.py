import pytest
from mating_kernel.problems.problem_info import ProblemInfo
from mating_kernel.tasks.batcher import Batcher, BatcherConfig
from mating_kernel.tasks.task import Task


@pytest.mark.parametrize("num_batches", [1, 2, None])
@pytest.mark.parametrize("batch_size", [1, 2, None])
@pytest.mark.parametrize("attributes", [None, ["task_id"]])
def test_batcher_config(num_batches, batch_size, attributes):
    if sum(x is not None for x in [num_batches, batch_size, attributes]) > 1:
        with pytest.raises(ValueError):
            BatcherConfig(
                num_batches=num_batches, batch_size=batch_size, attributes=attributes
            )
    else:
        config = BatcherConfig(
            num_batches=num_batches, batch_size=batch_size, attributes=attributes
        )
        assert config.num_batches == num_batches
        assert config.batch_size == batch_size
        assert config.attributes == attributes


def generate_dummy_tasks(num_tasks):

    pinfo = ProblemInfo(
        problem="dummy_problem",
        ideal_point=[0.0, 0.0],
        nadir_point=[1.0, 1.0],
        num_objectives=2,
        num_variables=2,
        lower_bounds=[0.0, 0.0],
        upper_bounds=[1.0, 1.0],
        uuid="dummy_problem_2_2",
    )

    tasks = []
    for i in range(num_tasks):
        task = Task(
            task_id=f"task_{i%3:03d}",  # 3 different task_ids to test by_attributes
            exp_id="exp_001",
            seed=i,
            pinfo=pinfo,
        )
        tasks.append(task)
    return tasks


@pytest.mark.parametrize("batch_size", [1, 3, 10, 11])
def test_by_size(batch_size):
    tasks = generate_dummy_tasks(10)
    batches = Batcher.by_size(tasks, batch_size)
    if batch_size == 3:
        assert len(batches) == 4  # 10 tasks with batch size 3 should give 4 batches
    assert all(len(batch) <= batch_size for batch in batches)
    assert sum(len(batch) for batch in batches) == len(tasks)


@pytest.mark.parametrize("num_batches", [1, 3, 10, 11])
def test_by_num(num_batches):
    tasks = generate_dummy_tasks(10)
    batches = Batcher.by_num(tasks, num_batches)
    assert len(batches) == min(
        num_batches, len(tasks)
    )  # Can't have more batches than tasks
    if num_batches == 3:
        assert all(
            len(batch) <= 4 for batch in batches
        )  # 10 tasks into 3 batches should give max size of 4
    assert sum(len(batch) for batch in batches) == len(
        tasks
    )  # All tasks should be included


@pytest.mark.parametrize(
    "attributes", [["task_id"], ["exp_id"], ["seed"], ["task_id", "seed"]]
)
def test_by_attributes(attributes):
    # 3 different task_ids, 1 exp_id, and 10 different seeds
    tasks = generate_dummy_tasks(10)
    batches = Batcher.by_attributes(tasks, attributes)
    seen_attributes = set()
    for i, batch in enumerate(batches):
        batch_attributes = {attr: getattr(batch[0], attr) for attr in attributes}
        for task in batch:
            assert all(
                getattr(task, attr) == batch_attributes[attr] for attr in attributes
            )
            seen_attributes.add(tuple(getattr(task, attr) for attr in attributes))
    assert len(seen_attributes) == len(
        batches
    )  # Each batch should have unique attribute combination
    if attributes == ["task_id"]:
        assert len(batches) == 3  # 3 unique task_ids
    elif attributes == ["exp_id"]:
        assert len(batches) == 1  # Only 1 unique exp_id
    elif attributes == ["seed"]:
        assert len(batches) == 10  # 10 unique seeds
    elif attributes == ["task_id", "seed"]:
        assert len(batches) == 10  # Each seed is unique, so 10 batches
    assert sum(len(batch) for batch in batches) == len(
        tasks
    )  # All tasks should be included


@pytest.mark.parametrize(
    "num_batches, batch_size, attributes",
    [
        (None, None, None),
        (2, None, None),
        (None, 3, None),
        (None, None, ["task_id"]),
    ],
)
def test_batch(num_batches, batch_size, attributes):
    tasks = generate_dummy_tasks(10)
    config = BatcherConfig(
        num_batches=num_batches, batch_size=batch_size, attributes=attributes
    )
    batches = Batcher.batch(tasks, config)
    assert sum(len(batch) for batch in batches) == len(
        tasks
    )  # All tasks should be included
    for batch_id, batch in enumerate(batches):
        for batch_pos, task in enumerate(batch):
            assert task.batch_id == batch_id
            assert task.batch_pos == batch_pos
