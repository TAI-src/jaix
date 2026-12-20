import json

import numpy as np
import pytest
from mating_kernel.problems.mk_suite import MKSuite, MKSuiteConfig
from mating_kernel.tasks.task import Task, TaskState
from mating_kernel.tasks.task_factory import TaskFactory

from .test_batcher import generate_dummy_tasks
from .test_task import full_task_data, min_task_data


@pytest.mark.parametrize("full", [True, False])
def test_task_factory_to_from_file(full, tmp_path):
    if full:
        task = Task(**full_task_data)
    else:
        task = Task(**min_task_data)

    file_path = tmp_path / "task.json"
    out_file_path = TaskFactory.to_file(task, file_path)
    assert out_file_path == file_path
    task_loaded = TaskFactory.from_file(Task, file_path)
    assert (
        task_loaded == task
    ), f"Loaded task does not match original. Loaded: {task_loaded}, Original: {task}"


def test_from_file_nonexistent(tmp_path):
    file_path = tmp_path / "nonexistent_task.json"
    with pytest.raises(FileNotFoundError):
        TaskFactory.from_file(Task, file_path)


def test_from_file_invalid_data(tmp_path):
    task = Task(**min_task_data)
    data = task.model_dump(mode="json")
    data["task_id"] = 123  # Invalid type, should be str
    file_path = tmp_path / "invalid_task.json"
    file_path.write_text(json.dumps(data, indent=2))
    with pytest.raises(ValueError):
        TaskFactory.from_file(Task, file_path)


class PickleTaskFactory(TaskFactory):
    task_file_format = "pickle"


def test_to_file_unsupported_format(tmp_path):
    file_path = tmp_path / "task.pkl"
    with pytest.raises(NotImplementedError):
        PickleTaskFactory.to_file(Task(**min_task_data), file_path)


def test_filter_tasks():
    tasks = generate_dummy_tasks(10)
    exp_tasks = TaskFactory.filter_tasks(tasks, exp_id="exp_001")
    assert all(task.exp_id == "exp_001" for task in exp_tasks)
    assert len(exp_tasks) == 10  # All tasks have exp_id "exp_001"
    exp_tasks2 = TaskFactory.filter_tasks(tasks, exp_id="exp_002")
    assert len(exp_tasks2) == 0  # No tasks have exp_id "exp_002"
    task_id_tasks = TaskFactory.filter_tasks(tasks, task_id="task_001")
    assert all(task.task_id == "task_001" for task in task_id_tasks)
    assert (
        len(task_id_tasks) == 3
    )  # 10 tasks with task_ids cycling through task_000, task_001, task_002
    mixed_tasks = TaskFactory.filter_tasks(
        tasks, exp_id="exp_001", task_id="task_001", seed=1
    )
    assert all(
        task.exp_id == "exp_001" and task.task_id == "task_001" and task.seed == 1
        for task in mixed_tasks
    )
    assert len(mixed_tasks) == 1  # Only one task matches all criteria


@pytest.mark.parametrize(
    "state", [TaskState.F, TaskState.CD, TaskState.R, TaskState.PL]
)
def test_filter_tasks_state(state):
    num_dict = {
        TaskState.F: 2,
        TaskState.CD: 3,
        TaskState.R: 4,
        TaskState.PL: 1,
    }
    assert sum(num_dict.values()) == 10  # Ensure total is 10 for our dummy tasks
    tasks = generate_dummy_tasks(10)
    for i, task in enumerate(tasks):
        if i < num_dict[TaskState.F]:
            task.state = TaskState.F
        elif i < num_dict[TaskState.F] + num_dict[TaskState.CD]:
            task.state = TaskState.CD
        elif i < num_dict[TaskState.F] + num_dict[TaskState.CD] + num_dict[TaskState.R]:
            task.state = TaskState.R
        else:
            task.state = TaskState.PL

    filtered_tasks = TaskFactory.filter_tasks(tasks, state=state)
    assert all(task.state == state for task in filtered_tasks)
    assert len(filtered_tasks) == num_dict[state]


def test_from_dir(tmp_path):
    file_path1 = tmp_path / "tasks" / "task1.json"
    TaskFactory.to_file(Task(**min_task_data), file_path1)
    file_path2 = tmp_path / "tasks" / "subdir" / "task2.json"
    TaskFactory.to_file(Task(**full_task_data), file_path2)
    dummy_json_path = tmp_path / "tasks" / "dummy.json"
    dummy_json_path.write_text('{"not_a_task": true}')
    tasks = TaskFactory.from_dir(Task, tmp_path)
    assert len(tasks) == 2

    # test with filter criteria
    tasks_filtered = TaskFactory.from_dir(Task, tmp_path, exp_id="exp_001")
    assert len(tasks_filtered) == 1


def test_from_dir_no_json_files(tmp_path):
    tasks = TaskFactory.from_dir(Task, tmp_path)
    assert len(tasks) == 0


def test_sweep_suite():
    task = Task(**min_task_data)
    suite_config = MKSuiteConfig(
        cobi=True, re=True, num_objectives=[2], constrained=False
    )
    tasks = TaskFactory.sweep_suite(task, suite_config)
    suite = MKSuite(suite_config)
    assert len(tasks) == len(suite.problem_info_list)
    for t, pinfo in zip(tasks, suite.problem_info_list):
        assert t.pinfo == pinfo
        assert t.task_id == task.task_id
        assert t.pid == pinfo.uuid


def test_sweep_seeds():
    task = Task(**min_task_data)
    seed = task.seed
    reps = 5
    rng = np.random.default_rng(seed)
    seeds = rng.integers(low=0, high=2**32 - 1, size=reps)
    tasks = TaskFactory.sweep_seeds(task, reps=reps)
    assert len(tasks) == reps
    if seed is None:
        return  # If seed is None, we can't predict the seeds, so we skip the rest of the check
    for t, s in zip(tasks, seeds):
        assert t.seed == s
