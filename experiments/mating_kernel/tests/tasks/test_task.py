import json

import pytest
from mating_kernel.problems.problem_info import ProblemInfo
from mating_kernel.tasks.task import Task, TaskState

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

min_task_data = {
    "task_id": "task_001",
    "exp_id": "exp_001",
    "seed": 42,
    "exp_step_name": "step_001",
}
full_task_data = {
    "task_id": "task_002",
    "exp_id": "exp_002",
    "seed": 123,
    "pinfo": pinfo,
    "task_pos": 1,
    "work_dir": "/tmp/output",
    "batch_id": 0,
    "batch_pos": 0,
    "slurm_id": "12345",
    "state": TaskState.R,
    "out_files": ["output1.txt", "output2.txt"],
    "pid": "problem_002",
    "start_time": 1620000000.0,
    "end_time": 1620003600.0,
    "seconds_taken": 3600.0,
    "exp_step_name": "step_002",
    "exec_num": 1,
    "task_file": "/tmp/task_002.json",
}


def test_task_uid():
    task = Task(**min_task_data)
    # test uid property
    uid = task.uid
    assert uid == "exp_001_task_001_42", f"Unexpected uid: {uid}"

    # add pid and test uid again
    task.pid = "problem_001"
    assert (
        task.uid == "exp_001_task_001_problem_001_42"
    ), f"Unexpected uid with pid: {task.uid}"

    task = Task(**full_task_data)
    uid = task.uid
    assert uid == "exp_002_task_002_problem_002_123", f"Unexpected uid: {uid}"

    task_fields = list(Task.model_fields.keys())
    for field in task_fields:
        assert (
            field in full_task_data
        ), f"Field {field} missing in full_task_data, so test may be incomplete."
        assert full_task_data[field] == getattr(
            task, field
        ), f"Field {field} value mismatch: expected {full_task_data[field]}, got {getattr(task, field)}"


@pytest.mark.parametrize("full", [True, False])
def test_dump_load(full, tmp_path):
    if full:
        task = Task(**full_task_data)
    else:
        task = Task(**min_task_data)

    data = task.model_dump(mode="json")
    output_file = tmp_path / f"{task.uid}.json"
    output_file.write_text(json.dumps(data, indent=2))
    data_loaded = json.loads(output_file.read_text())
    task_loaded = Task.model_validate(data_loaded)
    assert task == task_loaded, f"Loaded task does not match original: {task_loaded}"


def test_commit_without_task_file():
    task = Task(**min_task_data)
    with pytest.raises(ValueError):
        task.commit()


def test_commit_with_task_file(tmp_path):
    task = Task(**min_task_data)
    task_file = tmp_path / f"{task.uid}.json"
    task.task_file = str(task_file)
    task.commit()
    assert task_file.exists(), "Task file was not created."
    data_loaded = json.loads(task_file.read_text())
    task_loaded = Task.model_validate(data_loaded)
    assert task == task_loaded, "Committed task does not match the original."


@pytest.mark.parametrize("full", [True, False])
@pytest.mark.parametrize("commit", [True, False])
def test_plan(commit, full, tmp_path):
    if full:
        task = Task(**full_task_data)
    else:
        task = Task(**min_task_data)
    task.exec_num = None
    task_file = tmp_path / f"{task.uid}.json"
    task.plan(task_file=str(task_file), commit=commit)
    assert task.state == TaskState.PL, "Task state should be PL after planning."
    assert task.task_file == str(task_file), "Task file path not set correctly."
    assert task.exec_num == 0, "Execution number should be 0 after planning."
    assert task.slurm_id is None, "Slurm ID should be None after planning."
    assert task.start_time is None, "Start time should be None after planning."
    assert task.end_time is None, "End time should be None after planning."
    assert task.seconds_taken is None, "Seconds taken should be None after planning."

    if commit:
        assert task_file.exists(), "Task file was not created during plan."
        data_loaded = json.loads(task_file.read_text())
        task_loaded = Task.model_validate(data_loaded)
        assert task == task_loaded, "Planned task does not match the original."
    else:
        assert (
            not task_file.exists()
        ), "Task file should not be created when commit=False."

    task.plan(task_file=str(task_file), commit=commit)
    assert task.exec_num == 1, "Execution number should increment after re-planning."
    if commit:
        data_loaded = json.loads(task_file.read_text())
        task_loaded = Task.model_validate(data_loaded)
        assert (
            task_loaded.exec_num == 1
        ), "Execution number in file should increment after re-planning."
