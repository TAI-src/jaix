from ..exp.test_experiment import simulate_tasks
from mating_kernel.tasks.task_stats import get_task_df, get_task_stats
from .test_batcher import generate_dummy_tasks
import pytest
import copy


@pytest.mark.parametrize("last_only", [True, False])
def test_get_stats(tmp_path, last_only):
    tasks = generate_dummy_tasks(5)
    tasks1 = simulate_tasks(
        copy.deepcopy(tasks),
        exec_num=0,
        step_task_dir=tmp_path / "tasks1",
        failed=1,
        done=2,
        running=1,
    )
    tasks2 = simulate_tasks(
        copy.deepcopy(tasks),
        exec_num=1,
        step_task_dir=tmp_path / "tasks2",
        failed=2,
        done=1,
        running=2,
    )
    df = get_task_df(tasks1 + tasks2, last_only=last_only)
    if last_only:
        assert len(df) == 5  # Only the last execution tasks should be included
        assert all(df["exec_num"] == 1)
    else:
        assert len(df) == 10  # All tasks should be included
        assert set(df["exec_num"]) == {0, 1}

    # now test get_task_stats

    summary_stats = get_task_stats(df)
    if last_only:
        assert summary_stats["number_of_tasks"].sum() == 5
        assert summary_stats["completed_tasks"].sum() == 1
        assert summary_stats["planned_tasks"].sum() == 0
        assert summary_stats["missing_tasks"].sum() == 4
    else:
        assert summary_stats["number_of_tasks"].sum() == 10
        assert summary_stats["completed_tasks"].sum() == 3
        assert summary_stats["planned_tasks"].sum() == 1
        assert summary_stats["missing_tasks"].sum() == 6
