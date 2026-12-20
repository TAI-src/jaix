from .test_exp_step import DummyExperimentStep, get_exp_step_config
from mating_kernel.exp.experiment import (
    Experiment,
    ExperimentConfig,
    ExperimentMode,
)
from mating_kernel.tasks.batcher import BatcherConfig
from ..tasks.test_batcher import generate_dummy_tasks
from pathlib import Path
import pytest
from mating_kernel.tasks.task import TaskState, Task
from mating_kernel.tasks.task_factory import TaskFactory
from mating_kernel.utils.execution_num import get_execution_num
import os


def get_experiment_config(
    slurm: bool,
    mk_suite: bool,
    log_level: int,
    reps: int,
    force_recompute: bool,
    out_dir: str | Path,
) -> ExperimentConfig:
    exp_step_config = get_exp_step_config(
        slurm=slurm, mk_suite=mk_suite, log_level=log_level, reps=reps
    )
    exp_config = ExperimentConfig(
        h_name="test_experiment",
        out_dir=out_dir,
        exp_steps=[exp_step_config],
        force_recompute=force_recompute,
    )
    return exp_config


def test_exp_id():
    # Original config
    exp_step_config1 = get_exp_step_config(
        slurm=False, mk_suite=False, log_level=40, reps=1
    )
    exp_id = Experiment.get_exp_id([exp_step_config1])
    # slurm only changes exec_config, which is not part of the hash, so exp_id should be the same
    exp_step_config2 = get_exp_step_config(
        slurm=True, mk_suite=False, log_level=40, reps=1
    )
    exp_id2 = Experiment.get_exp_id([exp_step_config2])
    assert exp_id == exp_id2
    # mk_suite changes task_config, which is part of the hash, so exp_id should be different
    exp_step_config3 = get_exp_step_config(
        slurm=False, mk_suite=True, log_level=40, reps=1
    )
    exp_id3 = Experiment.get_exp_id([exp_step_config3])
    assert exp_id != exp_id3
    # reps changes task_config, which is part of the hash, so exp_id should be different
    exp_step_config4 = get_exp_step_config(
        slurm=False, mk_suite=False, log_level=40, reps=2
    )
    exp_id4 = Experiment.get_exp_id([exp_step_config4])
    assert exp_id != exp_id4
    # exec_config changes log_level, which is not part of the hash, so exp_id should be the same
    exp_step_config5 = get_exp_step_config(
        slurm=False, mk_suite=False, log_level=10, reps=1
    )
    exp_id5 = Experiment.get_exp_id([exp_step_config5])
    assert exp_id == exp_id5


@pytest.mark.parametrize("log_level", [10, 40])
def test_experiment_init(log_level, tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=log_level,
        reps=1,
        force_recompute=False,
        out_dir=tmp_path,
    )
    if log_level < 20:
        with pytest.raises(ValueError):
            experiment = Experiment(config)
        return  # Don't continue if exception is raised
    experiment = Experiment(config)
    assert experiment.h_name == "test_experiment"
    assert experiment.out_dir == Path(tmp_path) / "test_experiment"
    assert experiment.exp_id is not None
    assert len(experiment.exp_steps_instances) == 1

    for dir_path in [
        experiment.out_dir,
        experiment.task_dir,
        experiment.results_dir,
        experiment.scripts_dir,
    ]:
        assert dir_path.exists() and dir_path.is_dir()


def test_exp_step_task_dir(tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=1,
        force_recompute=False,
        out_dir=tmp_path,
    )
    experiment = Experiment(config)
    for exp_step, _ in experiment.exp_steps_instances.values():
        task_folder = experiment._task_dir(
            exp_step=exp_step, increment=True  # Get the latest execution number
        )
        assert (
            task_folder.name == f"{exp_step.name}_{exp_step.task_id}-0"
        )  # The first execution number should be 0
        os.makedirs(task_folder, exist_ok=False)
        task_folder2 = experiment._task_dir(exp_step=exp_step, increment=False)
        assert (
            task_folder2 == task_folder
        )  # Should return the same folder if increment=False

        task_folder3 = experiment._task_dir(exp_step=exp_step, increment=True)
        assert (
            task_folder3.name == f"{exp_step.name}_{exp_step.task_id}-1"
        )  # The second execution number should be 1
        assert (
            task_folder3 != task_folder
        )  # Should return a different folder if increment=True


def simulate_tasks(
    tasks,
    exec_num: int,
    step_task_dir: str | Path,
    failed: int = 0,
    done: int = 0,
    running: int = 0,
):
    assert len(tasks) >= failed + done + running
    for i, task in enumerate(tasks):
        task.exec_num = exec_num
        if i < failed:
            task.state = TaskState.F
        elif i < failed + done:
            task.state = TaskState.CD
        elif i < failed + done + running:
            task.state = TaskState.R
        else:
            task.state = TaskState.PL

        task_file = (
            Path(step_task_dir) / f"task_{task.uid}.{TaskFactory.task_file_format}"
        )
        TaskFactory.to_file(task, task_file)
    return tasks


def simulate_previous_run(
    exp, exp_step, failed: int = 0, done: int = 0, running: int = 0
):
    step_task_dir = exp._task_dir(exp_step=exp_step, increment=True)
    exec_num = (
        get_execution_num(exp.task_dir, f"{exp_step.name}_{exp_step.task_id}-") + 1
    )
    tasks = exp_step.generate_tasks()
    tasks = simulate_tasks(
        tasks,
        exec_num=exec_num,
        step_task_dir=step_task_dir,
        failed=failed,
        done=done,
        running=running,
    )
    return step_task_dir, exec_num


def test_plan_first_run(tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=5,
        force_recompute=False,
        out_dir=tmp_path,
    )
    exp = Experiment(config)
    exp_step, exec_config = list(exp.exp_steps_instances.values())[0]
    step_task_dir = exp.plan_step(exp_step, exec_config.batching_config)

    planned_tasks = TaskFactory.from_dir(Task, step_task_dir)
    assert len(planned_tasks) == 5  # From 5 reps, we should have 5 tasks
    batch_ids = set(task.batch_id for task in planned_tasks)
    for task in planned_tasks:
        assert task.state == TaskState.PL
        assert task.exec_num == 0
        assert task.batch_id is not None  # Ensure that batch_id is assigned
        assert task.exec_num == 0  # Ensure that exec_num is assigned
    assert (
        len(batch_ids) == exec_config.batching_config.num_batches
    )  # Check that the number of unique batch_ids matches the number of batches


@pytest.mark.parametrize(
    "failed, done, running",
    [
        (1, 1, 1),
        (0, 2, 2),
        (5, 0, 0),
    ],
)
@pytest.mark.parametrize("force_recompute", [True, False])
def test_plan_step(failed, done, running, force_recompute, tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=5,
        force_recompute=force_recompute,
        out_dir=tmp_path,
    )
    exp = Experiment(config)
    exp_step, exec_config = list(exp.exp_steps_instances.values())[0]
    step_task_dir, exec_num = simulate_previous_run(
        exp,
        exp_step,
        failed=5,
        done=0,
        running=0,
    )
    assert exec_num == 0  # This is the first execution, so exec_num should be 0
    # simulate a second preivous run so that we verify we only look at the last execution number
    step_task_dir, exec_num = simulate_previous_run(
        exp,
        exp_step,
        failed=failed,
        done=done,
        running=running,
    )
    assert exec_num == 1  # This is the second execution, so exec_num should be 1
    tasks = TaskFactory.from_dir(Task, step_task_dir)
    assert (
        len(tasks) == 5
    )  # From 5 reps, we should have 5 tasks. This is just to check that the simulation worked correctly.

    step_task_dir = Path(exp.plan_step(exp_step, exec_config.batching_config))
    assert step_task_dir.exists() and step_task_dir.is_dir()
    # get the tasks from the new plan and check their states
    tasks = TaskFactory.from_dir(Task, step_task_dir)
    if force_recompute:
        assert len(tasks) == 5  # All tasks should be replanned
    else:
        assert len(tasks) == failed  # Only failed tasks should be replanned
    for task in tasks:
        assert task.state == TaskState.PL
        if force_recompute:
            # TODO: This is a bit of a hack, but we should probably have a better way to handle this in the future. For now, we will just check that the exec_num is reset to 0 if force_recompute is True.
            # Issue URL: https://github.com/TAI-src/jaix/issues/354
            assert (
                task.exec_num == 0
            )  # If force_recompute is True, the exec_num should be reset to 0
        else:
            assert task.exec_num == 2


@pytest.mark.parametrize("last_only", [True, False])
def test_state(last_only, tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=5,
        force_recompute=False,
        out_dir=tmp_path,
    )
    exp = Experiment(config)
    exp_step, _ = list(exp.exp_steps_instances.values())[0]
    simulate_previous_run(exp, exp_step, failed=1, done=2, running=2)
    simulate_previous_run(exp, exp_step, failed=2, done=1, running=2)
    state_file = exp.state(last_only=last_only)
    assert Path(state_file).exists() and Path(state_file).is_file()


def test_execute_step(tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=5,
        force_recompute=False,
        out_dir=tmp_path,
    )
    exp = Experiment(config)
    exp_step, exec_config = list(exp.exp_steps_instances.values())[0]
    step_task_dir = exp.plan_step(exp_step, exec_config.batching_config)
    for batch_id in range(exec_config.batching_config.num_batches):
        exp.execute_step(exp_step, batch_id)

    execute_step_tasks = TaskFactory.from_dir(Task, step_task_dir)
    assert all(task.state == TaskState.CD for task in execute_step_tasks)


def test_run_method(tmp_path):
    config = get_experiment_config(
        slurm=False,
        mk_suite=False,
        log_level=40,
        reps=5,
        force_recompute=False,
        out_dir=tmp_path,
    )
    exp = Experiment(config)
    exp_step_name = list(exp.exp_steps_instances.keys())[0]
    task_folder = exp.run(mode=ExperimentMode.PLAN, exp_step_name=exp_step_name)
    assert Path(task_folder).exists() and Path(task_folder).is_dir()
    state_file = exp.run(mode=ExperimentMode.STATE, last_only=True)
    exec_folder = exp.run(
        mode=ExperimentMode.RUN, exp_step_name=exp_step_name, batch_id=0
    )
    assert Path(exec_folder).exists() and Path(exec_folder).is_dir()
    assert (
        task_folder == exec_folder
    )  # Since we are running the same batch, the task folder should be the same
    tasks = TaskFactory.from_dir(Task, task_folder, state=TaskState.CD)
    assert len(tasks) > 0  # Ensure that there are completed tasks after running
    assert len(tasks) < 5  # only ran one batch
