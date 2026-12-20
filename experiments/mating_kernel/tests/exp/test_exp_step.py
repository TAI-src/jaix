import pytest
from pathlib import Path
from mating_kernel.exp.exp_step import (
    ExecutionConfig,
    ExperimentStep,
    ExperimentStepConfig,
    TaskConfig,
)
from mating_kernel.exp.slurm import SlurmConfig
from mating_kernel.problems.mk_suite import MKSuiteConfig
from mating_kernel.tasks.batcher import BatcherConfig
from mating_kernel.tasks.task import Task, TaskState


class DummyExperimentStep(ExperimentStep):
    def validate_exec_config(self, exec_config: ExecutionConfig):
        # dummy validation: only allow execution if log_level is 20 or higher (INFO level)
        return exec_config.log_level >= 20

    def task_work_dir(self, task: Task):
        return self.exp_dir / f"{task.task_id}_{task.seed}"

    def _run_task(self, task: Task):
        # dummy run: create a dummy output file in the task's output directory
        dummy_file = self.task_work_dir(task) / "dummy_output.txt"
        if task.seed == 2:
            raise RuntimeError("Simulated task failure for seed 2")
        dummy_file.write_text(
            f"Dummy output for task {task.task_id} with seed {task.seed}"
        )
        return [dummy_file]


def get_exp_step_config(
    slurm: bool, mk_suite: bool, log_level: int, reps: int, seed: int = 1
) -> ExperimentStepConfig:

    batcher_config = BatcherConfig(num_batches=2)
    slurm_config = SlurmConfig(duration="00:10:00")
    exec_config = ExecutionConfig(
        batching_config=batcher_config,
        slurm_config=slurm_config if slurm else None,
        log_level=log_level,
    )
    mk_suite_config = MKSuiteConfig(cobi=True, re=True, num_objectives=[2])
    task_config = TaskConfig(
        seed=seed, reps=reps, mk_suite_config=mk_suite_config if mk_suite else None
    )
    exp_step_config = ExperimentStepConfig(
        name="dummy_step",
        experiment_step_class=DummyExperimentStep,
        exec_config=exec_config,
        task_config=task_config,
    )
    return exp_step_config


@pytest.mark.parametrize("slurm", [True, False])
@pytest.mark.parametrize("log_level", [10, 40])
def test_exp_step_init(slurm, log_level, tmp_path):
    exp_step_config = get_exp_step_config(
        slurm=slurm, mk_suite=False, log_level=log_level, reps=3
    )
    exp_step = DummyExperimentStep(
        config=exp_step_config.task_config,
        name=exp_step_config.name,
        exp_id="test_exp",
        exp_dir=tmp_path,
    )
    if log_level < 20:
        assert not exp_step.validate_exec_config(exp_step_config.exec_config)
    else:
        assert exp_step.validate_exec_config(exp_step_config.exec_config)

    assert exp_step.name == "dummy_step"
    assert exp_step.exp_id == "test_exp"
    assert exp_step.exp_dir == tmp_path
    assert exp_step.task_id == exp_step_config.task_config.to_hash()


@pytest.mark.parametrize("mk_suite", [True, False])
@pytest.mark.parametrize("reps", [1, 3])
def test_exp_step_generate_tasks(mk_suite, reps, tmp_path):
    exp_step_config = get_exp_step_config(
        slurm=False, mk_suite=mk_suite, log_level=40, reps=reps
    )
    exp_step = DummyExperimentStep(
        config=exp_step_config.task_config,
        name=exp_step_config.name,
        exp_id="test_exp",
        exp_dir=tmp_path,
    )
    tasks = exp_step.generate_tasks()
    if mk_suite:
        expected_num_tasks = 12  # Assuming the MKSuiteConfig generates 12 problems
    else:
        expected_num_tasks = 1
    expected_num_tasks *= reps
    assert len(tasks) == expected_num_tasks
    for i, task in enumerate(tasks):
        assert isinstance(task, Task)
        assert task.exp_id == "test_exp"
        assert task.task_id == exp_step_config.task_config.to_hash()
        if mk_suite:
            assert task.pinfo is not None
            assert task.pid is not None
        if reps > 1:
            assert task.seed != exp_step.seed
        else:
            assert task.seed == exp_step.seed
        assert exp_step.task_work_dir(task) == tmp_path / f"{task.task_id}_{task.seed}"


@pytest.mark.parametrize("seed", [1, 2])
def test_run_task(seed, tmp_path):
    exp_step_config = get_exp_step_config(
        slurm=False, mk_suite=False, log_level=40, reps=1, seed=seed
    )
    exp_step = DummyExperimentStep(
        config=exp_step_config.task_config,
        name=exp_step_config.name,
        exp_id="test_exp",
        exp_dir=tmp_path,
    )
    task = exp_step.generate_tasks()[0]
    assert task.state == TaskState.PL
    with pytest.raises(ValueError):
        # Missing task file should raise ValueError
        exp_step.run_task(task)
    task.task_file = str(tmp_path / f"{task.uid}.json")
    assert not Path(task.task_file).exists()
    task = exp_step.run_task(task)
    if seed == 2:
        assert task.state == TaskState.F
        assert task.out_files == []
    else:
        assert task.state == TaskState.CD
        expected_task_files = [exp_step.task_work_dir(task) / "dummy_output.txt"]
        assert task.out_files == expected_task_files
        assert task.out_files[0].exists()
    assert task.start_time is not None
    assert task.end_time is not None
    assert task.seconds_taken is not None and task.seconds_taken > 0
    assert Path(task.task_file).exists()


def test_run_batch(tmp_path):
    exp_step_config = get_exp_step_config(
        slurm=False, mk_suite=False, log_level=40, reps=3
    )
    exp_step = DummyExperimentStep(
        config=exp_step_config.task_config,
        name=exp_step_config.name,
        exp_id="test_exp",
        exp_dir=tmp_path,
    )
    tasks = exp_step.generate_tasks()
    for task in tasks:
        task.task_file = str(tmp_path / f"{task.uid}.json")
    assert len(tasks) == 3
    tasks = exp_step.run_batch(tasks)
    for task in tasks:
        assert task.state == TaskState.CD
        expected_task_files = [exp_step.task_work_dir(task) / "dummy_output.txt"]
        assert task.out_files == expected_task_files
        assert task.out_files[0].exists()
