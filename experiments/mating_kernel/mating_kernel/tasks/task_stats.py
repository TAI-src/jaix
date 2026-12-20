import pandas as pd

from mating_kernel.tasks.task import Task, TaskState


def get_task_df(tasks: list[Task], last_only: bool = True) -> pd.DataFrame:
    results = []
    for task in tasks:
        results.append(
            {
                "exp_step": task.exp_step_name,
                "task_id": task.uid,
                "state": task.state,
                "duration": task.seconds_taken,
                "slurm_id": task.slurm_id,
                "exec_num": task.exec_num,
            }
        )

    df = pd.DataFrame(
        results,
        columns=["exp_step", "task_id", "state", "duration", "slurm_id", "exec_num"],
    )
    if df.empty:
        return df
    if last_only:
        # only keep the latest execution number for each task
        df = df.loc[df.groupby(["exp_step", "task_id"])["exec_num"].idxmax()]
    return df


def get_task_stats(task_df: pd.DataFrame) -> pd.DataFrame:
    exp_state_summary = task_df.groupby("exp_step").agg(
        number_of_tasks=("task_id", "count"),
        completed_tasks=("state", lambda x: (x == TaskState.CD).sum()),
        planned_tasks=("state", lambda x: (x == TaskState.PL).sum()),
        missing_tasks=(
            "state",
            lambda x: (~x.isin([TaskState.CD, TaskState.PL])).sum(),
        ),
        average_duration=("duration", "mean"),
    )
    return exp_state_summary
