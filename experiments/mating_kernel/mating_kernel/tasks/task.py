import logging
from enum import Enum
from pathlib import Path

from pydantic import BaseModel

from mating_kernel.problems.problem_info import ProblemInfo

logger = logging.getLogger(__name__)


class TaskState(Enum):
    CD = "COMPLETED"
    F = "FAILED"
    CA = "CANCELLED"
    TO = "TIMEOUT"
    OOM = "OUT_OF_MEMORY"
    NF = "NODE_FAIL"
    BF = "BOOT_FAIL"
    DL = "DEADLINE"
    PR = "PREEMPTED"
    PD = "PENDING"
    R = "RUNNING"
    CG = "COMPLETING"
    CF = "CONFIGURING"
    S = "SUSPENDED"
    ST = "STOPPED"
    SO = "STAGE OUT"
    RQ = "REQUEUED"
    RS = "RESIZING"
    RV = "REVOKED"
    PL = "PLANNED"


class Task(BaseModel):
    task_id: str
    exp_id: str
    seed: int
    pinfo: ProblemInfo | None = None
    task_pos: int | None = None
    output_dir: str | Path | None = None
    batch_id: int | None = None
    batch_pos: int | None = None
    slurm_id: str | None = None
    state: TaskState = TaskState.PL
    out_files: list[str | Path] = []
    pid: str | None = None
    start_time: float | None = None
    end_time: float | None = None
    seconds_taken: float | None = None

    @property
    def uid(self) -> str:
        """
        Generate a unique name for the task based on its identifiers.
        """
        pid = f"_{self.pid}" if self.pid else ""
        return f"{self.exp_id}_{self.task_id}{pid}_{self.seed}"
