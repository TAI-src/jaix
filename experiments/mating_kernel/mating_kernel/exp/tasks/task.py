from pydantic import BaseModel, ConfigDict
import json
import hashlib
from mating_kernel.problems.problem_info import ProblemInfo
import logging
from enum import Enum
from pathlib import Path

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
    task_id: int
    exp_id: str
    seed: int
    exp_step_dir: str | Path
    batch_id: int | None
    batch_pos: int | None
    slurm_id: str | None = None
    state: TaskState = TaskState.PL
    out_files: list[str] = []
    pid: str | None = None
    start_time: float | None = None
    end_time: float | None = None
    time_taken: float | None = None

    @property
    def uid(self) -> str:
        """
        Generate a unique name for the task based on its identifiers.
        """
        pid = f"_{self.pid}" if self.pid else ""
        return f"{self.exp_id}_{self.task_id}{pid}_{self.seed}"

    @property
    def out_dir(self) -> Path:
        """
        Get the output directory for the task.
        """
        return Path(self.exp_step_dir) / self.uid
