import logging
from enum import Enum
from pathlib import Path

from pydantic import BaseModel

from mating_kernel.problems.problem_info import ProblemInfo
from mating_kernel.utils.model_read_write import to_file

logger = logging.getLogger(__name__)


class TaskState(Enum):
    CD = "COMPLETED"
    F = "FAILED"
    # CA = "CANCELLED"
    # TO = "TIMEOUT"
    # OOM = "OUT_OF_MEMORY"
    # NF = "NODE_FAIL"
    # BF = "BOOT_FAIL"
    # DL = "DEADLINE"
    # PR = "PREEMPTED"
    # PD = "PENDING"
    R = "RUNNING"
    # CG = "COMPLETING"
    # CF = "CONFIGURING"
    # S = "SUSPENDED"
    # ST = "STOPPED"
    # SO = "STAGE OUT"
    # RQ = "REQUEUED"
    # RS = "RESIZING"
    # RV = "REVOKED"
    PL = "PLANNED"


class Task(BaseModel):
    task_id: str
    exp_step_name: str
    exp_id: str
    seed: int
    exec_num: int | None = None
    pinfo: ProblemInfo | None = None
    task_pos: int | None = None
    work_dir: str | Path | None = None
    batch_id: int | None = None
    batch_pos: int | None = None
    slurm_id: str | None = None
    state: TaskState = TaskState.PL
    out_files: list[str | Path] = []
    pid: str | None = None
    start_time: float | None = None
    end_time: float | None = None
    seconds_taken: float | None = None
    task_file: str | None = None

    @property
    def uid(self) -> str:
        """
        Generate a unique name for the task based on its identifiers.
        """
        pid = f"_{self.pid}" if self.pid else ""
        return f"{self.exp_id}_{self.task_id}{pid}_{self.seed}"

    def plan(self, task_file: str, commit: bool = True) -> None:
        """
        Replan the task by resetting its state and updating the execution number.
        """
        self.state = TaskState.PL
        if self.exec_num is None:
            self.exec_num = 0
        else:
            self.exec_num = self.exec_num + 1
        self.slurm_id = None
        self.start_time = None
        self.end_time = None
        self.seconds_taken = None
        self.out_files = []
        self.task_file = task_file
        if commit:
            self.commit()

    def commit(self):
        if self.task_file is None:
            raise ValueError("Task file path is not set. Cannot commit task.")
        else:
            file_path = to_file(self, self.task_file)
            logger.info(f"Task {self.uid} committed to file: {file_path}")
