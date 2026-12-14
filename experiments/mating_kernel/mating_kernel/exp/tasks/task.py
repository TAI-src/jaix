from pydantic import BaseModel, ConfigDict
import json
import hashlib
from mating_kernel.problems.problem_info import ProblemInfo
import logging

logger = logging.getLogger(__name__)


class Task(BaseModel):
    task_id: int
    exp_id: str
    slurm_id: str
    type: str
    seed: int | None = None
    state: int = -1  # -1 is not started, otherwise job state from slurm
    out_files: list[str] = []
    model_config = ConfigDict(
        extra="allow", arbitrary_types_allowed=True
    )  # allow extra fields in the model

    @property
    def uid(self) -> str:
        """
        Generate a unique name for the task based on its identifiers.
        """
        hashed_settings = hash_dict(self.settings)
        return f"{self.exp_id}_{hashed_settings}_{self.task_id}_{self.seed}"

    @property
    def settings(self) -> dict:
        return self.model_extra or {}

    @property
    def done(self) -> bool:
        """
        Check if the task is done based on its state.
        """
        return self.state == 0


class ProblemTask(Task):
    pinfo: ProblemInfo
    suite_config: dict


def hash_dict(d: dict, length: int = 12) -> str:
    """
    Hash a dictionary to create a unique identifier.
    The dictionary is first converted to a JSON string with sorted keys to ensure consistent hashing.
    """
    dict_str = json.dumps(d, sort_keys=True)
    hash_str = hashlib.sha256(dict_str.encode()).hexdigest()
    if length < len(hash_str):
        return hash_str[:length]  # Return the first `length` characters of the hash
    else:
        return (
            hash_str  # Return the full hash if length is greater than the hash length
        )
