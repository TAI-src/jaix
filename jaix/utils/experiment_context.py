from dataclasses import dataclass
from typing import Any, TypedDict
from uuid import uuid4


@dataclass
class Artifact:
    name: str
    local_path: str
    artifact_type: str = "evaluation"
    description: str = ""


class ExperimentContextDict(TypedDict):
    logger_name: str
    wandb_logger_name: str | None
    coco_logger_name: str | None
    exp_id: str
    approach_name: str | None
    artifacts: list[Artifact]


class ExperimentContext:
    def __init__(self, exp_id: str | None = None) -> None:
        self._data: dict[str, Any] = dict(ExperimentContext.default_values(exp_id))
        self._frozen = False

    @staticmethod
    def default_values(exp_id: str | None) -> ExperimentContextDict:
        from ttex.log import LOGGER_NAME

        exp_id = exp_id if exp_id is not None else str(uuid4())

        def_dict: ExperimentContextDict = {
            "logger_name": LOGGER_NAME,
            "wandb_logger_name": None,
            "coco_logger_name": None,
            "exp_id": exp_id,
            "approach_name": None,
            "artifacts": [],
        }

        return def_dict

    def set(self, key: str, value: Any) -> None:
        if self._frozen:
            raise RuntimeError("Cannot modify frozen context")
        self._data[key] = value

    def get(self, key: str, default: Any = None) -> Any:
        return self._data.get(key, default)

    def add_artifact(self, artifact: Artifact) -> None:
        if "artifacts" not in self._data:
            self._data["artifacts"] = []
        self._data["artifacts"].append(artifact)

    def freeze(self) -> None:
        self._frozen = True
