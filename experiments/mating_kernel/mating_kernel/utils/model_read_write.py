import json
import os
from pathlib import Path
from typing import TypeVar

from pydantic import BaseModel

T = TypeVar("T", bound=BaseModel)


def from_file(model: type[T], file_path: str | Path) -> T:
    """
    Load a Task from a JSON file.
    """
    file_path = Path(file_path)
    if not file_path.exists():
        raise FileNotFoundError(f"File {file_path} does not exist.")
    data = json.loads(Path(file_path).read_text())
    instance = model.model_validate(data)
    return instance


def to_file(instance: BaseModel, file_path: str | Path, mode="json") -> str | Path:
    """
    Write a Task to a JSON file.
    """
    file_path = Path(file_path)
    os.makedirs(file_path.parent, exist_ok=True)
    if mode != "json":
        raise NotImplementedError(f"Task file format {mode} not supported.")
    else:  # JSON format
        data = instance.model_dump(mode="json")
        file_path.write_text(json.dumps(data, indent=2))
    return file_path
