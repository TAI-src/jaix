from pathlib import Path


def get_execution_num(path: str | Path, pattern: str) -> int:
    """
    Get the execution number from the given path by counting the number files / directories matching the given pattern.
    """
    path = Path(path)
    if not path.exists():
        return 0
    matching_entries = list(path.glob(pattern))
    return len(matching_entries)
