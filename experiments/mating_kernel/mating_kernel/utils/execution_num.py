from pathlib import Path


def get_execution_num(path: str | Path, pattern: str) -> int:
    """
    Get the highest execution number from the directories in the given path that match the specified pattern.
    """
    path = Path(path)
    if not path.exists():
        return -1
    matching_entries = list(path.glob(f"{pattern}*"))
    execution_numbers = [
        int(path.name[len(pattern) :])
        for path in matching_entries
        if path.is_dir() and path.name[len(pattern) :].isdigit()
    ]
    exec_num = max(execution_numbers, default=-1)

    return exec_num
