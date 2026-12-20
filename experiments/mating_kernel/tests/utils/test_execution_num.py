from mating_kernel.utils.execution_num import get_execution_num
import os


def test_get_execution_num(tmp_path):
    os.makedirs(tmp_path / "test_dir", exist_ok=True)
    os.makedirs(tmp_path / "test_dir-1", exist_ok=True)
    file1 = tmp_path / "test_dir-1.txt"
    file1.touch()
    os.makedirs(tmp_path / "test_dir-3", exist_ok=True)
    num = get_execution_num(tmp_path, "test_dir-")
    assert num == 3, f"Expected 3, got {num}"
