import filecmp
import json
import logging
from pathlib import Path

import pytest
from mating_kernel.exp.experiment import Experiment, ExperimentConfig, ExperimentMode
from mating_kernel.utils.exp_parser import (
    copy_config_file_to_out_dir,
    experiment_parser,
    parse_args,
)

modes = [mode for mode in ExperimentMode]


arg_sets = {
    None: [
        "--mode",
        "run",
        "--config_file",
        "dummy_config.yaml",
    ],
    ExperimentMode.STATE: [
        "--last_only",
    ],
    ExperimentMode.PLAN: [
        "--exp_step_name",
        "dummy_step",
    ],
    ExperimentMode.RUN: ["--exp_step_name", "dummy_step", "--batch_id", 0],
}


@pytest.mark.parametrize("mode", [None] + modes)
def test_experiment_parser(mode):

    parser = experiment_parser(mode)
    input_args = arg_sets[mode]

    args = parser.parse_args(input_args)
    assert args is not None


def create_dummy_experiment_config(out_dir: str | Path) -> dict:

    config_dict = {
        "mating_kernel.exp.experiment.ExperimentConfig": {
            "h_name": "test_exp",
            "out_dir": str(out_dir),
            "exp_steps": [
                {
                    "mating_kernel.exp.exp_step.ExperimentStepConfig": {
                        "name": "dummy_step",
                        "experiment_step_class": "tests.exp.test_exp_step.DummyExperimentStep",
                        "exec_config": {
                            "mating_kernel.exp.exp_step.ExecutionConfig": {
                                "batching_config": {
                                    "mating_kernel.tasks.batcher.BatcherConfig": {
                                        "num_batches": 2,
                                        "batch_size": None,
                                        "attributes": None,
                                    }
                                },
                                "slurm_config": None,
                                "log_level": logging.getLogger().getEffectiveLevel(),
                            }
                        },
                        "task_config": {
                            "mating_kernel.exp.exp_step.TaskConfig": {
                                "seed": 1,
                                "mk_suite_config": None,
                                "reps": 1,
                            }
                        },
                    }
                }
            ],
            "default_log_level": logging.getLogger().getEffectiveLevel(),
            "force_recompute": False,
        }
    }
    return config_dict


def test_copy_config_file_to_out_dir(tmp_path):
    h_name = "dummy_config"
    out_dir = tmp_path / "dummy"
    prev_config_file_path = tmp_path / "test.json"
    prev_config_file_path.write_text("dummy content")
    # First test did not exist case
    new_config_file_path = copy_config_file_to_out_dir(
        prev_config_file_path, out_dir, h_name
    )
    assert new_config_file_path.exists()
    assert filecmp.cmp(prev_config_file_path, new_config_file_path)

    # now test exists with same content
    new_config_file_path_2 = copy_config_file_to_out_dir(
        prev_config_file_path, out_dir, h_name
    )
    assert new_config_file_path_2.exists()
    assert filecmp.cmp(prev_config_file_path, new_config_file_path_2)
    assert new_config_file_path == new_config_file_path_2

    # now test with different content
    prev_config_file_path.write_text("different content")
    with pytest.raises(FileExistsError):
        copy_config_file_to_out_dir(prev_config_file_path, out_dir, h_name)


def create_dummy_config_file(config_dict: dict, config_file_path: str | Path):
    with open(config_file_path, "w") as f:
        json.dump(config_dict, f)


def prep_config_file(tmp_path):
    config_file_path = tmp_path / "dummy_config.json"
    exp_dir = tmp_path / "experiment_output"
    config = create_dummy_experiment_config(out_dir=exp_dir)
    create_dummy_config_file(config, config_file_path)
    return config_file_path


@pytest.mark.parametrize("mode", modes)
def test_parse_args_with_valid_args(mode, tmp_path):
    config_file_path = prep_config_file(tmp_path)
    args_list = ["--mode", mode.value, "--config_file", str(config_file_path)]
    args_list.extend(arg_sets[mode])

    config, mode_args = parse_args(args_list)
    assert isinstance(config, ExperimentConfig)
    assert isinstance(mode_args, dict)
    expected_config_file = Path(config.out_dir) / f"{config.h_name}.json"
    assert expected_config_file.exists()
    # Try running how run_experiment.py would run the experiment with the parsed config and mode_args
    experiment = Experiment(config)
    experiment.run(**mode_args)
