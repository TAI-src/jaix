import argparse
import filecmp
import os
import shutil
from pathlib import Path

from ttex.config.config import ConfigFactory as COF

from mating_kernel.exp.experiment import ExperimentConfig, ExperimentMode


def exp_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run an experiment.")
    modes = [mode.value for mode in ExperimentMode]
    parser.add_argument(
        "--mode",
        choices=modes,
        required=True,
        help=f"Mode of operation. Choices are {modes}",
    )
    parser.add_argument(
        "--config_file",
        type=str,
        required=True,
        help="Path to the experiment configuration file.",
    )
    return parser


def state_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Check the state of an experiment.")
    parser.add_argument(
        "--last_only",
        action="store_true",
        help="Check only the last state of the experiment.",
    )
    return parser


def plan_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Plan an experiment.")
    parser.add_argument(
        "--exp_step_name",
        type=str,
        help="Name of the experiment step to plan.",
        required=True,
    )
    parser.add_argument(
        "--python_path",
        type=str,
        help="Path to the Python interpreter to use for running the experiment.",
        default=".venv/bin/python",
    )
    parser.add_argument(
        "--script_path",
        type=str,
        default="run_experiment.py",
        help="Path to the script that runs the experiment.",
    )
    return parser


def run_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run an experiment.")
    parser.add_argument(
        "--exp_step_name",
        type=str,
        help="Name of the experiment step to run.",
        required=True,
    )
    parser.add_argument(
        "--batch_id", type=int, help="ID of the batch to run.", required=True
    )
    return parser


def experiment_parser(mode: ExperimentMode | None = None) -> argparse.ArgumentParser:
    if mode is None:
        parser = exp_parser()
    elif mode == ExperimentMode.STATE:
        parser = state_parser()
    elif mode == ExperimentMode.PLAN:
        parser = plan_parser()
    elif mode == ExperimentMode.RUN:
        parser = run_parser()
    else:
        raise ValueError(f"Invalid mode {mode} for argument parsing.")

    return parser


def copy_config_file_to_out_dir(
    config_file: str, out_dir: str, h_name: str
) -> Path | str:
    config_file_path = Path(out_dir) / f"{h_name}.json"
    if config_file_path.exists() and not filecmp.cmp(
        config_file, config_file_path, shallow=False
    ):
        # We have a config file in the output directory that is different from the one provided. This could lead to confusion or overwriting of experiment data.
        raise FileExistsError(
            f"Configuration file {config_file_path} already exists and differs from the provided config file {config_file}. Save config file aborted to prevent overwriting existing experiment data."
        )
    elif not config_file_path.exists():
        os.makedirs(out_dir, exist_ok=True)
        shutil.copy2(config_file, config_file_path)
    return config_file_path


def parse_args(argv: list[str] | None = None) -> tuple[ExperimentConfig, dict]:
    parser = experiment_parser(mode=None)
    args, unknown_args = parser.parse_known_args(argv)

    experiment_config = COF.from_file(args.config_file, context=globals())
    if not isinstance(experiment_config, ExperimentConfig):
        raise TypeError(
            f"Configuration file {args.config_file} does not contain a valid ExperimentConfig."
        )
    mode_parser = experiment_parser(mode=ExperimentMode(args.mode))
    mode_args = mode_parser.parse_args(unknown_args)

    copy_config_file_to_out_dir(
        args.config_file, experiment_config.out_dir, experiment_config.h_name
    )
    mode_args_dict = vars(mode_args)
    mode_args_dict["mode"] = ExperimentMode(args.mode)
    return experiment_config, mode_args_dict
