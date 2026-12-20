from ttex.config import ConfigFactory as COF

from mating_kernel.exp.experiment import Experiment
from mating_kernel.utils.exp_parser import parse_args
from mating_kernel.utils.log_level import set_log_level


def main():
    experiment_config, mode_args_dict = parse_args()
    # set up logging
    set_log_level(experiment_config.default_log_level, initial_setup=True)

    experiment = Experiment(experiment_config)
    experiment.run(**mode_args_dict)


if __name__ == "__main__":
    main()
