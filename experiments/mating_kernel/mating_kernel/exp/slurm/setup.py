from ttex.config import Config


class SlurmConfig(Config):
    def __init__(
        self,
        h_name: str,  # human readable name for the experiment
        exp_id: str,  # unique identifier for the experiment
    ):

        super().__init__()


class BatchingConfig(Config):
    def __init__(
        self,
        num_batches: int | None = None,
        group_by: list[str] | None = None,
        force_recompute: bool = False,
    ):
        super().__init__()
        # Check that it is either num_batches or group_by is set, but not both
        if num_batches is not None and group_by is not None:
            raise ValueError(
                f"Cannot specify both num_batches and group_by. Got num_batches={num_batches} and group_by={group_by}."
            )
        self.num_batches = num_batches
        self.group_by = group_by
        self.force_recompute = force_recompute


import argparse


def namespace_to_args(parser, namespace):
    args = []

    for action in parser._actions:
        if action.dest == "help":
            continue

        value = getattr(namespace, action.dest, None)

        if value is None:
            continue

        flag = action.option_strings[0] if action.option_strings else None

        if flag is None:
            continue

        if isinstance(action, argparse._StoreTrueAction):
            if value:
                args.append(flag)

        elif isinstance(action, argparse._StoreFalseAction):
            if not value:
                args.append(flag)

        elif isinstance(value, (list, tuple)):
            args.append(flag)
            args.extend(map(str, value))

        else:
            args.extend([flag, str(value)])

    return args
