import logging


def set_log_level(level: int, initial_setup: bool = False):
    if initial_setup:
        logging.basicConfig(
            level=level,
            format="%(asctime)s - %(name)s - %(levelname)s - %(message)s",
        )
    else:
        logging.getLogger().setLevel(level)
    logging.getLogger("matplotlib").setLevel(max(level, logging.WARNING))
