import os

from ttex.config import Config


class SlurmConfig(Config):
    def __init__(
        self,
        duration: str,
        num_parallel_tasks: int = 12,
        partition: str = "medium96s",
        mem: str = "4GB",
        cpus_per_task: int = 4,
        mail_type: str = "BEGIN,END,FAIL",
    ):
        super().__init__()
        self.duration = duration
        self.mail_user = os.environ.get("USER_EMAIL", None)
        self.partition = partition
        self.mem = mem
        self.cpus_per_task = cpus_per_task
        self.mail_type = mail_type
        self.num_parallel_tasks = num_parallel_tasks
