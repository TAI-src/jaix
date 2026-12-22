import os
from pathlib import Path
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


def generate_slurm_script(
    config: SlurmConfig,
    num_batches: int,
    command: str,
    job_name: str,
    log_dir: str | Path,
) -> str:
    slurm_script = f"""
        #!/bin/bash
        #SBATCH -p {config.partition}
        #SBATCH --job-name={job_name}
        #SBATCH --array=0-{num_batches-1}%{config.num_parallel_tasks}
        #SBATCH --mem={config.mem}GB
        #SBATCH --cpus-per-task={config.cpus_per_task}
        #SBATCH -t {config.duration}
        #SBATCH --output={log_dir}/%A_%a_%r.out
        #SBATCH --mail-type={config.mail_type}
        #SBATCH --mail-user={config.mail_user}

        module load gcc uv
        {command} --batch_id $SLURM_ARRAY_TASK_ID
        """
    return slurm_script
