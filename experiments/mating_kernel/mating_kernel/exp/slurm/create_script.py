from ttex.config import Config
from mating_kernel.exp.utils.factory import ExperimentMode


class SlurmScriptConfig(Config):
    def __init__(
        self,
        duration: str,
        mail_user: str,
        job_name: str,
        out_dir: str,
        exp_mode: ExperimentMode,
        num_array_tasks: int,
        params: str = "",
        num_parallel_tasks: int = 12,
        partition: str = "medium96s",
        mem: str = "4GB",
        cpus_per_task: int = 4,
        mail_type: str = "BEGIN,END,FAIL",
    ):
        super().__init__()
        self.duration = duration
        self.mail_user = mail_user
        self.job_name = job_name
        self.out_dir = out_dir
        self.exp_mode = exp_mode
        self.params = params
        self.partition = partition
        self.mem = mem
        self.cpus_per_task = cpus_per_task
        self.mail_type = mail_type
        self.num_array_tasks = num_array_tasks
        self.num_parallel_tasks = num_parallel_tasks


def generate_script(config: SlurmScriptConfig) -> str:

    slurm_script = f"""
    #!/bin/bash
    #SBATCH -p {config.partition}
    #SBATCH --job-name={config.job_name}
    #SBATCH --array=0-{config.num_array_tasks-1}%{config.num_parallel_tasks}
    #SBATCH --mem={config.mem}GB
    #SBATCH --cpus-per-task={config.cpus_per_task}
    #SBATCH -t {config.duration}
    #SBATCH --output={config.out_dir}/{config.job_name}/logs/%A_%a_%r.out
    #SBATCH --mail-type={config.mail_type}
    #SBATCH --mail-user={config.mail_user}

    module load gcc uv
    PYTHONUNBUFFERED=1 .venv/bin/python run_exp.py {config.mode} --nth "$SLURM_ARRAY_TASK_ID" --out_dir {config.out_dir}/{config.job_name} {config.params}
    """
    return slurm_script


def create_slurm_script_file(config: SlurmScriptConfig, script_path: str) -> None:
    """
    Create a SLURM script file based on the provided configuration.
    """
    script_content = generate_script(config)
    with open(script_path, "w") as f:
        f.write(script_content)
