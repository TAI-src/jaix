from ttex.config import Config
from mating_kernel.exp.utils.factory import ExperimentMode
from pathlib import Path
from mating_kernel.exp.exp_step import ExperimentStep


class SlurmConfig(Config):
    def __init__(
        self,
        duration: str,
        mail_user: str,
        num_parallel_tasks: int = 12,
        partition: str = "medium96s",
        mem: str = "4GB",
        cpus_per_task: int = 4,
        mail_type: str = "BEGIN,END,FAIL",
    ):
        super().__init__()
        self.duration = duration
        self.mail_user = mail_user
        self.partition = partition
        self.mem = mem
        self.cpus_per_task = cpus_per_task
        self.mail_type = mail_type
        self.num_parallel_tasks = num_parallel_tasks


class ScriptGenerator:

    @staticmethod
    def generate_command(
        config_path: str | Path,
        exp_step: ExperimentStep,
        script: str = "run_exp.py",
        python_path: str = ".venv/bin/python",
    ) -> str:
        """
        Generate the command to run the experiment script with the given configuration.
        """
        return f"PYTHONUNBUFFERED=1 {python_path} {script} --config {config_path} --exp_step {exp_step.name} --out_dir {exp_step.out_dir}"

    @staticmethod
    def generate_local_script(
        num_batches: int,
        command: str,
    ) -> str:
        """
        Generate a local script to run the experiment with the given configuration.
        """
        local_script = f"""
        #!/bin/bash
        for i in $(seq 0 {num_batches - 1}); do
            {command} --batch_id $i
        end
        """
        return local_script

    @staticmethod
    def generate_slurm_script(
        config: SlurmConfig,
        num_batches: int,
        command: str,
        job_name: str,
        out_dir: str | Path,
    ) -> str:
        slurm_script = f"""
        #!/bin/bash
        #SBATCH -p {config.partition}
        #SBATCH --job-name=job_name
        #SBATCH --array=0-{num_batches-1}%{config.num_parallel_tasks}
        #SBATCH --mem={config.mem}GB
        #SBATCH --cpus-per-task={config.cpus_per_task}
        #SBATCH -t {config.duration}
        #SBATCH --output={out_dir}/logs/%A_%a_%r.out
        #SBATCH --mail-type={config.mail_type}
        #SBATCH --mail-user={config.mail_user}

        module load gcc uv
        {command} --batch_id $SLURM_ARRAY_TASK_ID
        """
        return slurm_script

    @staticmethod
    def create_start_scripts(
        config_path: str | Path,
        exp_step: ExperimentStep,
        num_batches: int,
        slurm_config: SlurmConfig | None = None,
        **kwargs,
    ) -> None:
        """
        Generate a script file based on the provided configuration.
        """
        command = ScriptGenerator.generate_command(config_path, exp_step, **kwargs)
        local_script = ScriptGenerator.generate_local_script(num_batches, command)
        local_script_path = Path(exp_step.out_dir) / "run_local.sh"
        with open(local_script_path, "w") as f:
            f.write(local_script)

        if slurm_config is not None:
            slurm_script = ScriptGenerator.generate_slurm_script(
                slurm_config, num_batches, command, exp_step.name, exp_step.out_dir
            )
            slurm_script_path = Path(exp_step.out_dir) / "run_slurm.sh"
            with open(slurm_script_path, "w") as f:
                f.write(slurm_script)
