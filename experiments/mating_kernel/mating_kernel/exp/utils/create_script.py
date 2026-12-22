from pathlib import Path

from mating_kernel.exp.slurm import SlurmConfig, generate_slurm_script


class ScriptGenerator:

    @staticmethod
    def generate_local_script(
        command: str,
        local_script_path: str | Path,
        num_batches: int = 1,
    ):
        """
        Generate a local script to run the experiment with the given configuration.
        """
        local_script = f"""
        #!/bin/bash
        for i in $(seq 0 {num_batches - 1}); do
            {command} --batch_id $i
        end
        """
        with open(local_script_path, "w") as f:
            f.write(local_script)

    @staticmethod
    def generate_slurm_script(
        command: str,
        slurm_script_path: str | Path,
        config: SlurmConfig,
        job_name: str,
        log_dir: str | Path,
        num_batches: int = 1,
    ):
        slurm_script = generate_slurm_script(
            config=config,
            num_batches=num_batches,
            command=command,
            job_name=job_name,
            log_dir=log_dir,
        )
        with open(slurm_script_path, "w") as f:
            f.write(slurm_script)
