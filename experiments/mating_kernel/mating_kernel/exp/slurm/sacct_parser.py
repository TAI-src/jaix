import subprocess
import pandas as pd
import io


def get_slurm_job_info(job_id: str) -> pd.DataFrame:
    fields = [
        "JobID",
        "JobName",
        "State",
        "ExitCode",
        "DerivedExitCode",
        "Elapsed",
        "Start",
        "End",
        "AllocCPUS",
        "NodeList",
    ]

    cmd = [
        "sacct",
        "--noheader",
        "--parsable2",
        "--allocations",
        "-X",
        "--starttime=1970-01-01",
        f"--jobs={job_id}",
        f"--format={','.join(fields)}",
    ]

    result = subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        check=True,
    )

    if not result.stdout.strip():
        return pd.DataFrame(columns=fields)

    return pd.read_csv(
        io.StringIO(result.stdout),
        sep="|",
        names=fields,
        dtype=str,
        keep_default_na=False,
    )
