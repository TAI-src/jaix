# Mating Kernel

## Experiements Framework

Note this will be moved to a separate repo in the future, but for now it is part of this repo.

We define a generic framework for running experiments on suites of problems. The framework is designed to be flexible and extensible, allowing for easy addition of new problem suites, algorithms, and experiment types.

Each experiment type can run in multiple modes:

- RUN: Run the experiment with the given settings and save the results.
- CHECK: Check if the results already exist and are complete.
- PP: Post-process the results for a single setting and generate summary statistics.
- RESULTS: Produce summary results for all settings and generate plots.

The number of runs is automatically determined by the number of problems in the suite, the number of repetitions, and the number of settings. A single such run is called a batch.

If a number of batches is specified, these batches are split into multiple jobs, which can be run in parallel. The number of batches is specified by the `--num_batches` argument, and the specific batch to run is specified by the `--nth` argument. Alternatively, the batches can be grouped using the `--group_by` argument, a list of attributes to group the batches by. In this case, the `--nth` argument specifies which group to run.

## Entrypoint

All experiments can be started via `run_exp.py`.

## Slurm experiments

### Initial setup

Create `pyproject.toml` in the folder.

```{toml}
[project]
name = "mating_kernel"
version = "0.1.0"
description = "Add your description here"
readme = "README.md"
requires-python = ">=3.12.13"
dependencies = [
    "cobi",
    "tai-jaix",
    "pydantic",
]

[tool.uv.sources]
cobi = { path = "../../deps/cobi" }
```

### Install / Update packages

```{bash}
module load gcc uv
uv lock --upgrade --python 3.12
uv sync --python 3.12
```

### Basic Slurm script

```{sh}
#!/bin/bash
#SBATCH -p standard96s
#SBATCH --job-name=nsga3
#SBATCH --array=0-22%5
#SBATCH --cpus-per-task=4
#SBATCH -t 02:00:00
#SBATCH --output=logs/nsga3_%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=<email>

module load gcc uv
PYTHONUNBUFFERED=1 .venv/bin/python <fill_in_commands>
```

- The array id is available as `$SLURM_ARRAY_TASK_ID` in the script.
- The `%5`in the array specification imposes a limit of 5 concurrent jobs.

## Experiment types

```{bash}
python run_exp.py <exp_typ> ...
[--cobi] # include cobi problems
[--re] # include RE problems
[--num_objectives NUM_OBJECTIVES [NUM_OBJECTIVES ...]] # only include problems with the specified number of objectives
[--constrained] # include constrained problems
[--seed SEED] # starting seed for random number generator
[--reps REPS] # number of repetitions for each problem (and setting)
[--num_batches NUM_BATCHES] # number of batches to split the experiments into
--out_dir OUT_DIR # output directory for results
[--nth NTH [NTH ...]] # which of the num_batches to run (0-indexed)
```

### perf: Performance experiments

```{bash}
python run_exp.py perf ...
[--alg_name {NSGA2} [{NSGA2} ...]] # which algorithms to run
[--selector SELECTOR [SELECTOR ...]] # which selection operators to use
[--n_gen N_GEN] # number of generations
```

```{sh}
#!/bin/bash
#SBATCH -p medium96s
#SBATCH --job-name=perf_nsga2
#SBATCH --array=0-359%12
#SBATCH --cpus-per-task=4
#SBATCH -t 04:00:00
#SBATCH --output=logs/perf_nsga2/%A_%a.out
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=thehedgeify@gmail.com

module load gcc uv
PYTHONUNBUFFERED=1 .venv/bin/python run_exp.py perf --nth "$SLURM_ARRAY_TASK_ID" --out_dir perf_nsga2 --cobi --re --num_objectives 2 --seed 1337 --reps 30 --num_batches 360 --n_gen 1000
```

We are running on all problems with 2 objectives, i.e. 7 cobi problems plus 5 RE problems, with 30 repetitions each, resulting in 360 tasks. Each task runs for 1000 generations.
