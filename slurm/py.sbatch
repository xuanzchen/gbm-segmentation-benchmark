#!/bin/bash
#SBATCH -J segbench
#SBATCH -c 4
#SBATCH -t 4:00:00
# py.sbatch ENV ARGS...: one segbench command (`segbench ARGS...`) in a Python environment of the site config
# (envs.ENV, e.g. scanpy).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-4}
seg "$@"
