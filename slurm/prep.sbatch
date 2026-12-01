#!/bin/bash
#SBATCH -J prep
#SBATCH -c 4
#SBATCH -t 4:00:00
# prep.sbatch SAMPLE (array of NTASKS tasks; task k takes every NTASKS-th FOV of fovs_all.txt): segbench prep.
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=4
mapfile -t P < <(awk -v k="${SLURM_ARRAY_TASK_ID:-0}" -v n="${NTASKS:-1}" 'NR % n == k' "$W/fovs_all.txt")
(( ${#P[@]} )) || { echo "nothing to do"; exit 0; }
seg scanpy prep "$S" "${P[@]}"
