#!/bin/bash
#SBATCH -J resolvi
#SBATCH -c 7
#SBATCH --gres=gpu:1
#SBATCH -t 24:00:00
# resolvi.sbatch SAMPLE BASE: segbench resolvi in envs.resolvi on a GPU (A800 nodes: <= 7 CPUs per GPU), timed.
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
O=$W/reassign/runs/$2/resolvi
mkdir -p "$O"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=7
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
/usr/bin/time -v env PYTHONPATH="$SEGBENCH_REPO/src" "$(env_of resolvi)" -m segbench resolvi "$S" "$2" 2> "$O/time.txt" \
  || { tail -40 "$O/time.txt"; exit 1; }
grep -E "Elapsed|Maximum resident" "$O/time.txt"
