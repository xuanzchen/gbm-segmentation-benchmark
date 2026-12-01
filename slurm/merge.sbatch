#!/bin/bash
#SBATCH -J merge
#SBATCH -c 4
#SBATCH -t 3:00:00
# merge.sbatch SAMPLE LIST N (array task i): the all-round merge of FOVs i*N+1 .. i*N+N of LIST that lack it.
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=4
I=${SLURM_ARRAY_TASK_ID:-0} N=$3
P=$(sed -n "$((I * N + 1)),$((I * N + N))p" "$2" | while read -r p; do [[ -f $W/data/$p/merge_bin2.npz ]] || echo "$p"; done)
[[ -n $P ]] || { echo "nothing to do"; exit 0; }
seg scanpy merge "$S" $P
