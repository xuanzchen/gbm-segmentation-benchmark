#!/bin/bash
#SBATCH -J mistic
#SBATCH -c 16
#SBATCH -t 24:00:00
# mistic_block.sbatch SAMPLE BASE (array task = block of 20 FOVs): segbench mistic in envs.mistic, timed. About one block
# in 15 hangs (no log output for hours at 0% CPU) and never finishes: rerun that block (--array=<block> -t 3:00:00) and
# parse after both jobs (see docs/reassignment.md).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
O=$W/reassign/runs/$2/mistic/chunk$SLURM_ARRAY_TASK_ID
mkdir -p "$O"
if [[ -f $O/result.parquet ]]; then echo "done already: $O"; exit 0; fi
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=16 MKL_NUM_THREADS=16
/usr/bin/time -v env PYTHONPATH="$SEGBENCH_REPO/src" "$(env_of mistic)" -m segbench mistic "$S" "$2" \
  "$SLURM_ARRAY_TASK_ID" --block-fovs 20 2> "$O/time.txt" || { tail -40 "$O/time.txt"; exit 1; }
grep -E "Elapsed|Maximum resident" "$O/time.txt"
