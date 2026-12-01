#!/bin/bash
#SBATCH -J split
#SBATCH -c 32
#SBATCH -t 24:00:00
# split.sbatch SAMPLE BASE: r/split_run.R (envs.rsplit) on reassign/runs/<BASE>/split with 30 cores, timed.
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
E=$(env_of rsplit)
D=$W/reassign/runs/$2/split
export PATH=$E/bin:$PATH OMP_NUM_THREADS=1
/usr/bin/time -v "$E/bin/Rscript" "$SEGBENCH_REPO/r/split_run.R" "$D" 30 "$(site .paths.split_reference)" \
  2> "$D/time.txt" || { tail -60 "$D/time.txt"; exit 1; }
grep -E "Elapsed|Maximum resident" "$D/time.txt"
