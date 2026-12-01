#!/bin/bash
#SBATCH -J rcorr
#SBATCH -t 24:00:00
# rcorr_block.sbatch SAMPLE METHOD BASE (array task = block): FastReseg or cellAdmix (envs.rseg) on one block written by
# `segbench rcorr-input`, timed into the block's time.txt. cellAdmix runs CA_FORKS forks (default 4: 8 forks ran out of
# memory on 256 GB nodes). R40 blocks of cellAdmix may still need ~320 GB: rerun those on the big-memory partition
# with -c 40.
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
M=$2 BASE=$3
E=$(env_of rseg)
D=$W/reassign/runs/$BASE/$M/chunk$SLURM_ARRAY_TASK_ID
export PATH=$E/bin:$PATH OMP_NUM_THREADS=1
if [[ -f $D/result.parquet && ( $M != celladmix || -f $D/result_v2.txt ) ]]; then echo "done already: $D"; exit 0; fi
if [[ $M == celladmix ]]; then
  /usr/bin/time -v "$E/bin/Rscript" "$SEGBENCH_REPO/r/celladmix_run.R" "$D" "${CA_FORKS:-4}" 2> "$D/time.txt" \
    || { tail -60 "$D/time.txt"; exit 1; }
else
  /usr/bin/time -v "$E/bin/Rscript" "$SEGBENCH_REPO/r/fastreseg_run.R" "$D" 0.9 2> "$D/time.txt" \
    || { tail -60 "$D/time.txt"; exit 1; }
fi
grep -E "Elapsed|Maximum resident" "$D/time.txt"
