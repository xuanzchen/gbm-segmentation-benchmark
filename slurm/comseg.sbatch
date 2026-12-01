#!/bin/bash
#SBATCH -J comseg
#SBATCH -c 5
#SBATCH -t 6:00:00
# comseg.sbatch SAMPLE FOVLIST [ARM] (array task N = line N of FOVLIST): ComSeg in the ComSeg environment, timed into
# runs/<run>/<pos>/time.txt; its work folder is removed after a successful run. -c sets the memory: ComSeg peaks at
# ~1.3 GB per MB of spot table + 1.3 GB (segment_sample.sh uses -c 5 / 6 / 10 for spot tables <= 10 / <= 14 / > 14 MB).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
ARM=${3:-comseg}
POS=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$2")
[[ -n $POS ]] || exit 0
O=$W/runs/$(arm_field "$ARM" run)/$POS
mkdir -p "$O"
CPY=$(env_of comseg)
export PYTHONUNBUFFERED=1 OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-8} PATH=$(dirname "$CPY"):$PATH
echo "sample=$S arm=$ARM pos=$POS"
/usr/bin/time -v env PYTHONPATH="$SEGBENCH_REPO/src" "$CPY" -m segbench comseg "$S" "$POS" --arm "$ARM" 2> "$O/time.txt" \
  || { tail -40 "$O/time.txt"; exit 1; }
tail -25 "$O/time.txt"
if [[ -d $O/work/df ]]; then rm -r "$O/work"; fi
