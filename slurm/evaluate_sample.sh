#!/bin/bash
# evaluate_sample.sh SAMPLE [SAMPLE ...]: the comparison of the arms once the hand labels exist (login node, sbatch only):
# viewer-export -> viewer-purity (adds the purity table and the equal-depth dot plot), and fair-compare. Then build the
# page on the login node: viewer/build_meeting.sh. Job ids: $LOG_DIR/evaluate.log.
set -uo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
SL=$SEGBENCH_REPO/slurm
for S in "$@"; do
  sample_vars "$S" || exit 1
  v=$(sub "${SB[@]}" -c 24 -t 8:00:00 -p "$P_CPU" $(log_opt) -J "vexp_$S" "$SL/py.sbatch" scanpy viewer-export "$S")
  p=$(sub "${SB[@]}" -d "afterok:$v" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "vpur_$S" "$SL/py.sbatch" scanpy viewer-purity "$S")
  f=$(sub "${SB[@]}" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "fair_$S" "$SL/py.sbatch" scanpy fair-compare "$S")
  say "$S viewer-export=$v viewer-purity=$p fair-compare=$f" | tee -a "$LOG_DIR/evaluate.log"
done
