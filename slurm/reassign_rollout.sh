#!/bin/bash
# reassign_rollout.sh SAMPLE ...: the read reassignment methods on both bases (comseg, r40) of every sample, then the
# evaluation of each sample once none of its jobs is left. Login node, bash + sbatch only: start with nohup; polls every
# 5 minutes, at most MAXFLIGHT samples in flight. Per sample:
#   1. units per base (py.sbatch units) unless reassign/units/<base>/cells.parquet exists; the comseg base waits until
#      the hand labels of the sample list comseg rows
#   2. per base: FastReseg (input -> blocks of 20 FOVs -> parse), cellAdmix (input -> blocks of 10 FOVs, -c 48 -> parse),
#      resolVI (GPU), MisTIC (blocks of 20 FOVs -> readlevel-parse after all blocks, afterany), SPLIT (input -> RCTD +
#      SPLIT -> parse)
#   3. when no job of the sample is left: py.sbatch evaluate (reassign/eval.json, pool.json)
# Environment: MAXFLIGHT (default 2), SKIP="celladmix ..." (methods not submitted), INFLIGHT="S ..." (samples submitted
# by an earlier run: only waited for and evaluated). After the last sample: py.sbatch summarize is left to you.
# Log: $LOG_DIR/rollout.log.
set -uo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
SL=$SEGBENCH_REPO/slurm
LOG=$LOG_DIR/rollout.log
LABELS=$(cd "$(dirname "$SEGBENCH_STUDY")" && cd "$(study .manual_labels)" && pwd)
MAXFLIGHT=${MAXFLIGHT:-2}
SKIP=" ${SKIP:-} "
INFLIGHT=${INFLIGHT:-}
skip() { [[ $SKIP == *" $1 "* ]]; }
log() { say "$*" | tee -a "$LOG"; }
myjobs() { squeue -u "$USER" -h -o "%j" | grep -E "_$1$" | grep -vE "^(units|eval)_"; }
declare -A STATE   # "" -> submitted -> done
nfov() { grep -c . "$WORK/$1/reassign/units/$2/fovs.txt"; }
PY=("$SL/py.sbatch" scanpy)
submit_base() {   # S BASE
  local S=$1 b=$2 n nb i r p
  n=$(nfov "$S" "$b")
  for m in fastreseg celladmix; do
    if skip $m; then log "$S $b $m: skipped (SKIP)"; continue; fi
    local size cpu
    size=$([[ $m == celladmix ]] && echo 10 || echo 20); cpu=$([[ $m == celladmix ]] && echo 48 || echo 16)
    nb=$(( (n + size - 1) / size ))
    i=$(sub "${SB[@]}" -c 4 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "in_${m}_${b}_$S" "${PY[@]}" rcorr-input "$S" $m $b --block-fovs $size)
    r=$(sub "${SB[@]}" -c $cpu -d "afterok:$i" --array=0-$((nb - 1)) -p "$P_CPU" $(log_arr) -J "${m}_${b}_$S" "$SL/rcorr_block.sbatch" "$S" $m $b)
    p=$(sub "${SB[@]}" -c 8 -t 6:00:00 -d "afterok:$r" -p "$P_CPU" $(log_opt) -J "parse_${m}_${b}_$S" "${PY[@]}" rcorr-parse "$S" $m $b)
    log "$S $b $m: input=$i run=$r ($nb blocks) parse=$p"
  done
  if skip resolvi; then log "$S $b resolvi: skipped (SKIP)"; else
    r=$(sub "${SB[@]}" -p "$(site .slurm.gpu_resolvi)" $(log_opt) -J "resolvi_${b}_$S" "$SL/resolvi.sbatch" "$S" $b)
    log "$S $b resolvi=$r"; fi
  if skip mistic; then log "$S $b mistic: skipped (SKIP)"; else
    nb=$(( (n + 19) / 20 ))
    r=$(sub "${SB[@]}" --array=0-$((nb - 1)) -p "$P_CPU" $(log_arr) -J "mistic_${b}_$S" "$SL/mistic_block.sbatch" "$S" $b)
    p=$(sub "${SB[@]}" -c 8 -t 4:00:00 -d "afterany:$r" -p "$P_CPU" $(log_opt) -J "parse_mistic_${b}_$S" "${PY[@]}" readlevel-parse "$S" $b mistic)
    log "$S $b mistic: run=$r ($nb blocks) parse=$p"; fi
  if skip split; then log "$S $b split: skipped (SKIP)"; else
    i=$(sub "${SB[@]}" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "in_split_${b}_$S" "${PY[@]}" split-input "$S" $b)
    r=$(sub "${SB[@]}" -d "afterok:$i" -p "$P_CPU" $(log_opt) -J "split_${b}_$S" "$SL/split.sbatch" "$S" $b)
    p=$(sub "${SB[@]}" -c 8 -t 4:00:00 -d "afterok:$r" -p "$P_CPU" $(log_opt) -J "parse_split_${b}_$S" "${PY[@]}" split-parse "$S" $b)
    log "$S $b split: input=$i run=$r parse=$p"; fi
}
SAMPLES=("$@")
for S in $INFLIGHT; do STATE[$S]=submitted; done
log "rollout start: ${SAMPLES[*]} (max $MAXFLIGHT samples at a time; skip:${SKIP% }; already submitted: ${INFLIGHT:-none})"
while :; do
  left=0; flight=0
  for S in "${SAMPLES[@]}"; do [[ ${STATE[$S]:-} == submitted ]] && flight=$((flight + 1)); done
  for S in "${SAMPLES[@]}"; do
    st=${STATE[$S]:-}
    [[ $st == done ]] && continue
    left=$((left + 1))
    if [[ -z $st ]]; then
      (( flight >= MAXFLIGHT )) && continue
      ready=1
      for b in comseg r40; do
        [[ -f $WORK/$S/reassign/units/$b/cells.parquet ]] && continue
        if [[ $b == comseg ]] && ! awk -F, '$1=="comseg"' "$LABELS/$S.csv" 2>/dev/null | grep -q .; then ready=0; continue; fi
        squeue -u "$USER" -h -o "%j" | grep -qx "units_${b}_$S" || {
          j=$(sub "${SB[@]}" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "units_${b}_$S" "${PY[@]}" units "$S" $b); log "$S $b units=$j"; }
        ready=0
      done
      [[ -n ${DRY_RUN:-} ]] && ready=1
      (( ready )) || continue
      for b in comseg r40; do submit_base "$S" $b; done
      STATE[$S]=submitted; flight=$((flight + 1))
    elif [[ $st == submitted ]]; then
      [[ -z ${DRY_RUN:-} ]] && myjobs "$S" | grep -q . && continue
      j=$(sub "${SB[@]}" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "eval_$S" "${PY[@]}" evaluate "$S")
      STATE[$S]=done; log "$S all methods finished; eval=$j"
    fi
  done
  (( left == 0 )) && { log "rollout finished"; break; }
  [[ -n ${DRY_RUN:-} ]] || sleep 300
done
