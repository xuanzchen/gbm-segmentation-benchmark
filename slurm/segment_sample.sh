#!/bin/bash
# segment_sample.sh SAMPLE [ARM ...]: the segmentation arms of one sample, as Slurm jobs chained by dependencies. Runs
# on the login node (bash + sbatch only); start it with nohup, it waits for the Cellpose FOV list before submitting
# the Cellpose jobs. Arms default to the ones the comparison uses: comseg cpm_tn_e4 cpm_v2_e4 (add cpm_tn / cpm_v2 to
# publish the mask-only Cellpose arms too). Needs the sample's inputs (for mirror samples: slurm/mirror_sample.sh).
#   1. fovs_all.txt = every Position of the registration directory; ComSeg memory classes by spot-table size
#   2. prep.sbatch array (reads + 3D Cellpose nuclei -> data/)
#   3. ComSeg arrays in three memory classes (<= 10 MB -c 5, <= 14 MB -c 6, larger -c 10; spot tables < 100 bytes left
#      out: written unassigned later), then publish.sbatch comseg
#   4. Cellpose FOV list (>= 100 reads and >= 1 nucleus), merge.sbatch array, then per Cellpose model: cellpose.sbatch
#      in chunks of FOVs (TissueNet on CPU with one torch thread, chunks of 6, -c 2; cpsam on GPU, chunks of 15), the
#      mask-only publish if asked, the 4 um expansion (py.sbatch expand) and its publish
# Job ids: $LOG_DIR/segment_<S>.log.
set -uo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
sample_vars "$1" || exit 1
shift
ARMS=" ${*:-comseg cpm_tn_e4 cpm_v2_e4} "
LOG=$LOG_DIR/segment_$S.log
SL=$SEGBENCH_REPO/slurm
log() { say "$S $*" | tee -a "$LOG"; }
want() { [[ $ARMS == *" $1 "* ]]; }
wait_job() { [[ -n ${DRY_RUN:-} ]] && return 0; while squeue -j "$1" -h 2>/dev/null | grep -q .; do sleep 120; done; }
mkdir -p "$W"

# 1. FOV lists
ls -d "$ROOT"/Position[0-9][0-9][0-9] | xargs -n1 basename > "$W/fovs_all.txt"
: > "$W/fovs_c5.txt"; : > "$W/fovs_c6.txt"; : > "$W/fovs_c10.txt"
while read -r p; do
  sz=$(stat -L -c %s "$ROOT/$p/$MATCH.csv")
  if (( sz < 100 )); then continue
  elif (( sz <= 10000000 )); then echo "$p" >> "$W/fovs_c5.txt"
  elif (( sz <= 14000000 )); then echo "$p" >> "$W/fovs_c6.txt"
  else echo "$p" >> "$W/fovs_c10.txt"; fi
done < "$W/fovs_all.txt"

# 2. per-FOV inputs
prep=$(sub "${SB[@]}" --export=ALL,NTASKS=40 --array=0-39 -p "$P_CPU" $(log_arr) -J "prep_$S" "$SL/prep.sbatch" "$S")
log "prep=$prep"

# 3. ComSeg
if want comseg; then
  dep=""
  for c in 5 6 10; do
    n=$(wc -l < "$W/fovs_c$c.txt"); (( n > 0 )) || continue
    j=$(sub "${SB[@]}" -d "afterok:$prep" --array=1-"$n" -c $c -t 6:00:00 -p "$P_CPU" $(log_arr) -J "cs${c}_$S" \
        "$SL/comseg.sbatch" "$S" "$W/fovs_c$c.txt" comseg)
    dep=$dep:$j
  done
  pub=$(sub "${SB[@]}" -d "afterok$dep" -c 32 -t 8:00:00 -p "$P_CPU" $(log_opt) -J "pub_comseg_$S" "$SL/publish.sbatch" "$S" comseg)
  log "comseg=${dep#:} publish=$pub (fovs c5/c6/c10 = $(wc -l < "$W/fovs_c5.txt")/$(wc -l < "$W/fovs_c6.txt")/$(wc -l < "$W/fovs_c10.txt"))"
fi

# 4. Cellpose on the all-round merge
models=()
for a in cpm_tn cpm_v2; do want "$a" || want "${a}_e4" && models+=("$a"); done
(( ${#models[@]} )) || exit 0
cl=$(sub "${SB[@]}" -d "afterok:$prep" -c 2 -t 1:00:00 -p "$P_CPU" $(log_opt) -J "cpmlist_$S" "$SL/py.sbatch" scanpy cellpose-fovs "$S")
log "cellpose FOV list=$cl (waiting for it)"
wait_job "$cl"
F=$W/fovs_cpm.txt
[[ -s $F || -n ${DRY_RUN:-} ]] || { log "no $F (job $cl)"; exit 1; }
n=$(wc -l < "$F" 2>/dev/null || echo 0); NT=30; N=$(( (n + NT - 1) / NT )); (( N > 0 )) || N=1
pm=$(sub "${SB[@]}" --array=0-$((NT - 1)) -p "$P_CPU" $(log_arr) -J "pmerge_$S" "$SL/merge.sbatch" "$S" "$F" $N)
ids="fovs_cpm=$n merge=$pm"
for a in "${models[@]}"; do
  if [[ $a == cpm_tn ]]; then K=6; RES=(-p "$P_CPU" -c 2 --gres=none -t 8:00:00); else K=15; RES=(-p "$P_GPU" -t 5:00:00); fi
  cps=
  while read -r chunk; do
    j=$(sub "${SB[@]}" -d "afterok:$pm" "${RES[@]}" $(log_opt) -J "${a}_$S" "$SL/cellpose.sbatch" "$S" "$a" "$chunk")
    cps+=:$j
  done < <(xargs -n $K < "$F" 2>/dev/null)
  ids+=" $a: cellpose=${cps#:}"
  if want "$a"; then
    p0=$(sub "${SB[@]}" -d "afterok$cps" -c 32 -t 8:00:00 -p "$P_CPU" $(log_opt) -J "pub_${a}_$S" "$SL/publish.sbatch" "$S" "$a")
    ids+=" publish=$p0"
  fi
  if want "${a}_e4"; then
    ex=$(sub "${SB[@]}" -d "afterok$cps" -c 4 -t 4:00:00 -p "$P_CPU" $(log_opt) -J "exp_${a}_$S" "$SL/py.sbatch" scanpy expand \
         "$S" "${a}_e4" $(cat "$F" 2>/dev/null))
    p4=$(sub "${SB[@]}" -d "afterok:$ex" -c 32 -t 8:00:00 -p "$P_CPU" $(log_opt) -J "pub_${a}_e4_$S" "$SL/publish.sbatch" "$S" "${a}_e4")
    ids+=" expand=$ex publish_e4=$p4"
  fi
done
log "$ids"
