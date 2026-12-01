#!/bin/bash
# annotate_sample.sh SAMPLE [ARM ...]: the labmate's pipeline on the arms of one sample, then the label drafts and the
# evidence sheets for labelling by hand. Login node (bash + sbatch only). Arms default to linsize comseg cpm_tn_e4
# cpm_v2_e4 (orig = his own result: only its draft is made).
#   1. annot_atlas.sbatch per arm whose h5ad exists (or will: DEP_<arm>=<job id> adds an afterok dependency, e.g. on
#      its publish job); arms with finished annotation are skipped
#   2. py.sbatch draft-labels per arm (after its annotation) and for orig
#   3. py.sbatch evidence --borrowed per arm, after all drafts
# Then label the clusters by hand from annot_atlas/evidence/<arm>.txt into labels/manual_v02/<S>.csv (arm, cluster,
# label, reason). Job ids: $LOG_DIR/annotate_<S>.log.
set -uo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
sample_vars "$1" || exit 1
shift
ARMS=${*:-linsize comseg cpm_tn_e4 cpm_v2_e4}
LOG=$LOG_DIR/annotate_$S.log
SL=$SEGBENCH_REPO/slurm
RAW=$(site .paths.raw_root)
log() { say "$S $*" | tee -a "$LOG"; }

drafts=""
j=$(sub "${SB[@]}" -c 16 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "draft_orig_$S" "$SL/py.sbatch" scanpy draft-labels "$S" orig)
drafts+=:$j; log "orig: draft=$j"
for a in $ARMS; do
  suf=$(arm_field "$a" suffix)
  if [[ $(arm_field "$a" source) == lab && $MIRROR == 0 ]]; then D=$RAW/$S/03_integration001_$S/cr_integ_$suf-$MATCH
  else D=$W/publish/03_integration001_$S/cr_integ_$suf-$MATCH; fi
  dv=DEP_$a; dep=${!dv:-}
  ann=
  if [[ -f $W/annot_atlas/$a/save106/$S/${S}_r006_deg_summary.json ]]; then
    log "$a: annotation done already"
  elif [[ -n $dep || -f $D/adata_${S}_clustermap_$suf.h5ad ]]; then
    ann=$(sub "${SB[@]}" ${dep:+-d afterok:$dep} -c 32 -t 24:00:00 -p "$P_CPU" $(log_opt) -J "atl_${a}_$S" \
          "$SL/annot_atlas.sbatch" "$S" "$a")
  else
    log "$a: no h5ad yet ($D), skipped"; continue
  fi
  j=$(sub "${SB[@]}" ${ann:+-d afterok:$ann} -c 16 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "draft_${a}_$S" \
      "$SL/py.sbatch" scanpy draft-labels "$S" "$a")
  drafts+=:$j
  log "$a: annotation=${ann:-done} draft=$j${dep:+ (after $dep)}"
done
ev=""
for a in $ARMS; do
  j=$(sub "${SB[@]}" -d "afterok$drafts" -c 8 -t 2:00:00 -p "$P_CPU" $(log_opt) -J "ev_${a}_$S" \
      "$SL/py.sbatch" scanpy evidence "$S" "$a" --borrowed)
  ev+=" $a=$j"
done
log "evidence sheets:$ev"
