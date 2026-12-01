#!/bin/bash
# mirror_sample.sh SAMPLE: inputs of a sample whose lab tree has no 3D Cellpose nuclei (mirror = true in the study
# config: GBM010, GBM016, GBM019, GBM024), made with the lab's own scripts (Auto_starFinder 03_maskGeneration). Login
# node (bash + sbatch only); start with nohup, it waits for each stage:
#   1. mirror of the lab's inputs as symlinks in <mirror_root>/<S>: the round001 DAPI positions, the registration
#      directory's non-position entries, per position its spot tables and localRegistered_image.mat next to an empty
#      seg/; the tile configuration folder of the study config (links to 15_IFuint8_Fiji: initial, tile summary, and
#      ref-DAPI/TileConfiguration.registered.txt = the coordinates of the lab's integration)
#   2. 3D Cellpose nuclei (01_dapi_cellpose.sh, the lab's settings) for positions without them, up to 2 rounds
#   3. ClusterMap linsize (11b_cytoSeg_ClusterMap_tiled.sh, one driver per run of consecutive positions; xy radius per
#      subtile = 0.43 x mean nucleus size + 15.8, z radius 15) with up to 3 repair rounds
#   4. publish.sbatch linsize (RNA suffix restore, the lab's stitcher, count matrix)
# Then run slurm/segment_sample.sh SAMPLE. Log: $LOG_DIR/mirror_<S>.log.
set -uo pipefail
export SEGBENCH_REPO=${SEGBENCH_REPO:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
source "$SEGBENCH_REPO/slurm/lib.sh"
sample_vars "$1" || exit 1
(( MIRROR )) || { echo "$S is not a mirror sample"; exit 1; }
LOG=$LOG_DIR/mirror_$S.log
log() { say "$S $*" | tee -a "$LOG"; }
MROOT=$(site .paths.mirror_root)
SRC=$(site .paths.raw_root)/$S
M=$(site .paths.auto_starfinder)/01_upstream_pipeline/03_maskGeneration
CONDA_SH=$(env_of conda_sh)
SPOT_CSV=$MATCH.csv
LIN="--radius_factor 0.43 --radius_intercept 15.8 --radius_stat mean --radius_from size"
CM_LABEL=$(arm_field linsize clustermap)
NLOG=$LOG_DIR/mirror_$S
mkdir -p "$NLOG" "$WORK"
cd "$WORK"   # the jobs run in the work directory
wait_name() { [[ -n ${DRY_RUN:-} ]] && return 0; while [[ -n $(squeue -u "$USER" -h -n "$1" 2>/dev/null) ]]; do sleep 300; done; }
# 1-based task ids of the given positions as an array spec "a-b,c,..."
ranges() { awk 'NR==1{s=p=$1; next} $1==p+1{p=$1; next} {printf "%s%s,", s, (p>s?"-"p:""); s=p=$1} END{if (NR) printf "%s%s", s, (p>s?"-"p:"")}'; }

# 1. mirror
dst=$MROOT/$S
mkdir -p "$dst/01_data/round001" "$ROOT"
for p in "$SRC/01_data/round001"/Position*; do ln -sfn "$p" "$dst/01_data/round001/$(basename "$p")"; done
for e in "$SRC/$LAB_REG"/*; do
  n=$(basename "$e")
  if [[ $n == Position* ]]; then
    mkdir -p "$ROOT/$n/seg"
    [[ -f $e/localRegistered_image.mat ]] && ln -sfn "$e/localRegistered_image.mat" "$ROOT/$n/localRegistered_image.mat"
    for f in "$e"/goodPoints_max3d_*_tri.csv; do ln -sfn "$f" "$ROOT/$n/$(basename "$f")"; done
  else
    ln -sfn "$e" "$ROOT/$n"
  fi
done
mkdir -p "$ROOT/$TILE"
ln -sfn "$ROOT/15_IFuint8_Fiji/TileConfiguration.initial.txt" "$ROOT/$TILE/TileConfiguration.initial.txt"
ln -sfn "$ROOT/15_IFuint8_Fiji/tile_summary.csv" "$ROOT/$TILE/tile_summary.csv"
ln -sfn "$ROOT/15_IFuint8_Fiji/ref-DAPI/TileConfiguration.registered.txt" "$ROOT/$TILE/TileConfiguration.Fiji.txt"
mapfile -t POS < <(ls "$dst/01_data/round001" | sort -V)
log "mirror: ${#POS[@]} DAPI positions, $(ls -d "$ROOT"/Position* | wc -l) registration positions"

# 2. 3D Cellpose nuclei
for round in 1 2; do
  todo=$(for i in "${!POS[@]}"; do p=${POS[$i]}
    [[ -f $ROOT/$p/seg/dapi_cellpose/${p}_dapi3d_cellpose.tif ]] || echo $((i + 1)); done | ranges)
  [[ -z $todo ]] && break
  j=$(sub -J "cp3d_$S" -p "$(site .slurm.gpu_nuclei)" -N 1 -c 2 --gres=gpu:1 --time=04:00:00 --array="$todo%24" \
      -o "$NLOG/%x_%A_%a.out" -e "$NLOG/%x_%A_%a.err" "$M/01_dapi_cellpose.sh" \
      --project_root "$MROOT" --project_name "$S" --reg_dir_suffix "001_$S" --script_dir "$M" --conda_sh "$CONDA_SH" \
      --ref_round 1 --diameter 60 --area_threshold 1600 --offset 0 --save_3d false --seg_3d true --anisotropy 2.39 \
      --min_voxels 10000 --junk_contrast 1.3 --junk_solidity 0.8)
  log "Cellpose 3D round $round tasks $todo -> job $j"
  wait_name "cp3d_$S"
done
log "Cellpose 3D labels: $(ls "$ROOT"/Position*/seg/dapi_cellpose/*_dapi3d_cellpose.tif 2>/dev/null | wc -l) / ${#POS[@]}"

# 3. ClusterMap linsize: one tiled driver per run of consecutive positions that have nuclei and no output yet
ARGS=(--project_root "$MROOT" --project_name "$S" --reg_dir_suffix "001_$S" --script_dir "$M" --conda_sh "$CONDA_SH"
      --conda_env "$(env_of clustermap)" --ref_round 1 --cell_num_threshold 0.1 --dapi_grid_interval 4 --pct_filter 0.01
      --rotation 0 --extra_preprocess F --sub_span 400 --expected_workers 1 --reads_filter 5 --overlap_percent 0.2
      --dapi_suffix ch03.tif --spot_csv_name "$SPOT_CSV" --cell_radius 30,15 --binary_source cellpose3d --nuclei_erode 3
      --nuclei_zgap 1 --sub_num 5 $LIN)
launch() {   # [--repair]
  local repair=${1:-} todo=() start="" prev="" i p j
  for i in "${!POS[@]}"; do
    p=${POS[$i]}
    [[ -f $ROOT/$p/seg/clustermap_$CM_LABEL/cell_center.csv ]] && continue
    [[ -e $ROOT/$p/seg/clustermap_$CM_LABEL && -z $repair ]] && continue
    [[ -f $ROOT/$p/seg/dapi_cellpose/${p}_dapi3d_cellpose.tif ]] || continue
    todo+=($((i + 1)))
  done
  flush() {
    [[ -z $start ]] && return
    j=$(sub -J "drv_${S}_$CM_LABEL" -p "$P_BIGMEM" -N 1 -c 1 --time=72:00:00 -o "$NLOG/%x_%j.out" -e "$NLOG/%x_%j.err" \
        "$M/11b_cytoSeg_ClusterMap_tiled.sh" "${ARGS[@]}" --output_label "$CM_LABEL" --offset $((start - 1)) \
        --array_tasks $((prev - start + 1)) --partition "$P_BIGMEM" --log_dir "$NLOG")
    log "$CM_LABEL positions $start-$prev: driver $j"
  }
  for t in ${todo[@]+"${todo[@]}"}; do
    if [[ -n $prev && $t -eq $((prev + 1)) ]]; then prev=$t; continue; fi
    flush; start=$t; prev=$t
  done
  flush
}
launch
for round in 1 2 3 4; do
  wait_name "drv_${S}_$CM_LABEL"
  miss=$(for p in "${POS[@]}"; do [[ -f $ROOT/$p/seg/clustermap_$CM_LABEL/cell_center.csv ]] || echo "$p"; done | wc -l)
  log "$CM_LABEL: $(( ${#POS[@]} - miss )) / ${#POS[@]} positions done"
  (( miss == 0 )) && break
  (( round < 4 )) && { log "$CM_LABEL: repair round $round"; launch --repair; }
done

# 4. publish
j=$(sub "${SB[@]}" -c 60 -t 8:00:00 -p "$P_CPU" $(log_opt) -J "pub_linsize_$S" "$SEGBENCH_REPO/slurm/publish.sbatch" "$S" linsize)
log "publish linsize=$j; next: slurm/segment_sample.sh $S"
