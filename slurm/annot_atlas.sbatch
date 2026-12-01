#!/bin/bash
#SBATCH -J annot_atlas
#SBATCH -c 32
#SBATCH -t 24:00:00
# annot_atlas.sbatch SAMPLE ARM: one arm of one sample through the labmate's single-sample pipeline exactly as his
# atlas_v01 run of the R40 data, with his scripts (paths.downstream_pkg) unchanged:
#   p001 QC + TE (his defaults: min_genes 10, min_cells 10, qc_n 3) -> r001 build Seurat -> r002 cluster with his atlas
#   settings: nfeatures 2000, npcs 50, dims 1:30, k = UMAP neighbours = atlas_k of the sample, Louvain (algorithm 1),
#   min_dist 0.001, spread 3, t-SNE perplexity 30, seed 1234 (his default), his v01 cluster marker panel, ONE resolution
#   = atlas_res of the sample -> r006 cluster markers (wilcox, padj 0.05, logFC 0.25, min.pct 0.1, top 60).
# Arms with tsne_patch (the Cellpose arms: identical low-read cells) run a copy of r002 with t-SNE check_duplicates =
# FALSE (patches/r002_tsne_check_duplicates.patch, applied with `patch`). Steps with outputs are skipped. Outputs
# annot_atlas/<ARM>/save001, save101, save102, save106 (+ figure folders).
set -euo pipefail
source "$SEGBENCH_REPO/slurm/lib.sh"; sample_vars "$1"
ARM=$2
SUF=$(arm_field "$ARM" suffix)
if [[ $(arm_field "$ARM" source) == lab && $MIRROR == 0 ]]; then
  D=$(site .paths.raw_root)/$S/03_integration001_$S/cr_integ_$SUF-$MATCH   # delivered by the lab (read only)
else
  D=$W/publish/03_integration001_$S/cr_integ_$SUF-$MATCH
fi
H5AD=$D/adata_${S}_clustermap_$SUF.h5ad
CENTERS=$D/cell_centers_${S}_clustermap_$SUF.csv
PKG=$(site .paths.downstream_pkg)
SP=$PKG/single_pipeline
MK=$(site .marker_tables.cluster_v01)
PY=$(env_of scanpy)
O=$W/annot_atlas/$ARM
mkdir -p "$O"
R002=$SP/r002_cluster.R
if [[ $(arm_field "$ARM" tsne_patch) == true ]]; then
  # r002 sources its helper from its own folder: the patched copy gets a link to it
  mkdir -p "$O/r002_patched"
  R002=$O/r002_patched/r002_cluster.R
  cp "$SP/r002_cluster.R" "$R002"
  patch -s "$R002" "$SEGBENCH_REPO/patches/r002_tsne_check_duplicates.patch"
  ln -sfn "$SP/r000_shared_helper_func.R" "$O/r002_patched/r000_shared_helper_func.R"
fi
echo "sample=$S arm=$ARM h5ad=$H5AD k=$AK res=$ARES r002=$R002"
export PYTHONPATH=$PKG:$SP PYTHONUNBUFFERED=1
cd "$SP"
first() { local f; for f in "$@"; do [[ -e $f ]] && { echo "$f"; return 0; }; done; return 0; }
t0=$(date +%s)
if [[ ! -f $O/save001/$S/${S}_afTE.h5ad ]]; then
  "$PY" -u p001_qc_te_scanpy.py --input_h5ad "$H5AD" --sample_id "$S" --cell_centers_csv "$CENTERS" \
    --out_fig_dir "$O/fig001" --out_save_dir "$O/save001"
fi
AFTE=$(first "$O/save001/$S/${S}_afTE.h5ad" "$O/save001/${S}_afTE.h5ad")
echo "p001 done $(( $(date +%s) - t0 )) s: $AFTE"
source "$(env_of conda_sh)"
set +u; conda activate "$(env_of seurat)"; set -u
PRE=$(first "$O/save101/$S/${S}_seurat_preprocess.rds" "$O/save101/${S}_seurat_preprocess.rds")
if [[ -z $PRE ]]; then
  Rscript r001_build_seurat_from_h5ad.R --input_h5ad "$AFTE" --sample_id "$S" --out_save_dir "$O/save101" \
    --out_fig_dir "$O/fig101" --python_path "$PY"
  PRE=$(first "$O/save101/$S/${S}_seurat_preprocess.rds" "$O/save101/${S}_seurat_preprocess.rds")
fi
echo "r001 done $(( $(date +%s) - t0 )) s: $PRE"
CL=$(first "$O/save102/$S/${S}_seurat_clustered.rds" "$O/save102/${S}_seurat_clustered.rds")
if [[ -z $CL ]]; then
  Rscript "$R002" --input_rds "$PRE" --marker_csv "$MK" --sample_id "$S" --out_save_dir "$O/save102" \
    --out_fig_dir "$O/fig102" --resolutions "$ARES" --dims 1:30 --nfeatures 2000 --npcs 50 --neighbor_k_param "$AK" \
    --cluster_algorithm 1 --umap_n_neighbors "$AK" --umap_min_dist 0.001 --umap_spread 3 --tsne_perplexity 30 \
    --assay_use totalRNA
  CL=$(first "$O/save102/$S/${S}_seurat_clustered.rds" "$O/save102/${S}_seurat_clustered.rds")
fi
echo "r002 done $(( $(date +%s) - t0 )) s: $CL"
if [[ -z $(compgen -G "$O/save106/$S/*summary*.json" || compgen -G "$O/save106/*summary*.json" || true) ]]; then
  Rscript r006_deg_markers_seurat.R --input_rds "$CL" --sample_id "$S" --out_save_dir "$O/save106" \
    --out_fig_dir "$O/fig106" --resolutions "$ARES" --padj_cutoff 0.05 --logfc_cutoff 0.25 --min_pct 0.1 --top_n 60 \
    --test_use wilcox
fi
echo "r006 done $(( $(date +%s) - t0 )) s"
echo "STATUS: SUCCESS $S $ARM $(date '+%F %T')"
