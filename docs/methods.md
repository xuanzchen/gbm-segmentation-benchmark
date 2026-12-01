# Methods

## Per-FOV inputs (`segbench prep`)

One row per read of the spot table (read_id = row number): x = column, y = row, z = 1-based slice, positions in µm
(0.142 µm pixels, 0.339 µm z steps), gene and RNA suffix, and the 3D Cellpose nucleus at the read voxel. The nearest
nucleus and its distance come from a 3D distance transform with z scaled by the z / xy step ratio. One row per
nucleus: voxels, centroid, and the voxels of an 8-pixel shell whose nearest nucleus it is. Reads at x or y = 2048
(one past the image edge, ~60 per FOV in GBM009) are looked up at 2047.

## Segmentation arms

- **original R40** (`orig`): the lab's ClusterMap result (Otsu DAPI mask, radius 40) in the labmate's atlas round,
  with his clusters and labels. Not rerun.
- **linsize**: ClusterMap with the 3D Cellpose nuclei and an xy radius per subtile = 0.43 × mean nucleus size + 15.8
  (z radius 15), the lab's delivery for six samples. For the four samples whose lab tree has no 3D nuclei, it is run
  here with the lab's own scripts (`slurm/mirror_sample.sh`).
- **ComSeg** (`comseg`): ComSeg 1.8.4 as in its minimal example, on each FOV alone: reads in pixel coordinates with the
  voxel size, the 3D Cellpose nuclei as prior, gene co-expression from the FOV, sctransform-normalised community
  vectors, seed 1; mean cell diameter 15 µm (KNN edge cut 3.75 µm, co-expression radius 7.5 µm), maximum distance from
  a nucleus 30 µm, alpha 0.5, at least 5 reads per cell. Cell = nucleus label. One fix in ComSeg's normalisation:
  for 5,000–10,000 communities it drew 10,000 and crashed; it now takes all of them (no change elsewhere). FOVs
  without nuclei or with < 100 reads are left unassigned, as are sparse FOVs (< 5,000 reads) where ComSeg fails.
- **Cellpose on the all-round merge** (`cpm_tn`, `cpm_v2`): the labmate's recipe from embryo samples. Cytoplasm channel
  = per voxel the maximum over all 11 sequencing rounds x 3 colour channels of the registered image, nucleus channel
  = ref-DAPI, both binned 2x in xy (0.284 µm); Cellpose in true 3D (do_3D, anisotropy 1.19), diameter 45, cell
  probability 0, minimum 1,000 voxels. TissueNet = Cellpose 3.1 `tissuenet_cp3` (channels cytoplasm, nucleus; one
  torch thread: with more, its flows broke at random on these CPUs); cpsam v2 = Cellpose 4.2 `cpsam_v2`, fp32. FOVs
  with < 100 reads or no nucleus are left unassigned.
- **+ 4 µm** (`cpm_tn_e4`, `cpm_v2_e4`): reads outside every mask go to the nearest mask within 4 µm (3D distance in
  µm). Without it, Cellpose masks on the merge leave many reads outside any cell.

Every arm is stitched like the lab's results: per FOV in the layout of the lab's ClusterMap output (cell centre =
nucleus centroid for ComSeg, read centroid for Cellpose), then the lab's stitcher with the lab's tile coordinates
(the coordinates are checked to equal those of the lab's own integration of the sample), then the lab's count
matrix. A cell is kept where its centre lies in the tile's own region.

## Annotation

Each arm goes through the labmate's single-sample pipeline exactly as his atlas_v01 run of the R40 data, with a
snapshot of his scripts (2026-11-27) and his settings of the sample: QC and TE (min 10 genes, min 10 cells), Seurat
object, clustering (2,000 variable genes, 50 PCs, dims 1–30, k = UMAP neighbours = 15 / 30 / 50 by sample, Louvain,
UMAP min_dist 0.001 spread 3, t-SNE perplexity 30, seed 1234, one resolution per sample), cluster markers (Wilcoxon,
adjusted p 0.05, log fold change 0.25, min.pct 0.1). The Cellpose arms run his clustering with t-SNE
`check_duplicates = FALSE` (identical low-read cells; `patches/`).

Every cluster of every arm is then labelled by hand with his v02 label set, from:

- a draft borrowed from his labels by shared reads (`segbench draft-labels`): all arms share the reads, so each read is
  matched on position and gene to his R40 read; a cell takes the label most of its matched reads carry; a cluster takes
  the label of >= 50% of its labelled cells, a family label (tumour, myeloid, oligodendrocyte) when only a family holds
  half, else unresolved, and unresolved when it has <= 5 significant markers and below half the arm's median reads;
- an evidence sheet per cluster (`segbench evidence`): size, reads and genes per cell, its top 15 markers, his marker
  groups (mean, % of cells, z over the arm's clusters), and the borrowed label shares.

The reason of every label is in `labels/manual_v02/<S>.csv`. `segbench marker-labels` applies a fixed marker-only rule
(decided on his own labels before looking at the other arms) as a check.

## Read reassignment

Two bases: ComSeg and the original R40 result, each with its own clusters and labels. Typed cells = labelled cells
outside the low-quality and mixed families (the label is the cell type); cells of the other families keep their reads.
FOVs are run in blocks, FOV i of a block shifted by 1,000 µm in x so no neighbourhood crosses FOVs.

- **FastReseg** 1.1.2 (R): the full pipeline (flag, trim, split, merge) with its defaults, in 3D, reference profiles
  from the typed cells; trimmed reads dropped. Blocks of 20 FOVs.
- **cellAdmix** 0.1.0 (R): as its full-data NSCLC tutorial: KNN neighbourhood vectors (h 20), joint NMF with 10 factors
  on 2,000 cells sampled evenly over cell types, CRF factor per molecule, cell-bridge test (p 0.1), false-positive
  check; molecules whose factor is foreign to their cell's type are removed. Blocks of 10 FOVs. The tutorial's
  molecule look-up needs row names on the molecule table; without them the bridge test silently found nothing.
- **resolVI** (scvi-tools 1.4.2, GPU): cells with >= 10 genes, spatial neighbours from the 3D read centroids within each
  FOV, unsupervised, 50 epochs, seed 0; corrected counts = posterior median of the cell's own expression rate (20
  samples). The whole sample at once.
- **SPLIT** 0.3.0 with spacexr 2.2.1 (R): RCTD doublet mode with a Core GBmap reference (annotation level 3, up to 1,000
  cells per type, class = level 2), then SPLIT purification (purify singlets, remove residual contamination), with the
  settings of SPLIT's Xenium tutorial (UMI_min 10, counts_MIN 10, UMI_min_sigma 100) and CELL_MIN_INSTANCE 20 (so the
  22 GBmap neurons stay a type). Cells with >= 10 reads.
- **MisTIC** (txMisTIC 0.0.1): 2D, as the tutorial: transcripts of the typed cells in µm, cell centroid and type,
  boundary = convex hull of the cell's reads (1 µm buffer for < 3 points); 20 epochs; reassignment thresholds 0.1–0.5
  and removal thresholds 0–0.3, the best combination. Blocks of 20 FOVs.

Each method's result becomes counts of the same stitched, labelled cells (`counts.h5ad`), evaluated against the base.
