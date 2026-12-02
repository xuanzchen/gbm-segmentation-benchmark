# Pipeline

Inputs come from the lab's tree (read only), outputs go to `<work_dir>/<S>/` of the site config. Driver = the
`slurm/` script that submits the step; command = the `segbench` command it runs (environment in brackets).

## Inputs

Per sample, in `<raw_root>/<S>/02_registration001_<S>/` (or the mirror, `<mirror_root>/<S>/...`, for samples with
`mirror` in the study config):

- `PositionNNN/goodPoints_max3d_<spot>_tri.csv`: the decoded reads of each field of view (x column, y row, 1-based z,
  gene with its ntRNA / rbRNA suffix, intensity, channel), at the sample's spot threshold;
- `PositionNNN/seg/dapi_cellpose/PositionNNN_dapi3d_cellpose.tif`: 3D Cellpose nuclei of the reference DAPI;
- `PositionNNN/localRegistered_image.mat`: the registered image stack of all sequencing rounds (Cellpose arms only);
- the ref-DAPI stacks and the tile configuration of the lab's stitching (`tiles` in the study config).

The labmate's results (`<downstream_root>/GBMaltas_mat261118/`): his input of the original R40 ClusterMap result
(h5ad, read points, cell centres), his clusters, markers and labels of it. The delivered linsize arm:
`<raw_root>/<S>/03_integration001_<S>/cr_integ_GBMp1p2p3_linsize_mat261027-<spot table>/`.

## Steps

| # | step | driver | command | output |
|---|---|---|---|---|
| 0 | mirror, 3D nuclei, ClusterMap linsize (mirror samples) | `mirror_sample.sh` | the lab's scripts; `publish linsize` | `<mirror_root>/<S>/`, linsize h5ad |
| 1 | FOV lists | `segment_sample.sh` | (bash) | `fovs_all.txt`, `fovs_c5/c6/c10.txt` |
| 2 | per-FOV reads + nuclei | `prep.sbatch` | `prep` (scanpy) | `data/<pos>/reads.parquet`, `nuclei.parquet` |
| 3 | ComSeg | `comseg.sbatch` | `comseg` (ComSeg) | `runs/comseg_d15r30/<pos>/assign.parquet` |
| 4 | Cellpose FOVs, merge image | `py.sbatch`, `merge.sbatch` | `cellpose-fovs`, `merge` (scanpy) | `fovs_cpm.txt`, `data/<pos>/merge_bin2.npz` |
| 5 | Cellpose | `cellpose.sbatch` | `cellpose` (scanpy, each FOV in the Cellpose env) | `runs/cpm_{tn,v2}_max_d45/<pos>/` |
| 6 | 4 µm expansion | `py.sbatch` | `expand` (scanpy) | `runs/cpm_{tn,v2}_max_d45_e4/<pos>/assign.parquet` |
| 7 | lab layout, stitching, count matrix | `publish.sbatch` | `publish` (scanpy + the lab's scripts) | `publish/03_integration001_<S>/cr_integ_<suffix>-<spot table>/` |
| 8 | the labmate's pipeline per arm | `annotate_sample.sh` | `annot_atlas.sbatch` (his scripts) | `annot_atlas/<arm>/save001`, `save101`, `save102`, `save106` |
| 9 | label drafts | `annotate_sample.sh` | `draft-labels` (scanpy) | `annot_atlas/draft_v02/<arm>_map.csv`, `_cells.csv.gz` |
| 10 | evidence sheets | `annotate_sample.sh` | `evidence --borrowed` (scanpy) | `annot_atlas/evidence/<arm>.txt` |
| 11 | hand labels | by hand | – | `labels/manual_v02/<S>.csv` |
| 12 | page data, purity | `evaluate_sample.sh` | `viewer-export`, `viewer-purity`, `fair-compare` | `<work>/viewer/data/<S>.json`, `metrics/fair_compare.csv` |
| 13 | comparison page | login node | `viewer/build_meeting.sh` | `<work>/viewer/GBM_segmentation_meeting.html` |
| 14 | reassignment units | `reassign_rollout.sh` | `units` (scanpy) | `reassign/units/<base>/` |
| 15 | FastReseg, cellAdmix | `reassign_rollout.sh` | `rcorr-input`, `rcorr_block.sbatch` (R), `rcorr-parse` | `reassign/runs/<base>/{fastreseg,celladmix}/` |
| 16 | resolVI | `reassign_rollout.sh` | `resolvi` (resolvi, GPU) | `reassign/runs/<base>/resolvi/` |
| 17 | MisTIC | `reassign_rollout.sh` | `mistic` (mistic), `readlevel-parse` | `reassign/runs/<base>/mistic/` |
| 18 | SPLIT | `reassign_rollout.sh` | `split-input`, `split.sbatch` (R), `split-parse` | `reassign/runs/<base>/split/` |
| 19 | evaluation | `reassign_rollout.sh` | `evaluate` (scanpy) | `reassign/eval.json`, `pool.json` |
| 20 | summary, reassignment page | by hand | `summarize`; `viewer/build_reassign.sh` | `<work>/summary/`, `<work>/viewer/GBM_reassignment.html` |

`segbench marker-labels` (the marker-only labelling rule, a check of the hand labels) and
`python -I src/segbench/reassign/reference.py GBMAP_H5AD OUT_DIR` (the SPLIT reference, once) run by hand.

## Work directory

```
<work_dir>/
  <S>/
    fovs_all.txt, fovs_c5.txt, fovs_c6.txt, fovs_c10.txt, fovs_cpm.txt
    data/<pos>/                  reads.parquet, nuclei.parquet, merge_bin2.npz (+ if_hist.npz with IF)
    runs/<run>/<pos>/            assign.parquet (read_id, cell; -1 unassigned), masks.tif, time.txt
    publish/02_registration001_<S>/<pos>/seg/clustermap_<label>/   the arms in the lab's layout
    publish/lab_<label>/02_registration001_<S>/                    ClusterMap arms of the mirror, staged
    publish/03_integration001_<S>/cr_integ_<suffix>-<spot table>/ stitched: coords, cell centres, reads, h5ad
    annot_atlas/<arm>/           the labmate's pipeline on the arm
    annot_atlas/draft_v02/, marker_v02/, evidence/
    metrics/fair_compare.csv
    reassign/units/<base>/       reads/<pos>.parquet, cells.parquet, fovs.txt, summary.json
    reassign/runs/<base>/<method>/   inputs, results, counts.h5ad
    reassign/eval.json, pool.json   the numbers of the reassignment page (pool.json: read sums per cluster)
  viewer/data/<S>.json, overview.json, reassign.json, reassign_view.json, reassign_pool.json, the two HTML pages
  summary/reassign_long.csv, reassign.md
  logs/
```

## Arm names

The lab's names of the stitched results are kept, so that the lab's tools read them: `cr_integ_<suffix>-<spot table>`
with suffix GBMp1p2p3_linsize_mat261027, GBMp1p2p3_comseg_mat261101, GBMp1p2p3_cpmtne4_mat261112,
GBMp1p2p3_cpmv2e4_mat261112 (and cpmtn / cpmv2 for the mask-only Cellpose arms); arms, runs and labels are listed in
`configs/gbm.json`.
