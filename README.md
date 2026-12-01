# gbm-segmentation-benchmark

Cell segmentation and read reassignment compared on 3D in situ sequencing of glioblastoma: ten GBM samples
(STARmap-like data, 0.142 µm pixels, 0.339 µm z steps, decoded and registered by the lab's Auto_starFinder pipeline),
five segmentation arms, and five read reassignment methods run on two of them. The arms are judged after the same
downstream analysis: every arm goes through the labmate's single-sample pipeline with his settings of the sample,
its clusters are labelled, and the metric is the share of a cell family's reads that are marker reads of other cell
lineages (lower = cleaner cells).

| Segmentation arm | |
|---|---|
| `orig` | the lab's original ClusterMap result (R 40), with the labmate's clusters and labels: the reference |
| `linsize` | ClusterMap with an xy radius per subtile fitted to the nucleus size (the lab's delivery; for four samples run here with the lab's scripts) |
| `comseg` | ComSeg 1.8.4 on the reads, anchored on the 3D Cellpose nuclei (diameter 15 µm, max radius 30 µm) |
| `cpm_tn_e4` | Cellpose TissueNet (3.1) on the merge of all sequencing rounds + DAPI, masks grown by 4 µm |
| `cpm_v2_e4` | Cellpose-SAM v2 (4.2) on the same input, masks grown by 4 µm |

Read reassignment, on the ComSeg and the R40 cells: FastReseg, cellAdmix, resolVI, SPLIT, MisTIC.

## Results in short

- ComSeg has the fewest other-type marker reads in non-tumour cells in 8 of the 10 samples (Cellpose-SAM v2 + 4 µm in
  the other two), against the original R40 result in all 10: e.g. GBM005 7.94% vs 9.44%, GBM024 8.73% vs 11.03%.
  The R40 cells are deeper (median reads per cell 1.4–1.8x those of ComSeg), but the metric is a share of the cells'
  own reads, so depth alone does not change it.
- MisTIC is the only reassignment method that lowers the other-type share in every cell family on both bases while
  keeping 93.9–99.1% of the reads (myeloid −0.66 / −0.29 percentage points, vascular −0.54 / −0.75, oligodendrocyte
  −0.71 / −0.95 on ComSeg / R40). SPLIT keeps only 44–63% of the reads, resolVI makes myeloid and oligodendrocyte cells
  dirtier, FastReseg and cellAdmix change little.

Tables per sample and method: [docs/results.md](docs/results.md).

## What is in this repository

- `src/segbench/`: the Python package (command `segbench`): per-FOV inputs, the ComSeg and Cellpose arms, the lab
  layout and stitching of the arms, label drafts and evidence sheets for labelling, the comparison data, the
  reassignment methods' inputs and outputs, their evaluation.
- `r/`: the R runners of FastReseg, cellAdmix and SPLIT.
- `slurm/`: job scripts and the drivers that chain them (bash + sbatch: they run on a login node).
- `viewer/`: the two offline pages (comparison of the arms, read reassignment) and their builders (bash + jq).
- `configs/gbm.json`: the study (samples, their settings, the arms); `configs/site.example.json`: the template of the
  site config (paths and environments of a machine).
- `labels/manual_v02/<S>.csv`: the hand labels of every cluster of every arm (arm, cluster, label, reason).
- `patches/`: the one-line change to the labmate's clustering script that the Cellpose arms need.
- `tests/`: unit tests on synthetic data.

Not in it: data and results (patient samples), the lab's pipelines (Auto_starFinder, the labmate's downstream
package), the labmate's results, labels and marker tables, and the third-party methods. They are inputs, found from
the site config.

## Running it

Python code runs in the existing environments without installation: `PYTHONPATH=<repo>/src <python> -m segbench ...`
(or `pip install -e .`). One environment per method, see [docs/environments.md](docs/environments.md).

1. Copy `configs/site.example.json` to a site config, fill in the paths and environments, and
   `export SEGBENCH_SITE=/path/to/site.json`.
2. Samples whose lab tree has no 3D nuclei (`mirror` in the study config): `nohup slurm/mirror_sample.sh GBM010 &`.
3. `nohup slurm/segment_sample.sh GBM010 &`: per-FOV inputs, ComSeg, Cellpose + expansion, whole-sample h5ad per arm.
4. `slurm/annotate_sample.sh GBM010`: the labmate's pipeline on each arm, label drafts, evidence sheets. Then label
   the clusters by hand into `labels/manual_v02/GBM010.csv`.
5. `slurm/evaluate_sample.sh GBM010` and `viewer/build_meeting.sh`: the comparison page.
6. `nohup slurm/reassign_rollout.sh GBM002 GBM003 ... &`, then `segbench summarize` and `viewer/build_reassign.sh`.

`DRY_RUN=1` prints the sbatch commands of a driver instead of submitting them. The steps, their inputs and outputs:
[docs/pipeline.md](docs/pipeline.md); methods and settings: [docs/methods.md](docs/methods.md); metrics:
[docs/evaluation.md](docs/evaluation.md).

## Code

The research scripts of November 2026, reorganised into a package: the same computations, with the hard-coded paths
replaced by the two configs and the per-sample drivers merged. Unit tests on synthetic data:
`PYTHONPATH=src:tests python -m unittest discover -s tests`. What changed against the scripts:
[CHANGELOG.md](CHANGELOG.md).

## License

MIT, see [LICENSE](LICENSE).
