# Changelog

## 0.2.0 (2026-12-02)

- `evaluate` also writes `reassign/pool.json`: per base cluster the read sums (cells, reads, reads of each lineage's
  marker genes, reads of each marker gene) of the base and after every method; where a method returns only some of
  the cells (resolVI, SPLIT), also the sums before over those cells.
- Reassignment page, part 2: the before / after dot plot is replaced by two views of the change, per cluster or per
  label pooled over samples: the change of each lineage's marker share (percentage points; own lineage outlined,
  other types, reads kept) and the fold change of each marker gene's reads per 10,000 reads (emptied genes marked).
  The dot plot after reassignment stays as a third view. `viewer/build_reassign.sh` embeds the read sums.

## 0.1.0 (2026-12-01)

First version: the research scripts of the GBM comparison (2026-11-16 to 11-28) as one package.

Changes against the scripts:

- Paths and per-sample settings come from two JSON configs (study and site) instead of a module with hard-coded paths;
  every sample has the same work directory layout (`<work_dir>/<S>/`; GBM005 used to be the project root).
- Output names: the page data `viewer/data/<S>.json` (was `data_v3/<S>.json`), `<S>/metrics/fair_compare.csv` (was
  `metrics/fair_compare/<S>.csv`), `<S>/reassign/units`, `runs`, `eval.json` (was a separate project tree per sample),
  `summary/reassign_long.csv` and `reassign.md`.
- One table of label families for every step. The reassignment units lacked the label TAM_OLG-mixed, which no sample
  has.
- The page export no longer computes subclusters (dropped from the page on 2026-11-28; they were computed but not
  shown); the subcluster tags are not included.
- The MisTIC result conversion and the resolVI collection of the corrected counts are separate functions, so they can
  be redone from the saved raw outputs without training again.
- The SPLIT reference: one script for the counts and the class table, the reference folder an argument of
  `r/split_run.R`.
- The labmate's clustering script is patched at run time from `patches/` instead of a patched copy kept next to it.
- The linsize arm of the mirror samples is staged in `publish/lab_linsize/` of the sample instead of a separate tree.
- Drivers: `segment_sample.sh` for every sample (was one chain per sample group and a resume script),
  `annotate_sample.sh`, `evaluate_sample.sh`, `reassign_rollout.sh`, `mirror_sample.sh` (mirror, nuclei, ClusterMap
  linsize, publish), all with `DRY_RUN=1`.
- The reassignment page opens in English (its Chinese version stays one click away); the page templates read the new
  data file names.

Not included: the earlier GBM005-only screening of more methods (Baysor, Proseg, TRACER, ovrlpy, Cellpose on read
density, nucleus expansion arms, the per-FOV metric tables), earlier annotation rounds (subtype, CNV, TAM and
Neftel-state comparisons), the ClusterMap parameter studies, figures and slides, one-off probes and fixes, and the
environment install scripts (see docs/environments.md).
