# Environments

The methods pin incompatible versions, so each runs in its own environment; the site config names them (`envs`).
The package itself needs only the standard library to load its configs, and runs from the source tree:
`PYTHONPATH=<repo>/src <python> -m segbench ...`, so nothing has to be installed into the method environments. The
versions the results were made with:

| key | used for | versions |
|---|---|---|
| `scanpy` | everything not listed below | Python 3.11, numpy 2.3.4, scipy 1.16.3, pandas 2.3.3, pyarrow 26.0.0, anndata 0.12.4, scanpy 1.11.5, scikit-learn 1.7.2, umap-learn 0.5.9.post2, tifffile 2025.10.16, h5py 3.15.1 |
| `comseg` | `segbench comseg` | Python 3.8, ComSeg 1.8.4, numpy 1.24.4, scipy 1.10.1, pandas 2.0.3, anndata 0.9.2, R 4.3.1 + sctransform 0.4.2 |
| `cellpose3` | TissueNet | Python 3.10 venv, Cellpose 3.1.1.2 |
| `cellpose4` | cpsam v2 | Python 3.10 venv, Cellpose 4.2.1.1 |
| `mistic` | MisTIC | Python 3.10, txMisTIC 0.0.1 with its pins: scanpy 1.10.4, anndata 0.10.9, scipy 1.13.1, numpy 1.26.4, torch 1.13.1 (CPU), geopandas 1.0.1, shapely 2.0.7 |
| `resolvi` | resolVI | Python 3.11, scvi-tools 1.4.2, pyro-ppl 1.9.2, torch 2.5.1 (CUDA 12.1), anndata 0.12.19 |
| `rseg` | FastReseg, cellAdmix | R 4.5.3, FastReseg 1.1.2, cellAdmix 0.1.0, NMF 0.21.0, CRF 0.4-3 |
| `rsplit` | SPLIT | R 4.4.3, SPLIT 0.3.0, spacexr 2.2.1 |
| `seurat` | the labmate's pipeline (R steps) | his R 4.4.3 environment, Seurat 5.5.0 |
| `clustermap` | ClusterMap (mirror samples) | the lab's ClusterMap_v2 conda environment, activated by the lab's script |

Notes from setting them up:

- MisTIC pins scanpy 1.10 and anndata 0.10: scanpy 1.10 calls `getnnz` on sparse arrays (gone in scipy >= 1.14, so
  scipy 1.13), and anndata 0.10 refuses the scipy sparse *arrays* that newer umap-learn / pynndescent / scikit-learn
  return.
- SPLIT and spacexr got their own R environment, so no existing one is changed. Installing cmake into an existing R
  environment with conda replaced over a thousand packages and downgraded R; keep method installs in new environments.
- Cellpose 3's TissueNet model gives broken flows at random with more than one torch thread on Intel Xeon 6458Q
  nodes; `segbench cellpose` sets one thread for Cellpose 3 models.
- `segbench` runs on Python 3.8 (the ComSeg environment), so the code avoids newer syntax.
