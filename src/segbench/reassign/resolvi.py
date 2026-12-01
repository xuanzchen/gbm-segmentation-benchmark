"""resolVI (scvi-tools) count correction of one sample and base, whole sample. Runs in the resolvi environment on a
GPU.

Cells = the base's cells with >= 10 genes, counts over all genes; spatial neighbours from the 3D centroid of each
cell's reads in microns, within its FOV (slice_key = position); FOVs with fewer than 20 such cells are left out
(resolVI needs more cells than neighbours per slice; their cells keep no corrected counts). Unsupervised, 50 epochs,
seed 0; corrected = posterior median of px_rate under model_corrected (the cell's own expression; neighbour and
background parts set to zero), 20 samples.

``run_resolvi`` trains and writes ``reassign/runs/<base>/resolvi/corrected_all.npy`` (all cells) +
``corrected_all_cells.csv``, then ``collect``: ``counts.h5ad`` of the stitched, labelled cells (obs as the other
methods; X = corrected, layers["observed"]). ``collect`` alone rebuilds counts.h5ad from the saved arrays.
"""
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .units import read_fovs

MIN_GENES = 10
MIN_FOV_CELLS = 20
OBS = ["position", "cell", "cell_global", "label", "family", "n_reads"]


def observed(sample, base):
    """Counts of the cells resolVI is run on (cells x genes, obs position / cell / x / y / z)."""
    U = sample.units(base)
    fovs = read_fovs(U)
    genes = np.sort(pd.unique(np.concatenate([pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene"]).gene.unique()
                                              for p in fovs])))
    mats, obs = [], []
    for p in fovs:
        r = pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene", "x_um", "y_um", "z_um", "cell"])
        r = r[r.cell >= 0]
        if not len(r):
            continue
        ng = r.groupby("cell").gene.nunique()
        keep = ng.index[ng >= MIN_GENES]
        r = r[r.cell.isin(keep)]
        cen = r.groupby("cell")[["x_um", "y_um", "z_um"]].mean()
        if len(cen) < MIN_FOV_CELLS:
            continue
        ci = pd.Index(cen.index).get_indexer(r.cell.to_numpy())
        gi = pd.Index(genes).get_indexer(r.gene.to_numpy())
        mats.append(sp.csr_matrix((np.ones(len(r), np.float32), (ci, gi)), shape=(len(cen), len(genes))))
        obs.append(pd.DataFrame({"position": p, "cell": cen.index.to_numpy(), "x": cen.x_um.to_numpy(),
                                 "y": cen.y_um.to_numpy(), "z": cen.z_um.to_numpy()}))
    o = pd.concat(obs, ignore_index=True)
    o.index = o.position + ":" + o.cell.astype(str)
    a = ad.AnnData(sp.vstack(mats).tocsr(), obs=o, var=pd.DataFrame(index=genes))
    a.layers["counts"] = a.X.copy()
    a.obsm["X_spatial3d"] = o[["x", "y", "z"]].to_numpy()
    return a


def run_resolvi(sample, base):
    import scvi
    import torch
    from scvi.external import RESOLVI

    OUT = sample.reassign_run(base, "resolvi")
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    a = observed(sample, base)
    print(sample.name, base, a, "cuda", torch.cuda.is_available(), round(time.time() - t0), "s", flush=True)
    scvi.settings.seed = 0
    RESOLVI.setup_anndata(a, layer="counts", prepare_data_kwargs={"spatial_rep": "X_spatial3d", "slice_key": "position"})
    m = RESOLVI(a)
    m.train(max_epochs=50)
    print("trained", round(time.time() - t0), "s", flush=True)
    s = m.sample_posterior(model=m.module.model_corrected, return_sites=["px_rate"],
                           summary_fun={"post_sample_q50": np.median}, num_samples=20, summary_frequency=30)
    corr = np.asarray(pd.DataFrame(s).T.loc["post_sample_q50", "px_rate"]).astype(np.float32)
    np.save(OUT / "corrected_all.npy", corr)   # all cells, a.obs_names order (kept so a failed write does not cost the run)
    a.obs[["position", "cell"]].to_csv(OUT / "corrected_all_cells.csv")
    assert corr.shape == a.shape, corr.shape
    collect(sample, base, a, corr)
    print("time", round(time.time() - t0), "s", flush=True)


def collect(sample, base, a=None, corr=None):
    OUT = sample.reassign_run(base, "resolvi")
    if a is None:
        a = observed(sample, base)
    if corr is None:
        corr = np.load(OUT / "corrected_all.npy")
    assert corr.shape == a.shape, corr.shape
    cells = pd.read_parquet(sample.units(base) / "cells.parquet")
    lab = cells[cells.label.notna() & (cells.cell_global >= 0)].copy()
    lab.index = lab.position + ":" + lab.cell.astype(str)
    lab = lab[lab.index.isin(a.obs_names)]
    ix = a.obs_names.get_indexer(lab.index)
    res = ad.AnnData(sp.csr_matrix(corr[ix]), obs=lab[OBS].copy(), var=a.var.copy())
    res.layers["observed"] = a.layers["counts"][ix]
    res.obs.index = pd.Index(res.obs.cell_global.astype(str).to_numpy())   # no index name: it clashed with cell_global
    res.write_h5ad(OUT / "counts.h5ad")
    ot, ct = np.asarray(a.layers["counts"].sum(1)).ravel(), corr.sum(1)
    print("cells", a.n_obs, "labelled stitched", res.n_obs, "observed", int(ot.sum()), "corrected", round(float(ct.sum())),
          "median kept share", round(float(np.median(ct / np.maximum(ot, 1))), 3), flush=True)
