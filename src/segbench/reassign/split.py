"""SPLIT (RCTD doublet decomposition + purification) inputs and outputs for one sample and base.

``write_inputs`` -> ``reassign/runs/<base>/split/input/``: counts.mtx (genes x cells), genes.txt (names as in the
GBmap reference: our "HLA_B" style -> "HLA-B" where that is a reference gene), gene_names.csv, cells.csv (cell key,
x, y um; FOV i shifted by i * 1000 um). Cells = every cell of the units with >= 10 reads (RCTD's UMI_min of the SPLIT
Xenium tutorial). ``r/split_run.R`` runs RCTD + SPLIT on them. ``parse`` -> ``counts.h5ad`` (purified counts of the
stitched, labelled cells; obs as the other methods; layers["observed"]).

The reference (``split_reference`` of the site config) is built once by ``segbench/reassign/reference.py``.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from .units import read_fovs

GAP_UM = 1000.0
MIN_READS = 10
OBS = ["position", "cell", "cell_global", "label", "family", "n_reads"]


def matrix(U, fovs):
    genes = np.sort(pd.unique(np.concatenate([pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene"]).gene.unique()
                                              for p in fovs])))
    gi = pd.Index(genes)
    mats, obs = [], []
    for i, p in enumerate(fovs):
        r = pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene", "x_um", "y_um", "cell"])
        r = r[r.cell >= 0]
        if not len(r):
            continue
        n = r.groupby("cell").size()
        r = r[r.cell.isin(n.index[n >= MIN_READS])]
        cen = r.groupby("cell")[["x_um", "y_um"]].mean()
        ci = pd.Index(cen.index).get_indexer(r.cell.to_numpy())
        mats.append(sp.csr_matrix((np.ones(len(r), np.float32), (ci, gi.get_indexer(r.gene.to_numpy()))),
                                  shape=(len(cen), len(genes))))
        obs.append(pd.DataFrame({"cell": p + ":" + cen.index.astype(str), "x": cen.x_um.to_numpy() + i * GAP_UM,
                                 "y": cen.y_um.to_numpy()}))
    return sp.vstack(mats).tocsr(), genes, pd.concat(obs, ignore_index=True)


def write_inputs(sample, base):
    U = sample.units(base)
    D = sample.reassign_run(base, "split")
    I = D / "input"
    I.mkdir(parents=True, exist_ok=True)
    X, genes, obs = matrix(U, read_fovs(U))
    ref = set((sample.cfg.path("split_reference") / "genes.txt").read_text().split())
    names = [g if g in ref or g.replace("_", "-") not in ref else g.replace("_", "-") for g in genes]
    scipy.io.mmwrite(str(I / "counts.mtx"), X.T.tocoo().astype(np.int32), field="integer")
    (I / "genes.txt").write_text("\n".join(names) + "\n")
    pd.DataFrame({"panel": genes, "ref_name": names}).to_csv(I / "gene_names.csv", index=False)
    obs.to_csv(I / "cells.csv", index=False)
    print(sample.name, base, X.shape[0], "cells x", X.shape[1], "genes;", sum(n in ref for n in names),
          "genes in the reference", flush=True)


def parse(sample, base):
    U = sample.units(base)
    D = sample.reassign_run(base, "split")
    I = D / "input"
    cells = pd.read_parquet(U / "cells.parquet")
    pc = scipy.io.mmread(str(D / "purified_counts.mtx")).tocsc().T.tocsr()   # cells x genes
    pg = (D / "purified_genes.txt").read_text().split()
    pcells = (D / "purified_cells.txt").read_text().split()
    back = pd.read_csv(I / "gene_names.csv").set_index("ref_name").panel
    lab = cells[cells.label.notna() & (cells.cell_global >= 0)].copy()
    lab.index = lab.position + ":" + lab.cell.astype(str)
    keep = [c for c in lab.index if c in set(pcells)]
    ix = pd.Index(pcells).get_indexer(keep)
    obs = lab.loc[keep, OBS].copy()
    X, genes, o2 = matrix(U, read_fovs(U))
    oi = pd.Index(o2.cell).get_indexer(keep)
    var = [back.get(g, g) for g in pg]
    a = ad.AnnData(sp.csr_matrix(pc[ix]), obs=obs, var=pd.DataFrame(index=var))
    a.layers["observed"] = X[oi][:, pd.Index(genes).get_indexer(var)]
    a.obs.index = pd.Index(a.obs.cell_global.astype(str).to_numpy())   # no index name (clashes with the column on write)
    a.write_h5ad(D / "counts.h5ad")
    print(sample.name, base, "SPLIT counts:", a.n_obs, "labelled cells; purified", round(float(a.X.sum())), "of observed",
          int(a.layers["observed"].sum()), flush=True)
