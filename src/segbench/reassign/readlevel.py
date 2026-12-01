"""Counts of the stitched, labelled cells after a read-level reassignment (MisTIC; also Sparcle's output format).

``reassign/runs/<base>/<method>/chunk*/result.parquet`` lists the changed reads: read_key ``<pos>:<read_id>``,
cell_new = the new cell key ``<pos>:<cell>`` (reassigned) or "" (removed); every other read keeps its base cell.
Writes ``counts.h5ad`` (obs as the other methods) and prints the reads moved / removed.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .units import read_fovs

OBS = ["position", "cell", "cell_global", "label", "family", "n_reads"]


def readlevel_counts(sample, base, method):
    U = sample.units(base)
    D = sample.reassign_run(base, method)
    cells = pd.read_parquet(U / "cells.parquet")
    fovs = read_fovs(U)
    res = pd.concat([pd.read_parquet(f) for f in sorted(D.glob("chunk*/result.parquet"))], ignore_index=True)
    res = res.dropna(subset=["read_key"]).drop_duplicates("read_key").set_index("read_key").cell_new.astype(str)
    lab = cells[cells.label.notna() & (cells.cell_global >= 0)].copy()
    ckey = (lab.position + ":" + lab.cell.astype(str)).to_numpy()
    ci = pd.Index(ckey)
    genes = np.sort(pd.unique(np.concatenate([pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene"]).gene.unique()
                                              for p in fovs])))
    gi = pd.Index(genes)
    rows, cols = [], []
    moved = removed = 0
    for p in fovs:
        r = pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["read_id", "gene", "cell"])
        key = (p + ":" + r.read_id.astype(str)).to_numpy()
        cur = np.where(r.cell.to_numpy() >= 0, p + ":" + r.cell.astype(str).to_numpy(), "")
        new = res.reindex(key).to_numpy()
        ch = pd.notna(new)
        moved += int((ch & (new != "")).sum())
        removed += int((ch & (new == "")).sum())
        cur = np.where(ch, new, cur).astype(object)
        k = ci.get_indexer(cur)
        ok = k >= 0
        rows.append(k[ok])
        cols.append(gi.get_indexer(r.gene.to_numpy()[ok]))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    X = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(lab), len(genes)))
    obs = lab.reset_index(drop=True)
    obs.index = pd.Index(obs.cell_global.astype(str).to_numpy())   # no index name (clashes with the column on write)
    a = ad.AnnData(X=X, obs=obs[OBS], var=pd.DataFrame(index=genes))
    a.write_h5ad(D / "counts.h5ad")
    print(sample.name, base, method, "counts:", a.n_obs, "cells,", int(X.sum()), "reads (base", int(lab.n_reads.sum()),
          "); reads moved", moved, "removed", removed, flush=True)
