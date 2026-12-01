"""Inputs and outputs of the R read-level methods FastReseg and cellAdmix on one sample and base.

Typed cells = cells of the units with a label outside the low-quality and mixed families (the label is the cell
type); reads of other cells keep their cell, unassigned reads stay unassigned. Keys: cell ``<pos>:<cell>``, read
``<pos>:<read_id>``; FOV i of a block is shifted by i * 1000 um in x so no neighbourhood crosses FOVs.

``write_inputs`` -> ``reassign/runs/<base>/<method>/chunk<k>/`` (blocks of ``block_fovs`` FOVs; default 10 for
cellAdmix, every FOV in one block for FastReseg):

- celladmix: mols.parquet (mol_id, cell, celltype, x, y, z um, gene) + cells.parquet; ``r/celladmix_run.R`` writes
  result.parquet (mol_id, factor, removed);
- fastreseg: <pos>.csv (read_key, x, y px, z slice 0-based, target, CellId), fileinfo.csv, counts.parquet, clust.csv;
  ``r/fastreseg_run.R`` writes result.parquet (read_key, cell_new; trimmed reads absent).

``parse``: the reads each typed cell keeps under its own id (FastReseg: cell_new == the cell; cellAdmix: not
removed) -> cells x genes counts of the stitched, labelled cells (obs position, cell, cell_global, label, family,
n_reads), ``counts.h5ad``; untyped labelled cells keep all their reads.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from .units import read_fovs, typed_cells

GAP_UM = 1000.0
METHODS = ("fastreseg", "celladmix")
OBS = ["position", "cell", "cell_global", "label", "family", "n_reads"]


def _reads_of(U, pos):
    r = pd.read_parquet(U / "reads" / f"{pos}.parquet")
    r["position"] = pos
    return r


def write_inputs(sample, method, base, block_fovs=None):
    assert method in METHODS, method
    U = sample.units(base)
    D = sample.reassign_run(base, method)
    cells = pd.read_parquet(U / "cells.parquet")
    fovs = read_fovs(U)
    typed = typed_cells(cells)
    size = block_fovs or (10 if method == "celladmix" else len(fovs))
    for block, i in enumerate(range(0, len(fovs), size)):
        fv = fovs[i:i + size]
        o = D / f"chunk{block}"
        o.mkdir(parents=True, exist_ok=True)
        tp = typed[typed.position.isin(fv)]
        parts = []
        for j, p in enumerate(fv):
            r = _reads_of(U, p)
            r = r.merge(tp[tp.position == p][["cell", "label"]], on="cell", how="inner")
            r["fov_index"] = j
            parts.append(r)
        t = pd.concat(parts, ignore_index=True)
        t["cell_key"] = t.position + ":" + t.cell.astype(str)
        t["read_key"] = t.position + ":" + t.read_id.astype(str)
        if method == "celladmix":
            m = pd.DataFrame({"mol_id": t.read_key, "cell": t.cell_key, "celltype": t.label,
                              "x": t.x_um + t.fov_index * GAP_UM, "y": t.y_um, "z": t.z_um, "gene": t.gene})
            m.to_parquet(o / "mols.parquet", index=False)
            c = m.groupby("cell").agg(celltype=("celltype", "first"), x=("x", "mean"), y=("y", "mean"), z=("z", "mean"))
            c.reset_index().to_parquet(o / "cells.parquet", index=False)
        else:
            info = []
            for j, p in enumerate(fv):
                s_ = t[t.position == p]
                if not len(s_):
                    continue
                f = o / f"{p}.csv"
                pd.DataFrame({"read_key": s_.read_key, "x": s_.x, "y": s_.y, "z": s_.z - 1, "target": s_.gene,
                              "CellId": s_.cell_key}).to_csv(f, index=False)
                info.append({"file_path": str(f), "stage_X": j * GAP_UM, "stage_Y": 0.0})
            pd.DataFrame(info).to_csv(o / "fileinfo.csv", index=False)
            t.groupby(["cell_key", "gene"]).size().rename("n").reset_index().rename(columns={"cell_key": "cell"}) \
                .to_parquet(o / "counts.parquet", index=False)
            t.groupby("cell_key").label.first().rename("celltype").rename_axis("cell").reset_index() \
                .to_csv(o / "clust.csv", index=False)
        (o / "fovs.txt").write_text("\n".join(fv) + "\n")
        print(method, base, "block", block, len(fv), "FOVs,", len(t), "reads in", t.cell_key.nunique(), "typed cells",
              flush=True)


def parse(sample, method, base):
    assert method in METHODS, method
    U = sample.units(base)
    D = sample.reassign_run(base, method)
    cells = pd.read_parquet(U / "cells.parquet")
    fovs = read_fovs(U)
    typed = typed_cells(cells)
    keep_parts = []
    for o in sorted(D.glob("chunk*")):
        res = pd.read_parquet(o / "result.parquet")
        if method == "celladmix":
            k = res.mol_id[~res.removed.astype(bool)]
        else:
            inp = pd.concat([pd.read_csv(f, usecols=["read_key", "CellId"]) for f in o.glob("Position*.csv")])
            orig = inp.set_index("read_key").CellId
            k = res.read_key[res.cell_new.astype(str).to_numpy() == orig.reindex(res.read_key).astype(str).to_numpy()]
        keep_parts.append(k)
    keep = set(pd.concat(keep_parts).astype(str))
    lab = cells[cells.label.notna() & (cells.cell_global >= 0)].copy()
    typed_keys = set(typed.position + ":" + typed.cell.astype(str))
    rows, cols = [], []
    gi = {}
    ckey = lab.position + ":" + lab.cell.astype(str)
    ci = {k: i for i, k in enumerate(ckey)}
    for p in fovs:
        r = _reads_of(U, p)
        r = r[r.cell >= 0]
        key = p + ":" + r.cell.astype(str)
        rk = p + ":" + r.read_id.astype(str)
        is_typed = key.isin(typed_keys).to_numpy()
        ok = (~is_typed) | rk.isin(keep).to_numpy()
        r, key = r[ok], key[ok]
        m = key.map(ci)
        r, m = r[m.notna().to_numpy()], m[m.notna()]
        for g in r.gene.unique():
            if g not in gi:
                gi[g] = len(gi)
        rows.append(m.to_numpy(np.int64))
        cols.append(r.gene.map(gi).to_numpy(np.int64))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    X = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(lab), len(gi)))
    obs = lab.reset_index(drop=True)
    obs.index = pd.Index(obs.cell_global.astype(str).to_numpy())   # no index name (clashes with the column on write)
    a = ad.AnnData(X=X, obs=obs[OBS], var=pd.DataFrame(index=list(gi)))
    a.write_h5ad(D / "counts.h5ad")
    print(method, base, "counts:", a.n_obs, "cells,", int(X.sum()), "reads kept of", int(lab.n_reads.sum()), flush=True)
