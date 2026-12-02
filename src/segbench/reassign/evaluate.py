"""Before / after numbers of the read reassignment methods on one sample (``reassign/eval.json``, ``pool.json``).

For each base (comseg, r40): the base itself ("none": the reads of its stitched, labelled cells) and every method whose
``reassign/runs/<base>/<method>/counts.h5ad`` exists, on the same cells, labels and clusters (the base's own clusters
from the labmate's pipeline with his settings: ComSeg = ours, R40 = his):

- ``families``: per family cells, reads, and the share of all reads that are marker reads of each lineage
  (``families.LINEAGE_MARKERS``) -> other-type marker share = the sum over the lineages that are not the family's own;
- ``cluster_stats``: per base cluster, for the genes of the labmate's annotation marker table, mean log(CP10k + 1) and
  % of cells with a read (the page's cluster dot plot), per method; ``clusters``: ids, majority label, size.

``pool.json`` holds the read sums behind the page's change views, per base cluster (the ids and genes of ``eval.json``):
cells, reads, reads of each lineage's marker genes, reads of each gene. Sums add up, so clusters can be pooled into
labels over samples before taking shares. Per method ``a`` = after; where the method returned only some of the cells
(resolVI, SPLIT) also ``b`` = the base over those cells, so that before and after are always the same cells.
"""
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..families import LINEAGE_MARKERS, OWN_LINEAGE
from ..config import strip_sample
from .units import BASES, COMSEG_ARM, read_fovs

METHODS = ["fastreseg", "celladmix", "resolvi", "split", "mistic", "sparcle"]
MIN_FAMILY_CELLS = 20


def baseline(sample, base):
    U = sample.units(base)
    cells = pd.read_parquet(U / "cells.parquet")
    fovs = read_fovs(U)
    lab = cells[cells.label.notna() & (cells.cell_global >= 0)].copy()
    ci = pd.Index((lab.position + ":" + lab.cell.astype(str)).to_numpy())
    genes = np.sort(pd.unique(np.concatenate([pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene"]).gene.unique()
                                              for p in fovs])))
    gi = pd.Index(genes)
    rows, cols = [], []
    for p in fovs:
        r = pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["gene", "cell"])
        r = r[r.cell >= 0]
        k = ci.get_indexer((p + ":" + r.cell.astype(str)).to_numpy())
        ok = k >= 0
        rows.append(k[ok])
        cols.append(gi.get_indexer(r.gene.to_numpy()[ok]))
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    X = sp.csr_matrix((np.ones(len(rows), np.float32), (rows, cols)), shape=(len(lab), len(genes)))
    obs = lab.reset_index(drop=True)
    obs.index = pd.Index(obs.cell_global.astype(str).to_numpy())
    return ad.AnnData(X=X, obs=obs[["position", "cell", "cell_global", "label", "family", "n_reads"]],
                      var=pd.DataFrame(index=genes))


def base_clusters(sample, base):
    f = sample.clusters_csv(COMSEG_ARM if base == "comseg" else "orig")
    c = pd.read_csv(f, dtype={"cellbarcode": str, "cluster": str}).set_index("cellbarcode").cluster
    c.index = [strip_sample(n, sample.name) for n in c.index]
    return c


def family_stats(a):
    X = sp.csr_matrix(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    vi = {g: i for i, g in enumerate(a.var_names)}
    lin = {L: np.asarray(X[:, [vi[g] for g in gs if g in vi]].sum(1)).ravel() for L, gs in LINEAGE_MARKERS.items()}
    out = {}
    for f, own in OWN_LINEAGE.items():
        m = (a.obs.family == f).to_numpy()
        if m.sum() < MIN_FAMILY_CELLS:
            continue
        t = float(tot[m].sum())
        sh = {L: 100 * float(v[m].sum()) / max(t, 1) for L, v in lin.items()}
        out[f] = {"cells": int(m.sum()), "reads": round(t, 1), "own": own, "share": {L: round(v, 4) for L, v in sh.items()},
                  "other": round(sum(v for L, v in sh.items() if L != own), 4)}
    return out


def cluster_stats(a, cl, genes):
    c = cl.reindex(a.obs_names).astype(str).to_numpy()
    X = sp.csr_matrix(a.X)
    tot = np.asarray(X.sum(1)).ravel()
    vi = {g: i for i, g in enumerate(a.var_names)}
    gidx = [vi.get(g, -1) for g in genes]
    sub = X[:, [i for i in gidx if i >= 0]].toarray()
    full = np.zeros((a.n_obs, len(genes)), np.float32)
    full[:, [j for j, i in enumerate(gidx) if i >= 0]] = sub
    lg = np.log1p(full * (1e4 / np.maximum(tot, 1e-9))[:, None])
    ids = sorted(set(c) - {"nan"}, key=lambda z: int(z) if z.isdigit() else 10 ** 6)
    mean, pct = [], []
    for k in ids:
        m = c == k
        mean.append(np.round(lg[m].mean(0), 3).tolist())
        pct.append(np.round(100 * (full[m] > 0).mean(0), 1).tolist())
    return ids, mean, pct


def _num(v):
    v = round(float(v), 2)
    return int(v) if v.is_integer() else v


def cluster_sums(a, cl, ids, genes):
    """Per cluster (``ids``, in that order): cells, reads, reads of each lineage's marker genes, reads of each gene of
    ``genes`` (0 where the matrix lacks the gene)."""
    X = sp.csr_matrix(a.X).astype(np.float64)
    c = cl.reindex(a.obs_names).astype(str).to_numpy()
    vi = {g: i for i, g in enumerate(a.var_names)}
    tot = np.asarray(X.sum(1)).ravel()
    lin = {L: np.asarray(X[:, [vi[g] for g in gs if g in vi]].sum(1)).ravel() for L, gs in LINEAGE_MARKERS.items()}
    gidx = [vi.get(g, -1) for g in genes]
    have = [j for j, i in enumerate(gidx) if i >= 0]
    full = np.zeros((a.n_obs, len(genes)))
    if have:
        full[:, have] = X[:, [gidx[j] for j in have]].toarray()
    out = {"n": [], "t": [], "l": {L: [] for L in LINEAGE_MARKERS}, "g": []}
    for k in ids:
        m = c == k
        out["n"].append(int(m.sum()))
        out["t"].append(_num(tot[m].sum()))
        for L in LINEAGE_MARKERS:
            out["l"][L].append(_num(lin[L][m].sum()))
        out["g"].append([_num(v) for v in full[m].sum(0)])
    return out


def evaluate(sample):
    cfg = sample.cfg
    S = sample.name
    mk = pd.read_csv(cfg.marker_table("annotation"))
    out = {"sample": S, "methods": ["none"] + METHODS, "lineages": LINEAGE_MARKERS, "bases": {}}
    pool = {"sample": S, "lineages": LINEAGE_MARKERS, "bases": {}}
    genes = [g for g in dict.fromkeys(mk.gene)]
    for base in BASES:
        if not (sample.units(base) / "cells.parquet").exists():
            continue
        b0 = baseline(sample, base)
        cl = base_clusters(sample, base)
        genes_b = [g for g in genes if g in set(b0.var_names)]
        ids, mean0, pct0 = cluster_stats(b0, cl, genes_b)
        lab_of = b0.obs.assign(cl=cl.reindex(b0.obs_names).astype(str).to_numpy()).groupby("cl").label.agg(
            lambda s_: s_.value_counts().index[0])
        n_of = pd.Series(cl.reindex(b0.obs_names).astype(str).to_numpy()).value_counts()
        B = {"genes": genes_b, "clusters": {"ids": ids, "label": [lab_of.get(k, "") for k in ids],
                                            "n": [int(n_of.get(k, 0)) for k in ids]},
             "families": {"none": family_stats(b0)}, "cluster_stats": {"none": {"mean": mean0, "pct": pct0}},
             "done": ["none"]}
        P = {"none": cluster_sums(b0, cl, ids, genes_b)}
        for m in METHODS:
            f = sample.reassign_run(base, m) / "counts.h5ad"
            if not f.exists():
                continue
            a = ad.read_h5ad(f)
            a = a[a.obs_names.isin(b0.obs_names)].copy()
            B["families"][m] = family_stats(a)
            _, mm, pp = cluster_stats(a, cl, genes_b)
            B["cluster_stats"][m] = {"mean": mm, "pct": pp}
            B["done"].append(m)
            P[m] = {"a": cluster_sums(a, cl, ids, genes_b)}
            if a.n_obs < b0.n_obs:
                P[m]["b"] = cluster_sums(b0[b0.obs_names.isin(a.obs_names)], cl, ids, genes_b)
            print(S, base, m, "cells", a.n_obs, "of", b0.n_obs, "| other-type marker share per family:",
                  {f_: v["other"] for f_, v in B["families"][m].items()}, flush=True)
        print(S, base, "none | other-type marker share per family:",
              {f_: v["other"] for f_, v in B["families"]["none"].items()}, flush=True)
        out["bases"][base] = B
        pool["bases"][base] = P
    f = sample.reassign_eval
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(out, separators=(",", ":")))
    sample.reassign_pool.write_text(json.dumps(pool, separators=(",", ":")))
    print("wrote", f, "and", sample.reassign_pool.name, flush=True)
    return f
