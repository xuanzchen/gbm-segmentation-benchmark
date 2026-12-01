"""Depth-fair numbers of the comparison: other-type marker reads, and dot plots at equal depth.

A bigger but pure cell keeps the same marker shares; a cell that takes in a neighbour's RNA raises the share of the
neighbour's lineage. So per arm and family the purity metric is pooled over the family's cells: reads of each
lineage's marker genes / all reads (``families.PURITY_LINEAGES``; only genes on the panel of every arm). Depth is
equalised by thinning every cell to ~100 reads (binomial, p = 100 / reads; cells with < 100 reads left out).

``add_purity(sample)`` adds to the page data of ``segbench viewer-export``:

- ``joint.main.eq`` = {mean, pct, n}: the main dot plot (rows family x arm, same order and genes) after thinning;
- ``purity`` = rows {family, arm, cells, reads, own, lin: {lineage: reads of its marker genes}} for tumour, normal
  glia, myeloid, vascular, oligodendrocyte;
- ``purity_markers`` = the marker genes per lineage;
- ``overview[arm].foreign_nontumour`` = other-lineage marker reads / all reads, pooled over the non-tumour families.

``fair_compare(sample)`` writes the same shares per arm and family as a table (``metrics/fair_compare.csv``), with
``det100`` = % of the family's cells with >= 1 read of the lineage after thinning and ``kept`` = % of the family's
cells with >= 100 reads.
"""
import json

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..config import strip_sample
from ..families import FAMILIES, FAMILY_OF, PURITY_LINEAGES, PURITY_OWN
from .arms import cell_table, manual_labels

N = 100
FAIR_FAMILIES = ["tumour", "glia", "myeloid", "vascular", "oligo"]


def load_counts(sample, arm, man):
    """Raw counts (int64, cells x genes), gene names and family per cell of the arm's labelled cells."""
    t = cell_table(sample, arm, man)
    a = ad.read_h5ad(sample.afte_h5ad(arm))
    a.obs_names = [strip_sample(n, sample.name) for n in a.obs_names]
    keep = t.index.intersection(a.obs_names)
    a = a[keep]
    X = sp.csr_matrix(a.layers["totalRNA_raw"]).astype(np.int64)
    return X, list(a.var_names), t.loc[keep, "label"]


def add_purity(sample):
    cfg = sample.cfg
    F = sample.viewer_json
    arms = cfg.viewer_arms
    man = manual_labels(sample)
    d = json.loads(F.read_text())
    data = {}
    for arm in arms:
        X, var, label = load_counts(sample, arm, man)
        data[arm] = (X, var, label.map(FAMILY_OF).to_numpy())
    panel = set.intersection(*[set(v[1]) for v in data.values()])
    lin = {k: [g for g in v if g in panel] for k, v in PURITY_LINEAGES.items()}
    genes = d["genes"]
    rng = np.random.default_rng(0)
    eq, pur = {}, []
    for arm, (X, var, fam) in data.items():
        vi = {g: i for i, g in enumerate(var)}
        reads = np.asarray(X.sum(1)).ravel()
        ok = reads >= N
        T = X[ok].tocsr().astype(np.float64)
        T.data = rng.binomial(T.data.astype(np.int64), np.repeat(N / reads[ok], np.diff(T.indptr))).astype(np.float64)
        T.eliminate_zeros()
        tot = np.asarray(T.sum(1)).ravel()
        T = sp.csr_matrix(T.multiply(1e4 / np.maximum(tot, 1)[:, None]))
        T.data = np.log1p(T.data)
        gi = [vi[g] for g in genes]
        Tg = T[:, gi].toarray()
        famT = fam[ok]
        for f, _, _, _ in FAMILIES:
            m = famT == f
            if m.sum():
                eq[(f, arm)] = (np.round(Tg[m].mean(0), 3).tolist(), np.round(100 * (Tg[m] > 0).mean(0), 1).tolist(),
                                int(m.sum()))
            if f in PURITY_OWN and (fam == f).sum() >= 30:
                mm = fam == f
                pur.append({"family": f, "arm": arm, "cells": int(mm.sum()), "reads": int(reads[mm].sum()),
                            "own": PURITY_OWN[f], "lin": {L: int(X[mm][:, [vi[g] for g in gs]].sum()) for L, gs in lin.items()}})
        nt = [p for p in pur if p["arm"] == arm and p["family"] != "tumour"]
        fr = sum(sum(v for L, v in p["lin"].items() if L != p["own"]) for p in nt)
        rr = sum(p["reads"] for p in nt)
        d["overview"][arm]["foreign_nontumour"] = fr / rr if rr else None
    jm = d["joint"]["main"]
    zero = [0.0] * len(genes)
    jm["eq"] = {"mean": [eq.get((r["family"], r["arm"]), (zero, zero, 0))[0] for r in jm["rows"]],
                "pct": [eq.get((r["family"], r["arm"]), (zero, zero, 0))[1] for r in jm["rows"]],
                "n": [eq.get((r["family"], r["arm"]), (zero, zero, 0))[2] for r in jm["rows"]], "reads": N}
    d["purity"] = pur
    d["purity_markers"] = lin
    F.write_text(json.dumps(d, separators=(",", ":")))
    print("wrote", F, f"{F.stat().st_size / 1e6:.2f} MB;", "non-tumour other-type share:",
          {a: round(100 * d["overview"][a]["foreign_nontumour"], 2) for a in arms if d["overview"][a]["foreign_nontumour"]},
          flush=True)


def fair_compare(sample):
    cfg = sample.cfg
    S = sample.name
    man = manual_labels(sample)
    data = {}
    for arm in cfg.viewer_arms:
        X, var, label = load_counts(sample, arm, man)
        fam = label.map(FAMILY_OF).to_numpy()
        data[arm] = (X, var, np.where(np.isin(fam, FAIR_FAMILIES), fam, "other"))
    panel = set.intersection(*[set(v[1]) for v in data.values()])
    lin = {k: [g for g in v if g in panel] for k, v in PURITY_LINEAGES.items()}
    print(S, "marker genes used:", {k: " ".join(v) for k, v in lin.items()}, flush=True)
    rng = np.random.default_rng(0)
    rows = []
    for arm, (X, var, fam) in data.items():
        vi = {g: i for i, g in enumerate(var)}
        reads = np.asarray(X.sum(1)).ravel()
        ok = reads >= N
        T = X[ok].tocsr().copy()
        p = np.repeat(N / reads[ok], np.diff(T.indptr))
        T.data = rng.binomial(T.data, p)
        T.eliminate_zeros()
        famT = fam[ok]
        for f in FAIR_FAMILIES:
            m = fam == f
            if m.sum() < 30:
                continue
            r = {"sample": S, "arm": arm, "family": f, "cells": int(m.sum()), "median_reads": float(np.median(reads[m])),
                 "kept": round(100 * float(ok[m].mean()), 1), "own": PURITY_OWN[f]}
            tot = reads[m].sum()
            mt = famT == f
            for L, gs in lin.items():
                ix = [vi[g] for g in gs]
                r[f"share_{L}"] = round(100 * float(X[m][:, ix].sum()) / max(tot, 1), 3)
                r[f"det100_{L}"] = (round(100 * float((np.asarray(T[mt][:, ix].sum(1)).ravel() > 0).mean()), 1)
                                    if mt.sum() else np.nan)
            rows.append(r)
    out = pd.DataFrame(rows)
    f_ = sample.fair_compare_csv
    f_.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(f_, index=False)
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(out.drop(columns=["sample"]).to_string(index=False), flush=True)
    return out
