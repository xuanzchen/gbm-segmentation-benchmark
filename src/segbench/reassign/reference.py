#!/usr/bin/env python3
"""RCTD reference for SPLIT from the Core GBmap atlas (a downloaded file: run this script in isolated mode,
``python -I reference.py GBMAP_H5AD OUT_DIR``, on a compute node; it imports nothing from the package).

Cell types = annotation_level_3 (20 types); up to 1000 random cells per type (seed 0); raw counts (raw/X) with gene
symbols (var.feature_name). Writes OUT_DIR/counts.mtx (genes x cells, integer), genes.txt, cells.csv (cell, cell_type,
nUMI), summary.txt, and class_df.csv (annotation_level_3 -> the annotation_level_2 most of its cells have: RCTD's
class_df).
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp


def build_reference(gbmap, out_dir, per_type=1000, seed=0):
    O = Path(out_dir)
    O.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(gbmap, backed="r")
    ct = a.obs["annotation_level_3"].astype(str)
    rng = np.random.default_rng(seed)
    pick = []
    for t, idx in ct.groupby(ct).groups.items():
        ii = a.obs_names.get_indexer(idx)
        pick.append(np.sort(rng.permutation(ii)[:per_type]))
    pick = np.sort(np.concatenate(pick))
    raw = a.raw.X if a.raw is not None else None
    X = raw[pick] if raw is not None else a.X[pick]
    X = sp.csr_matrix(X)
    X.data = np.round(X.data).astype(np.int32)
    genes = a.var["feature_name"].astype(str).to_numpy() if "feature_name" in a.var else a.var_names.to_numpy()
    keep = ~pd.Series(genes).duplicated().to_numpy()
    X, genes = X[:, keep], genes[keep]
    scipy.io.mmwrite(str(O / "counts.mtx"), X.T.tocoo().astype(np.int32), field="integer")
    (O / "genes.txt").write_text("\n".join(genes) + "\n")
    cells = pd.DataFrame({"cell": a.obs_names[pick], "cell_type": ct.iloc[pick].to_numpy(),
                          "nUMI": np.asarray(X.sum(1)).ravel()})
    cells.to_csv(O / "cells.csv", index=False)
    s = cells.cell_type.value_counts().to_string()
    (O / "summary.txt").write_text(f"{len(cells)} cells x {len(genes)} genes\n{s}\n")
    print(f"{len(cells)} cells x {len(genes)} genes\n{s}", flush=True)
    x = pd.crosstab(a.obs["annotation_level_3"].astype(str), a.obs["annotation_level_2"].astype(str))
    m = x.idxmax(axis=1).rename("class").rename_axis("cell_type").reset_index()
    m.to_csv(O / "class_df.csv", index=False)
    print(m.to_string(index=False), flush=True)


if __name__ == "__main__":
    build_reference(sys.argv[1], sys.argv[2])
