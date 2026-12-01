"""Data of the comparison page for one sample (``viewer/data/<S>.json``).

Arms: the study config's ``viewer_arms`` (orig = the labmate's R40 result with his clusters and labels; the others =
our runs of his pipeline with his settings of the sample, labelled by hand). Labels are shown by family. Contents:

- ``overview``: cells, median reads per cell, reads in QC cells per arm (and their ratio to orig), family shares;
- ``clusters``: per arm its own clusters, their label, size, median reads, and mean log(CP10k + 1) / % of cells with
  a read of every gene of the marker groups (the cluster dot plot);
- ``joint.main``: 15k random cells per arm embedded together (2000 HVG of the pool, PCA 30, 20 neighbours, UMAP seed
  0), and each arm's own UMAP; dot-plot rows family x arm over all cells of the arm, with the label mix of each row;
- ``spatial``: up to 60k random cells per arm, stitched x / y of the cell centre (one box per sample), family, label.

Marker groups: the labmate's annotation marker table (cell types, tumour states) plus the 6 genes most specific to
each family in his result. ``segbench viewer-purity`` adds the equal-depth dot plot and the purity table.
"""
import base64
import json

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

from ..config import strip_sample
from ..families import FAMILIES, FAMILY_OF
from .arms import cell_table, manual_labels

NJ, NSP = 15000, 60000
GROUP_LINEAGE = {"TAM": "myeloid", "TAM_state": "myeloid", "TAM_monocyte_program": "myeloid", "Microglia": "myeloid",
                 "DC": "myeloid", "Astrocyte": "glia", "OPC": "glia", "OLG": "oligo", "Neuron": "neuron",
                 "Vascular": "vascular", "T": "immune", "B": "immune", "Plasma": "immune", "Mast": "immune",
                 "AC_like": "tumour", "OPC_like": "tumour", "NPC_like": "tumour", "MES_like": "tumour",
                 "ECM-like": "tumour", "prolif": "tumour"}
STATES = ["AC_like", "OPC_like", "NPC_like", "MES_like", "ECM-like", "prolif"]


def b64(arr, dt):
    return base64.b64encode(np.ascontiguousarray(arr, dtype=dt).tobytes()).decode()


def q16(v, lo, hi):
    return b64(np.round((np.asarray(v, float) - lo) / max(hi - lo, 1e-9) * 65535).clip(0, 65535), "<u2")


def coords(u):
    lo, hi = u.min(0), u.max(0)
    return {"x": q16(u[:, 0], lo[0], hi[0]), "y": q16(u[:, 1], lo[1], hi[1]),
            "box": [float(lo[0]), float(hi[0]), float(lo[1]), float(hi[1])]}


def idx(v):
    v = np.asarray(v)
    return b64(v, "u1") if v.max(initial=0) < 255 else b64(v, "<u2")


def stats(a, groups, genes):
    X = a[:, genes].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    g = np.asarray(groups)
    return pd.DataFrame(X, columns=genes).groupby(g).mean(), pd.DataFrame(X > 0, columns=genes).groupby(g).mean() * 100


def load_arm(sample, arm, man):
    """Cells of the arm with family, his UMAP and the stitched centre; X = log(CP10k + 1) of the raw counts."""
    S = sample.name
    t = cell_table(sample, arm, man)
    centres = sample.atlas_raw()[2] if arm == "orig" else sample.arm_centres(arm)
    unknown = sorted(set(t.label) - set(FAMILY_OF))
    assert not unknown, (arm, unknown)
    t["family"] = t.label.map(FAMILY_OF)
    cc = pd.read_csv(centres, usecols=["cell_barcode", "column", "row"], dtype={"cell_barcode": str}).drop_duplicates(
        "cell_barcode").set_index("cell_barcode")
    t["sx"], t["sy"] = cc.column.reindex(t.index).to_numpy(), cc.row.reindex(t.index).to_numpy()
    a = ad.read_h5ad(sample.afte_h5ad(arm))
    a.obs_names = [strip_sample(n, S) for n in a.obs_names]
    keep = t.index.intersection(a.obs_names)
    assert len(keep) > 0.99 * len(t), (arm, len(keep), len(t))
    a = a[keep].copy()
    a.X = sp.csr_matrix(a.layers["totalRNA_raw"]).astype(np.float32)
    for k_ in list(a.layers):
        del a.layers[k_]
    a.obs["reads"] = np.asarray(a.X.sum(1)).ravel()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    for c in ["cluster", "label", "family", "umap_1", "umap_2", "sx", "sy"]:
        a.obs[c] = t.loc[keep, c].to_numpy()
    print(f"{S} {arm}: {a.n_obs} cells; centres found for {np.isfinite(a.obs.sx.astype(float)).mean():.4f}; "
          f"families {a.obs.family.value_counts().to_dict()}", flush=True)
    return a


def embed(x, n_hvg):
    sc.pp.highly_variable_genes(x, n_top_genes=n_hvg, flavor="seurat")
    y = x[:, x.var.highly_variable].copy()
    sc.pp.scale(y, max_value=10)
    sc.tl.pca(y, n_comps=30, random_state=0)
    sc.pp.neighbors(y, n_neighbors=20, random_state=0)
    sc.tl.umap(y, random_state=0)
    return y


def own_coords(obs):
    """each arm's own UMAP (his pipeline, his settings; orig = his UMAP), scaled per arm"""
    ux = np.nan_to_num(obs["umap_1"].astype(float).to_numpy())
    uy = np.nan_to_num(obs["umap_2"].astype(float).to_numpy())
    am = obs["arm"].astype(str).to_numpy()
    X, Y, boxes = np.zeros(len(ux)), np.zeros(len(uy)), {}
    for a_ in np.unique(am):
        m = am == a_
        x0_, x1_, y0_, y1_ = ux[m].min(), ux[m].max(), uy[m].min(), uy[m].max()
        X[m] = (ux[m] - x0_) / max(x1_ - x0_, 1e-9) * 65535
        Y[m] = (uy[m] - y0_) / max(y1_ - y0_, 1e-9) * 65535
        boxes[a_] = [float(x0_), float(x1_), float(y0_), float(y1_)]
    return {"x": b64(np.round(X).clip(0, 65535), "<u2"), "y": b64(np.round(Y).clip(0, 65535), "<u2"), "box": boxes}


def pool(parts):
    x = ad.concat(parts, join="inner", label="arm", index_unique="|")
    x.obs["arm"] = x.obs["arm"].astype(str)
    return x


def export_viewer(sample):
    cfg = sample.cfg
    S, RES, K = sample.name, sample.atlas_res, sample.atlas_k
    arms_cfg = cfg.viewer_arms
    man = manual_labels(sample)
    data = {a: load_arm(sample, a, man) for a in arms_cfg}
    arms = list(data)
    panel = set.intersection(*[set(d.var_names) for d in data.values()])
    fams = [f for f, _, _, _ in FAMILIES if any((d.obs.family == f).any() for d in data.values())]
    labels = [l for _, _, _, ls in FAMILIES for l in ls if any((d.obs.label == l).any() for d in data.values())]
    LI = {l: i for i, l in enumerate(labels)}

    # ---- marker groups: his table (cell types, tumour states) + the 6 genes most specific to each family in his result
    mk = pd.read_csv(cfg.marker_table("annotation"))
    mk = mk[mk.gene.isin(panel)]
    groups = []
    for g, v in mk.groupby("marker_group", sort=False):
        if g in GROUP_LINEAGE:
            groups.append({"id": f"{'st' if g in STATES else 'mk'}:{g}", "section": "states" if g in STATES else "markers",
                           "label": g.replace("_", "-") if g in STATES else g, "lineage": GROUP_LINEAGE[g],
                           "genes": list(v.gene)})
    ref = data["orig"]
    big = [f for f in fams if f not in ("mixed", "low") and (ref.obs.family == f).sum() >= 100]
    for f in big:
        m = (ref.obs.family == f).to_numpy()
        others = [u for u in big if u != f]
        if not others:
            continue
        mi = np.asarray(ref.X[m].mean(0)).ravel()
        mo = np.max([np.asarray(ref.X[(ref.obs.family == u).to_numpy()].mean(0)).ravel() for u in others], axis=0)
        pc = np.asarray((ref.X[m] > 0).mean(0)).ravel()
        s_ = pd.Series(np.where(pc >= 0.2, mi - mo, -np.inf), index=ref.var_names)
        top = [g for g in s_[np.isfinite(s_)].sort_values(ascending=False).index if g in panel][:6]
        if top:
            groups.append({"id": f"spec:{f}", "section": "specific", "label": dict((x[0], x[1]) for x in FAMILIES)[f],
                           "lineage": f, "genes": top})
    genes = list(dict.fromkeys(g for gr in groups for g in gr["genes"]))
    default = {"main": [g["id"] for g in groups if g["section"] == "markers"]}

    out = {"sample": S, "normal": bool(sample.normal), "res": RES, "k": K, "genes": genes, "groups": groups,
           "defaults": default, "families": [{"key": f, "name": n, "color": c, "labels": [l for l in ls if l in LI]}
                                             for f, n, c, ls in FAMILIES if f in fams],
           "labels": [{"name": l, "family": FAMILY_OF[l]} for l in labels],
           "arms": [{"key": a, "label": cfg.arm(a)["name"], "short": cfg.arm(a)["short"]} for a in arms]}
    FIp = {f: i for i, f in enumerate(fams)}
    o_reads = float(data["orig"].obs.reads.sum())
    out["overview"] = {a: {"cells": int(d.n_obs), "median_reads": float(np.median(d.obs.reads)),
                           "reads_in_cells": float(d.obs.reads.sum()), "reads_vs_orig": float(d.obs.reads.sum() / o_reads),
                           "family_share": {f: float((d.obs.family == f).mean()) for f in fams}} for a, d in data.items()}
    # ---- per arm its own clusters, their label, size, median reads, and the dot-plot numbers of the marker genes
    out["clusters"] = {}
    for a, d in data.items():
        cid = d.obs["cluster"].astype(str).to_numpy()
        cmean, cpct = stats(d, cid, genes)
        ids = sorted(set(cid), key=lambda z: (0, int(z)) if z.isdigit() else (1, z))
        lab = pd.Series(d.obs["label"].astype(str).to_numpy()).groupby(cid).agg(lambda s_: s_.value_counts().index[0])
        rd = pd.Series(d.obs["reads"].astype(float).to_numpy()).groupby(cid).median()
        nn = pd.Series(cid).value_counts()
        out["clusters"][a] = {"ids": ids, "label": [lab[i] for i in ids], "n": [int(nn[i]) for i in ids],
                              "med_reads": [float(rd[i]) for i in ids],
                              "mean": np.round(cmean.loc[ids, genes].to_numpy(), 3).tolist(),
                              "pct": np.round(cpct.loc[ids, genes].to_numpy(), 1).tolist()}
    print("clusters per method:", {a: len(v["ids"]) for a, v in out["clusters"].items()}, flush=True)

    AI = {a: i for i, a in enumerate(arms)}
    rng = np.random.default_rng(1)
    out["joint"] = {"main": {}, "sub": {}}
    J = pool({a: d[rng.permutation(d.n_obs)[:NJ]] for a, d in data.items()})
    y = embed(J, 2000)
    fstats = {a: stats(d, d.obs.family.astype(str).to_numpy(), genes) for a, d in data.items()}
    rows, mm, pp = [], [], []
    for f in fams:
        for a, d in data.items():
            m = (d.obs.family == f).to_numpy()
            n = int(m.sum())
            mix = d.obs.label[m].value_counts(normalize=True)
            rows.append({"family": f, "arm": a, "n": n, "share": n / d.n_obs,
                         "mix": {k: round(float(v), 4) for k, v in mix.items() if v >= 0.005}})
            mean, pct = fstats[a]
            mm.append(mean.loc[f, genes].to_numpy() if n else np.zeros(len(genes)))
            pp.append(pct.loc[f, genes].to_numpy() if n else np.zeros(len(genes)))
    out["joint"]["main"] = {"umap": coords(y.obsm["X_umap"]), "arm": idx(J.obs.arm.astype(object).map(AI).to_numpy()),
                            "family": idx(J.obs.family.astype(object).map(FIp).to_numpy()),
                            "label": idx(J.obs.label.astype(object).map(LI).to_numpy()),
                            "rows": rows, "mean": np.round(np.array(mm), 3).tolist(),
                            "pct": np.round(np.array(pp), 1).tolist(), "own": own_coords(J.obs)}
    print(f"joint main: {J.n_obs} cells", flush=True)

    # ---- tissue maps: one box per sample so the arms line up
    allx = np.concatenate([d.obs.sx.astype(float).to_numpy() for d in data.values()])
    ally = np.concatenate([d.obs.sy.astype(float).to_numpy() for d in data.values()])
    fin = np.isfinite(allx) & np.isfinite(ally)
    x0, x1 = np.quantile(allx[fin], [0.0005, 0.9995])
    y0, y1 = np.quantile(ally[fin], [0.0005, 0.9995])
    out["spatial"] = {"box": [float(x0), float(x1), float(y0), float(y1)], "px_um": cfg.xy_um, "arms": {}}
    rs = np.random.default_rng(2)
    for a, d in data.items():
        o = d.obs[np.isfinite(d.obs.sx.astype(float)) & np.isfinite(d.obs.sy.astype(float))]
        o = o.iloc[rs.permutation(len(o))[:NSP]]
        out["spatial"]["arms"][a] = {"n_all": int(d.n_obs), "x": q16(o.sx.astype(float), x0, x1),
                                     "y": q16(o.sy.astype(float), y0, y1),
                                     "family": idx(o.family.astype(object).map(FIp).to_numpy()),
                                     "label": idx(o.label.astype(object).map(LI).to_numpy())}
    f_ = sample.viewer_json
    f_.parent.mkdir(parents=True, exist_ok=True)
    f_.write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", f_, f"{f_.stat().st_size / 1e6:.2f} MB", flush=True)
    return f_
