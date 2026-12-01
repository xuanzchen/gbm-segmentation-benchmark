"""Marker-only cluster labels from the labmate's v02 marker groups, and how well they reproduce the other labels.

Per cluster (his clusters for "orig"; our run of his pipeline for the other arms, his k / resolution of the sample):
the mean log(CP10k + 1) of each marker group, z-scored over the arm's clusters. A group counts only where it is really
expressed: cluster mean >= half of its maximum over the arm's clusters, z >= 0.5 and >= 30% of the cluster's cells
with a read of the group. Rule, decided on his own labels before looking at the other arms:

1. no group expressed: "low" when the median reads are below half of the arm's median, else "unresolved";
2. top group prolif, or a glial top group with prolif also expressed (tumour samples): Malig.cand;
3. the two top groups belong to different broad lineages and both have z >= 1.0: "mixed";
4. ECM-like: Vascular when the vascular group is also expressed, else ECM_like;
5. glial groups are named by sample type (normal tissue: Astrocytes / OPC / Neuron; tumour: AC_like / OPC_like /
   NPC_like / MES_like); otherwise the label of the top group.

Agreement with his labels (orig) or with the borrowed draft (other arms): share of cells whose cluster gets the same
label, and the same family. Writes ``annot_atlas/marker_<v>/<arm>_map.csv``.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..config import strip_sample
from .draft import GROUP_LABEL

FAM = {l: "tumour" for l in ["Malig.cand", "Malig.cand.low", "AC_like", "OPC_like", "NPC_like", "MES_like", "ECM_like"]}
FAM.update({"TAM": "myeloid", "Microglia": "myeloid", "DC": "myeloid", "OLG": "oligo", "OLG_like": "oligo",
            "TAM_ECM-mixed": "mixed", "TAM_Glial-mixed": "mixed", "Glial-mixed": "mixed", "mixed": "mixed",
            "unresolved": "low", "low": "low"})
# his Malig.cand.low is "low-complexity" tumour; for the family match it counts with unresolved as low
FAM["Malig.cand.low"] = "low"
Z_MIX = 1.0
BROAD = {"Astrocyte": "glial", "OPC": "glial", "AC_like": "glial", "OPC_like": "glial", "NPC_like": "glial",
         "MES_like": "glial", "Neuron": "glial", "prolif": "glial", "TAM": "myeloid", "TAM_state": "myeloid",
         "TAM_monocyte_program": "myeloid", "Microglia": "myeloid", "DC": "myeloid", "Vascular": "vascular",
         "ECM-like": "vascular", "OLG": "oligo", "T": "lymphoid", "B": "lymphoid", "Plasma": "lymphoid", "Mast": "mast"}
GLIAL_NORMAL = {"Astrocyte": "Astrocytes", "AC_like": "Astrocytes", "MES_like": "Astrocytes", "OPC": "OPC",
                "OPC_like": "OPC", "NPC_like": "Neuron", "Neuron": "Neuron"}
GLIAL_TUMOUR = {"Astrocyte": "AC_like", "AC_like": "AC_like", "MES_like": "MES_like", "OPC": "OPC_like",
                "OPC_like": "OPC_like", "NPC_like": "NPC_like", "Neuron": "NPC_like"}


def fam(l):
    return FAM.get(l, l)


def marker_labels(sample, arm):
    cfg = sample.cfg
    S = sample.name
    v = cfg.atlas["markers_version"]
    out_dir = sample.work / "annot_atlas" / f"marker_{v}"
    out_dir.mkdir(parents=True, exist_ok=True)
    mk = pd.read_csv(cfg.marker_table("cluster_" + v))
    cl = pd.read_csv(sample.clusters_csv(arm), dtype={"cellbarcode": str, "cluster": str}).set_index("cellbarcode").cluster
    a = ad.read_h5ad(sample.afte_h5ad(arm))
    a.obs_names = [strip_sample(n, S) for n in a.obs_names]
    a = a[a.obs_names.isin(cl.index)]
    raw = sp.csr_matrix(a.layers["totalRNA_raw"]).astype(np.float32)
    reads = np.asarray(raw.sum(1)).ravel()
    X = raw.multiply(1e4 / np.maximum(reads, 1)[:, None]).tocsr()
    X.data = np.log1p(X.data)
    c = cl.reindex(a.obs_names).to_numpy()
    groups = {g: [x for x in v_.gene if x in a.var_names] for g, v_ in mk.groupby("marker_group")}
    groups = {g: v_ for g, v_ in groups.items() if v_ and g in GROUP_LABEL}
    ids = sorted(set(c), key=lambda x: int(x))
    sc, det = {}, {}
    med = {}
    for k in ids:
        r = np.flatnonzero(c == k)
        mean = np.asarray(X[r].mean(0)).ravel()
        sc[k] = {g: float(mean[a.var_names.get_indexer(v_)].mean()) for g, v_ in groups.items()}
        det[k] = {g: float((X[r][:, a.var_names.get_indexer(v_)].sum(1) > 0).mean()) for g, v_ in groups.items()}
        med[k] = float(np.median(reads[r]))
    sc, det = pd.DataFrame(sc).T, pd.DataFrame(det).T
    z = (sc - sc.mean()) / sc.std(ddof=0).replace(0, 1)
    m_all = float(np.median(reads))
    scaled = sc / sc.max().replace(0, 1)
    rows = []
    for k in ids:
        ok = [g for g in z.columns if scaled.loc[k, g] >= 0.5 and z.loc[k, g] >= 0.5 and det.loc[k, g] >= 0.3]
        cand = z.loc[k, ok].sort_values(ascending=False)
        if not len(cand) and med[k] < m_all / 2:   # markers first, reads only when no group is expressed
            lab, why = "low", "median reads < half of the arm's median"
        elif not len(cand):   # no group expressed, normal reads
            lab, why = "unresolved", "no marker group clearly expressed"
        else:
            g1 = cand.index[0]
            other = [g for g in cand.index[1:] if BROAD[g] != BROAD[g1] and cand[g] >= Z_MIX]
            if g1 == "prolif" or (BROAD[g1] == "glial" and "prolif" in cand.index and not sample.normal):
                lab, why = "Malig.cand", "cycling" if g1 == "prolif" else f"top {g1} + cycling"
            elif other and cand.iloc[0] >= Z_MIX:
                lab, why = "mixed", f"{g1} {cand.iloc[0]:.1f} + {other[0]} {cand[other[0]]:.1f}"
            elif g1 == "ECM-like":
                lab = "Vascular" if "Vascular" in cand.index else "ECM_like"
                why = "ECM + vascular" if lab == "Vascular" else "top ECM-like"
            elif BROAD[g1] == "glial":
                lab = (GLIAL_NORMAL if sample.normal else GLIAL_TUMOUR)[g1]
                why = f"top {g1} ({'normal' if sample.normal else 'tumour'} sample)"
            else:
                lab, why = GROUP_LABEL[g1], f"top {g1} {cand.iloc[0]:.1f}"
        zz = z.loc[k].sort_values(ascending=False)
        rows.append({"sample_id": S, "cluster": k, "marker_label": lab, "why": why, "n_cells": int((c == k).sum()),
                     "median_reads": med[k], "top1": zz.index[0], "z1": round(float(zz.iloc[0]), 2), "top2": zz.index[1],
                     "z2": round(float(zz.iloc[1]), 2), "expressed_groups": " ".join(cand.index)})
    out = pd.DataFrame(rows)
    if arm == "orig":
        his = pd.read_csv(sample.atlas_map(), dtype={"cluster": str}).set_index("cluster").rough_celltype
    else:
        dm = sample.draft_dir / f"{arm}_map.csv"
        his = pd.read_csv(dm, dtype={"cluster": str}).set_index("cluster").rough_celltype if dm.exists() else None
    if his is not None:
        out["other_label"] = out.cluster.map(his)
        out["same_label"] = out.marker_label == out.other_label
        out["same_family"] = out.marker_label.map(fam) == out.other_label.map(fam)
        w = out.n_cells / out.n_cells.sum()
        print(f"{S} {arm}: {len(out)} clusters; vs {'his labels' if arm == 'orig' else 'borrowed labels'}: same label "
              f"{100 * (w * out.same_label).sum():.0f}% of cells, same family {100 * (w * out.same_family).sum():.0f}%",
              flush=True)
    out.to_csv(out_dir / f"{arm}_map.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 45):
        cols = ["cluster", "n_cells", "marker_label", "why"] + (["other_label", "same_family"] if his is not None else [])
        print(out[cols].to_string(index=False), flush=True)
    return out
