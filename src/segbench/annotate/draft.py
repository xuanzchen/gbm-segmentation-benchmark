"""Draft cluster -> cell type map of one arm, borrowed from the labmate's labels of the R40 result by shared reads.

All arms share the reads (same spot table, same stitching; tile coordinates checked identical), so each read of the
arm is matched on (x, y, z, gene with its RNA suffix) to the same read of his R40 result (his atlas input points). A
cell of the arm takes the label (his rough_celltype) carried by most of its matched reads that sit in his annotated
cells. Per cluster of the arm (our run of his pipeline with his k and resolution of the sample): the share of the
cluster's labelled cells per label; draft = the top label when >= 50% of them carry it; when no label but one family
holds half (tumour: Malig.cand; myeloid / oligodendrocyte: the family member most cells carry), the family label; else
"unresolved". Also "unresolved" when the cluster has <= 5 significant markers (his r006) and its median reads are below
half of the arm's median.

Marker check: per cluster, the mean of each of his marker groups (totalRNA_log of the arm's afTE h5ad, z-scored over
the arm's clusters); its top group and whether that group's label equals the draft.

Arm "orig": his own clusters and labels, written in the same format. Writes ``annot_atlas/draft_<v>/<arm>_map.csv``
and ``<arm>_cells.csv.gz``.
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..config import strip_sample

# his marker groups -> his labels (prolif: his cycling tumour clusters are Malig.cand; TAM_state / monocyte: TAM)
GROUP_LABEL = {"TAM": "TAM", "TAM_state": "TAM", "TAM_monocyte_program": "TAM", "Microglia": "Microglia",
               "Astrocyte": "Astrocytes", "OLG": "OLG", "OPC": "OPC", "Neuron": "Neuron", "Vascular": "Vascular", "T": "T",
               "B": "B", "Plasma": "Plasma", "Mast": "Mast", "DC": "DC", "AC_like": "AC_like", "OPC_like": "OPC_like",
               "NPC_like": "NPC_like", "MES_like": "MES_like", "ECM-like": "ECM_like", "prolif": "Malig.cand"}
# label families of the draft: when no single label holds half of a cluster but one family does, the cluster takes the
# family label (tumour: Malig.cand; myeloid / oligodendrocyte: the family member most cells carry)
FAMILY = {l: "tumour" for l in ["Malig.cand", "Malig.cand.low", "AC_like", "OPC_like", "NPC_like", "ECM_like", "MES_like"]}
FAMILY.update({"TAM": "myeloid", "Microglia": "myeloid", "DC": "myeloid", "OLG": "oligo", "OLG_like": "oligo"})
FAMILY_LABEL = {"tumour": "Malig.cand", "myeloid": None, "oligo": None}


def read_key(x, y, z, g):
    """one int64 per read; x, y shifted by 4096 so small negative stitched coordinates stay distinct"""
    return (((x.astype(np.int64) + 4096) * 65536 + (y.astype(np.int64) + 4096)) * 128 + z.astype(np.int64)) * 16384 + g.astype(np.int64)


def his_cells(sample):
    key = sample.cluster_key
    m = pd.read_csv(sample.atlas_annotation(), usecols=["cell_barcode", "rough_celltype", key],
                    dtype={"cell_barcode": str, key: str})
    return m.set_index("cell_barcode")


def draft_labels(sample, arm):
    cfg = sample.cfg
    S, KEY = sample.name, sample.cluster_key
    out_dir = sample.draft_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    his = his_cells(sample)
    if arm == "orig":
        cells = pd.DataFrame({"cluster": his[KEY], "label": his.rough_celltype.fillna("unresolved"), "frac": 1.0,
                              "matched_reads": np.nan})
        cells.index.name = "cell"
        mp = pd.read_csv(sample.atlas_map(), dtype={"cluster": str})
        out = mp[[c for c in ["sample_id", "cluster", "rough_celltype", "manual_annotation", "initial_annotation",
                              "confidence", "supporting_markers", "notes"] if c in mp.columns]].copy()
        out["n_cells"] = out.cluster.map(cells.cluster.value_counts()).fillna(0).astype(int)
        cells.to_csv(out_dir / f"{arm}_cells.csv.gz")
        out.to_csv(out_dir / f"{arm}_map.csv", index=False)
        print(out[["cluster", "rough_celltype", "n_cells"]].to_string(index=False))
        return out

    # ---- clusters of the arm (his k / resolution), its reads and his reads
    cl = pd.read_csv(sample.annot(arm) / "save102" / S / f"{S}_cell_clusters.csv.gz",
                     dtype={"cellbarcode": str, KEY: str})
    cl = cl.set_index("cellbarcode")[KEY]
    ar = pd.read_csv(sample.arm_reads(arm), usecols=["gene_name", "column", "row", "z", "cell_barcode"],
                     dtype={"gene_name": "category", "column": np.int32, "row": np.int32, "z": np.int16,
                            "cell_barcode": np.int64})
    ar = ar[ar.cell_barcode.astype(str).isin(cl.index)]
    hr = pd.read_parquet(sample.atlas_raw()[1], columns=["feature_name", "x", "y", "z", "cell_barcode"])
    genes = pd.Index(sorted(set(ar.gene_name.cat.categories) | set(hr.feature_name.unique())))
    assert len(genes) < 16384, len(genes)
    ka = read_key(ar.column.to_numpy(), ar.row.to_numpy(), ar.z.to_numpy(), genes.get_indexer(ar.gene_name.astype(str)))
    kh = read_key(hr.x.to_numpy(), hr.y.to_numpy(), hr.z.to_numpy(), genes.get_indexer(hr.feature_name.astype(str)))
    hlab = hr.cell_barcode.astype(str).map(his.rough_celltype).to_numpy()   # NaN: his read outside his annotated cells
    h = pd.DataFrame({"k": kh, "lab": hlab}).drop_duplicates("k")
    a = pd.DataFrame({"k": ka, "cell": ar.cell_barcode.astype(str).to_numpy()})
    m = a.merge(h, on="k", how="left")
    print(f"{S} {arm}: {len(a):,} reads in QC cells, {m.lab.notna().mean():.3f} matched to his annotated cells; "
          f"{np.isin(ka, h.k.to_numpy()).mean():.4f} of the reads found among his reads", flush=True)
    reads_per_cell = a.groupby("cell").size()
    cnt = m.dropna(subset=["lab"]).groupby(["cell", "lab"]).size().unstack(fill_value=0)
    lab = cnt.idxmax(axis=1)
    frac = cnt.max(axis=1) / cnt.sum(axis=1)
    cells = pd.DataFrame({"cluster": cl, "label": lab.reindex(cl.index).fillna("none"), "frac": frac.reindex(cl.index),
                          "matched_reads": cnt.sum(axis=1).reindex(cl.index).fillna(0).astype(int),
                          "reads": reads_per_cell.reindex(cl.index).fillna(0).astype(int)})
    cells.index.name = "cell"

    # ---- markers: significant r006 markers per cluster, his marker groups per cluster
    sig = pd.read_csv(sample.deg_dir(arm) / "markers_significant.csv", dtype={"cluster": str})
    nsig = sig.groupby("cluster").size()
    x = ad.read_h5ad(sample.afte_h5ad(arm))
    x.obs_names = [strip_sample(n, S) for n in x.obs_names]
    x = x[x.obs_names.isin(cl.index)]
    X = x.layers["totalRNA_log"] if "totalRNA_log" in x.layers else x.X
    mk = pd.read_csv(cfg.marker_table("cluster_" + cfg.atlas["markers_version"]))
    mk = mk[mk.gene.isin(x.var_names)]
    grp = {g: list(v.gene) for g, v in mk.groupby("marker_group")}
    lab_cl = cl.reindex(x.obs_names).to_numpy()
    cl_ids = sorted(cl.unique(), key=lambda c: int(c))
    gm = {}
    for c in cl_ids:
        rows = np.flatnonzero(lab_cl == c)
        sub = X[rows]
        mean = np.asarray(sub.mean(0)).ravel() if sp.issparse(sub) else sub.mean(0)
        gm[c] = {g: float(mean[x.var_names.get_indexer(v)].mean()) for g, v in grp.items()}
    gm = pd.DataFrame(gm).T
    gz = (gm - gm.mean()) / gm.std(ddof=0).replace(0, 1)

    med_all = cells.reads.median()
    rows = []
    for c in cl_ids:
        t = cells[cells.cluster == c]
        lt = t.label[t.label != "none"]
        sh = lt.value_counts(normalize=True)
        top, top_sh = (sh.index[0], float(sh.iloc[0])) if len(sh) else ("none", 0.0)
        second, sec_sh = (sh.index[1], float(sh.iloc[1])) if len(sh) > 1 else ("", 0.0)
        draft = top if top_sh >= 0.5 and top != "unresolved" else "unresolved"
        fam = lt.map(lambda l: FAMILY.get(l, l)).value_counts(normalize=True)   # tumour states split a tumour cluster
        if draft == "unresolved" and len(fam) and fam.iloc[0] >= 0.5 and fam.index[0] in FAMILY_LABEL:
            f0 = fam.index[0]
            draft = FAMILY_LABEL[f0] or lt[lt.map(lambda l: FAMILY.get(l, l)) == f0].value_counts().index[0]
        n_sig = int(nsig.get(c, 0))
        med = float(t.reads.median())
        low = n_sig <= 5 and med < med_all / 2
        if low:
            draft = "unresolved"
        tg = gz.loc[c].idxmax()
        rows.append({"sample_id": S, "cluster": c, "rough_celltype": draft, "top_label": top, "top_share": round(top_sh, 3),
                     "second_label": second, "second_share": round(sec_sh, 3), "n_cells": len(t),
                     "n_labelled_cells": int(len(lt)), "median_reads": med, "n_sig_markers": n_sig, "low_quality": low,
                     "top_marker_group": tg, "top_marker_z": round(float(gz.loc[c, tg]), 2),
                     "marker_agrees": GROUP_LABEL.get(tg, "") == draft,
                     "label_shares": "; ".join(f"{k} {100 * v:.0f}%" for k, v in sh.head(4).items())})
    out = pd.DataFrame(rows)
    cells.to_csv(out_dir / f"{arm}_cells.csv.gz")
    out.to_csv(out_dir / f"{arm}_map.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(out[["cluster", "rough_celltype", "label_shares", "n_cells", "n_sig_markers", "top_marker_group",
                   "marker_agrees"]].to_string(index=False))
    return out
