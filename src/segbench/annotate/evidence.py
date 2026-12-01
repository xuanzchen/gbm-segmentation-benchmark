"""Per-cluster evidence sheet for labelling the clusters of an arm by hand.

One block per cluster (his clusters and his r006 markers for "orig", ours for the other arms; his k / resolution of
the sample): size, median reads / genes per cell, the top 15 r006 markers (log2FC, % in cluster / % elsewhere), and
his v02 marker groups (mean log CP10k, % of cells with a read of the group, z over the arm's clusters; the 6 highest
z). ``borrowed`` adds the label shares borrowed from his result by shared reads (``segbench draft-labels``). His labels
are not printed for orig, so the sheet can be used for a blind test. Writes ``annot_atlas/evidence/<arm>.txt``.

The hand labels made from these sheets are ``labels/manual_v02/<S>.csv`` (arm, cluster, label, reason).
"""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from ..config import strip_sample


def evidence_sheet(sample, arm, borrowed=False):
    cfg = sample.cfg
    S, RES, K = sample.name, sample.atlas_res, sample.atlas_k
    out_dir = sample.work / "annot_atlas" / "evidence"
    out_dir.mkdir(parents=True, exist_ok=True)
    mk = pd.read_csv(cfg.marker_table("cluster_v02"))
    cl = pd.read_csv(sample.clusters_csv(arm), dtype={"cellbarcode": str, "cluster": str}).set_index("cellbarcode").cluster
    deg = pd.read_csv(sample.deg_dir(arm) / "markers_TOP60.csv", dtype={"cluster": str})
    a = ad.read_h5ad(sample.afte_h5ad(arm))
    a.obs_names = [strip_sample(n, S) for n in a.obs_names]
    a = a[a.obs_names.isin(cl.index)]
    raw = sp.csr_matrix(a.layers["totalRNA_raw"]).astype(np.float32)
    reads = np.asarray(raw.sum(1)).ravel()
    genes_n = np.asarray((raw > 0).sum(1)).ravel()
    X = raw.multiply(1e4 / np.maximum(reads, 1)[:, None]).tocsr()
    X.data = np.log1p(X.data)
    c = cl.reindex(a.obs_names).to_numpy()
    groups = {g: [x for x in v.gene if x in a.var_names] for g, v in mk.groupby("marker_group")}
    groups = {g: v for g, v in groups.items() if v}
    ids = sorted(set(c), key=lambda x: int(x))
    mean_g, det_g = {}, {}
    for k in ids:
        r = np.flatnonzero(c == k)
        mean = np.asarray(X[r].mean(0)).ravel()
        mean_g[k] = {g: float(mean[a.var_names.get_indexer(v)].mean()) for g, v in groups.items()}
        det_g[k] = {g: float((X[r][:, a.var_names.get_indexer(v)].sum(1) > 0).mean()) for g, v in groups.items()}
    mean_g, det_g = pd.DataFrame(mean_g).T, pd.DataFrame(det_g).T
    z = (mean_g - mean_g.mean()) / mean_g.std(ddof=0).replace(0, 1)
    bor = None
    if borrowed:
        bor = pd.read_csv(sample.draft_dir / f"{arm}_map.csv", dtype={"cluster": str}).set_index("cluster")
    lines = [f"# {S} {arm}: {len(c):,} cells, {len(ids)} clusters (k {K}, resolution {RES}); sample median "
             f"{np.median(reads):.0f} reads, {np.median(genes_n):.0f} genes per cell",
             "# DEG = gene log2FC (% of the cluster's cells with a read / % of the other cells); groups = mean | % cells | z"]
    for k in ids:
        r = c == k
        d = deg[deg.cluster == k].sort_values("rank").head(15)
        dl = ", ".join(f"{g} {lf:.1f} ({100 * p1:.0f}/{100 * p2:.0f})" for g, lf, p1, p2 in
                       zip(d.gene, d.log2fc, d["pct.1"], d["pct.2"]))
        zz = z.loc[k].sort_values(ascending=False).head(6)
        gl = "; ".join(f"{g} {mean_g.loc[k, g]:.2f}|{100 * det_g.loc[k, g]:.0f}%|{zz[g]:.1f}" for g in zz.index)
        lines.append(f"\nc{k} | {r.sum():,} cells ({100 * r.mean():.1f}%) | median {np.median(reads[r]):.0f} reads, "
                     f"{np.median(genes_n[r]):.0f} genes")
        lines.append(f"  DEG: {dl}")
        lines.append(f"  groups: {gl}")
        if bor is not None and k in bor.index:
            lines.append(f"  borrowed from his labels: {bor.loc[k, 'label_shares']} (draft: {bor.loc[k, 'rough_celltype']})")
    f = out_dir / f"{arm}.txt"
    f.write_text("\n".join(lines) + "\n")
    print("wrote", f, flush=True)
    return f
