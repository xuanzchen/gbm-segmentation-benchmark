"""ComSeg (3D RNA point-cloud segmentation anchored on nuclei) on one FOV. Runs in the ComSeg environment (Python 3.8).

ComSeg 1.8.4 as in its minimal example: reads in pixel coordinates (z = 0-based slice) with the voxel size, the 3D
Cellpose nuclei as prior (in_nucleus = label at the read voxel, centroids from the mask), gene co-expression estimated
on this FOV alone, sctransform-normalised community vectors, seed 1. DIAMETER sets the KNN edge cut (diameter / 4) and
the co-expression radius (diameter / 2); MAX_RADIUS caps the graph distance from a nucleus. Writes
``runs/<run>/<pos>/assign.parquet`` (read_id, cell = nucleus label; -1 = unassigned).

Importing this module patches ComSeg (see ``_norm_params``).
"""
import numpy as np
import pandas as pd
from comseg import clustering as cs_clustering
from comseg import dataset as ds
from comseg import dictionary
from comseg.utils.preprocessing import run_sctransform, select_genes_for_sct


def _norm_params(self, debug_path=None, sample_size=10000):
    """ComSeg 1.8.4 InSituClustering.compute_normalization_parameters with one fix: it draws a hard-coded 10000
    communities whenever there are more than sample_size (5000 since the author's "sampling5000" commit), which crashes
    for 5000 < n <= 10000 (45 large FOVs of GBM006 / GBM007). Here the draw is min(n, 10000): the same calls as the
    original for n <= 5000 (no draw) and n > 10000; all communities for 5000 < n <= 10000."""
    bool_index, new_selected_genes = select_genes_for_sct(vec=self.anndata.X, genes=self.selected_genes,
                                                          min_expr=0.01, min_cell=5)
    self.norm_genes = new_selected_genes
    self.norm_bool_index = bool_index
    row_indice = np.nonzero(np.sum(self.anndata.X[:, bool_index], axis=1) > 0)[0]
    row_indice = np.isin(list(range(len(self.anndata))), row_indice)
    count_matrix = self.anndata.X[:, bool_index].toarray()
    count_matrix = count_matrix[row_indice, :]
    if count_matrix.shape[0] > sample_size:
        n = count_matrix.shape[0]
        count_matrix = count_matrix[np.random.choice(n, min(10000, n), replace=False), :]
    count_matrix = pd.DataFrame(count_matrix, columns=[str(e) for e in range(count_matrix.shape[1])])
    norm_expression_vectors, param_sctransform = run_sctransform(count_matrix, debug_path=debug_path)
    self.param_sctransform = param_sctransform
    self.genes_to_take = bool_index
    return norm_expression_vectors, param_sctransform


cs_clustering.InSituClustering.compute_normalization_parameters = _norm_params


def run_comseg(sample, pos, run, diam, radius):
    cfg = sample.cfg
    scale = {"x": cfg.xy_um, "y": cfg.xy_um, "z": cfg.z_um}
    last = cfg.image_px - 1
    o = sample.run(run, pos)
    work = o / "work"
    for d in ("df", "mask"):
        (work / d).mkdir(parents=True, exist_ok=True)
    r = pd.read_parquet(sample.data(pos) / "reads.parquet", columns=["read_id", "x", "y", "z", "gene"])
    # off-tissue FOV: no nucleus to anchor, or too few reads for ComSeg's 40-neighbour graph (GBM003 Position137 / 146
    # have 22 / 6 reads but a few Cellpose objects and crash there)
    if pd.read_parquet(sample.data(pos) / "nuclei.parquet").empty or len(r) < 100:
        pd.DataFrame({"read_id": r.read_id, "cell": -1}).to_parquet(o / "assign.parquet", index=False)
        print(pos, len(r), "reads, no nuclei or < 100 reads: all unassigned")
        return
    # x / y clipped to the image (GBM009 has reads at 2048, one past the edge)
    pd.DataFrame({"x": r.x.clip(upper=last), "y": r.y.clip(upper=last), "z": r.z - 1, "gene": r.gene,
                  "read_id": r.read_id}).to_csv(work / "df" / f"{pos}.csv", index=False)
    m = work / "mask" / f"{pos}.tiff"
    if not m.exists():
        m.symlink_to(sample.nuclei_labels(pos))
    config = {"dict_scale": scale, "mean_cell_diameter": diam, "gene_column": "gene", "prior_name": "in_nucleus",
              "overwrite": True, "compute_centroid": True, "max_cell_radius": radius, "alpha": 0.5,
              "min_rna_per_cell": 5, "allow_disconnected_polygon": True, "disable_tqdm": True, "norm_vector": True}
    dataset = ds.ComSegDataset(path_dataset_folder=work / "df", dict_scale=scale, mean_cell_diameter=diam,
                               gene_column="gene", path_to_mask_prior=work / "mask", prior_name="in_nucleus",
                               disable_tqdm=True)
    dataset.add_prior_from_mask(config=config)
    dataset.compute_edge_weight(config=config)
    cd = dictionary.ComSegDict(dataset=dataset, mean_cell_diameter=diam, seed=1, disable_tqdm=True)
    try:
        cd.run_all(config=config)
    except Exception as e:
        # sparse off-tissue FOVs (GBM007 Position012 / 021 / 022, 265-683 reads) have no gene in >= 5 read communities,
        # so ComSeg's sctransform step gets an empty matrix and fails. Below 5000 reads: all unassigned, noted in
        # fallback.txt; larger FOVs still fail.
        if len(r) >= 5000:
            raise
        pd.DataFrame({"read_id": r.read_id, "cell": -1}).to_parquet(o / "assign.parquet", index=False)
        (o / "fallback.txt").write_text(f"{pos}: {len(r)} reads, ComSeg failed ({type(e).__name__}: {e}); all unassigned\n")
        print(pos, len(r), "reads, ComSeg failed on this sparse FOV: all unassigned", repr(e))
        return
    nodes = [(d["read_id"], d.get("cell_index_pred", 0)) for _, d in cd[pos].G.nodes(data=True) if "read_id" in d]
    a = pd.DataFrame(nodes, columns=["read_id", "cell"]).astype(np.int64).sort_values("read_id")
    assert a.read_id.is_unique and len(a) == len(r), (len(a), len(r))
    a["cell"] = np.where(a.cell > 0, a.cell, -1)
    a.to_parquet(o / "assign.parquet", index=False)
    print(pos, len(a), "reads", round((a.cell >= 0).mean(), 3), "assigned", a.cell[a.cell >= 0].nunique(), "cells")
