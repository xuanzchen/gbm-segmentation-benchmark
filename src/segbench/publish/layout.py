"""Per-FOV read assignments in the layout of the lab's ClusterMap output, so the lab's stitcher reads them as they are.

``lab_layout(sample, run, label, stage, centres)`` writes, for every Position of the sample,
``<stage>/PositionNNN/seg/clustermap_<label>/``:

- ``remain_reads_assigned.csv``: the columns of the lab's ClusterMap output (gene_name with the ntRNA/rbRNA suffix,
  spot_location_1/2/3 = x column, y row, 1-based z, gene, is_noise, clustermap), one row per read of the spot table in
  its order. clustermap = the arm's cell, -1 unassigned; is_noise = 0 for every read (no noise filter).
- ``cell_center.csv``: one row per cell, rounded. ``centres`` = "nucleus": the nucleus centroid (cell ids are nucleus
  labels, ComSeg); "reads": the mean x, y, z of the cell's reads (Cellpose arms). The stitcher keeps a cell where its
  centre lies in the tile's own (non-overlap) region.
- ``<spot table>_clean_genes.csv``: the stitcher only checks that it exists; a link to the spot table.

FOVs without reads or nuclei get empty / all-unassigned files.
"""
import numpy as np
import pandas as pd

COLS = ["gene_name", "spot_location_1", "spot_location_2", "spot_location_3", "gene", "is_noise", "clustermap"]


def lab_layout(sample, run, label, stage, centres="nucleus"):
    assert centres in ("nucleus", "reads"), centres
    n_cells = n_reads = n_in = 0
    for pdir in sorted(sample.root.glob("Position[0-9][0-9][0-9]")):
        pos = pdir.name
        out = stage / pos / "seg" / f"clustermap_{label}"
        out.mkdir(parents=True, exist_ok=True)
        link = out / f"{sample.match}_clean_genes.csv"
        if not link.is_symlink():
            link.symlink_to(pdir / f"{sample.match}.csv")
        rp = sample.data(pos) / "reads.parquet"
        cc = pd.DataFrame(columns=["cell_barcode", "x", "y", "z"])
        if rp.exists():
            r = pd.read_parquet(rp, columns=["gene_raw", "x", "y", "z", "gene"])
            ap = sample.run(run, pos) / "assign.parquet"
            if ap.exists():
                a = pd.read_parquet(ap)
            else:
                # FOVs with < 100 reads are not run (ComSeg writes them unassigned), nor are the Cellpose arms' FOVs
                # without nuclei: all unassigned here
                nucp = sample.data(pos) / "nuclei.parquet"
                assert len(r) < 100 or not nucp.exists() or len(pd.read_parquet(nucp)) == 0, \
                    f"{pos}: no assignment but has nuclei"
                a = pd.DataFrame({"read_id": np.arange(len(r)), "cell": -1})
            assert len(a) == len(r) and (a.read_id.to_numpy() == np.arange(len(r))).all(), pos
            reads = pd.DataFrame({"gene_name": r.gene_raw, "spot_location_1": r.x, "spot_location_2": r.y,
                                  "spot_location_3": r.z, "gene": r.gene, "is_noise": 0, "clustermap": a.cell.to_numpy()})
            cells = np.unique(reads.clustermap[reads.clustermap >= 0])
            if centres == "reads" and len(cells):
                g = reads[reads.clustermap >= 0].groupby("clustermap")[
                    ["spot_location_1", "spot_location_2", "spot_location_3"]].mean().round().astype(int)
                cc = pd.DataFrame({"cell_barcode": g.index.to_numpy(), "x": g.spot_location_1.to_numpy(),
                                   "y": g.spot_location_2.to_numpy(), "z": g.spot_location_3.to_numpy()})
            elif len(cells):
                nuc = pd.read_parquet(sample.data(pos) / "nuclei.parquet").set_index("label")
                assert np.isin(cells, nuc.index).all(), pos
                c = nuc.loc[cells]
                cc = pd.DataFrame({"cell_barcode": cells, "x": c.cx.round().astype(int).to_numpy(),
                                   "y": c.cy.round().astype(int).to_numpy(), "z": c.cz.round().astype(int).to_numpy()})
        else:
            reads = pd.DataFrame(columns=COLS)
        reads.to_csv(out / "remain_reads_assigned.csv", index=False)
        cc.to_csv(out / "cell_center.csv")
        n_cells += len(cc)
        n_reads += len(reads)
        n_in += int((reads.clustermap >= 0).sum()) if len(reads) else 0
    print(f"{run} -> {stage}: {n_cells} cells, {n_reads} reads, {n_in / max(n_reads, 1):.3f} in cells (before stitching)")
