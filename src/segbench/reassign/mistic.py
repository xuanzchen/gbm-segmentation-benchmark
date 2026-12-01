"""MisTIC (2D transcript misassignment correction) on one block of FOVs of a sample and base. Runs in the mistic
environment (txMisTIC, Python 3.10).

Inputs as the tutorial (README of yunguan-wang/MisTIC-Wanglab, defaults otherwise): transcripts = the reads of the
typed cells of the units, x / y in microns (z dropped: MisTIC is 2D), FOV i of the block shifted by i * 1000 um in
x; cell metadata = centroid of the cell's reads, cell_type = our label; cell boundary = convex hull of the cell's
reads in xy (cells with < 3 distinct points or a flat hull: a 1 um buffer around them). Training: patchfy_data,
initialize_parameters, training_loop(n_epochs=20); compute_reassign_probs; correct_tx with the tutorial grids
(reassign 0.1-0.5, remove 0-0.3) and choice_type "best".

Writes ``reassign/runs/<base>/mistic/chunk<block>/``: result.parquet (read_key, cell_new: the new cell key for
reassigned reads, "" for removed reads; reads not listed keep their cell), criteria.csv, fovs.txt, and MisTIC's raw
tables (tx_to_reassign.pkl, tx_to_remove.pkl, molecule_keys.pkl).

About 1 block in 15 hangs at random at 0% CPU (mid-training, at "Generate Features", or right after the last epoch)
and never finishes; MisTIC is seeded, so a rerun of the block gives the same result. See docs/reassignment.md.
"""
import time

import numpy as np
import pandas as pd

from .units import read_fovs, typed_cells

GAP_UM = 1000.0


def run_mistic(sample, base, block, block_fovs=20):
    import geopandas as gpd
    from shapely.geometry import MultiPoint

    S = sample.name
    U = sample.units(base)
    O = sample.reassign_run(base, "mistic") / f"chunk{block}"
    O.mkdir(parents=True, exist_ok=True)
    fovs_all = read_fovs(U)
    fv = fovs_all[block * block_fovs:(block + 1) * block_fovs]
    cells = pd.read_parquet(U / "cells.parquet")
    typed = typed_cells(cells)
    t0 = time.time()
    parts = []
    for i, p in enumerate(fv):
        r = pd.read_parquet(U / "reads" / f"{p}.parquet", columns=["read_id", "x_um", "y_um", "gene", "cell"])
        tp = typed[typed.position == p][["cell", "label"]]
        r = r.merge(tp, on="cell", how="inner")
        r["read_key"] = p + ":" + r.read_id.astype(str)
        r["cell_id"] = p + ":" + r.cell.astype(str)
        r["global_x"] = r.x_um + i * GAP_UM
        r["global_y"] = r.y_um
        parts.append(r)
    tx = pd.concat(parts, ignore_index=True)
    meta = tx.groupby("cell_id").agg(center_x=("global_x", "mean"), center_y=("global_y", "mean"),
                                     cell_type=("label", "first"))
    geoms = {}
    for cid, g in tx.groupby("cell_id")[["global_x", "global_y"]]:
        pts = np.unique(g.to_numpy(), axis=0)
        mp = MultiPoint([tuple(p) for p in pts])
        geoms[cid] = mp.convex_hull if len(pts) >= 3 and mp.convex_hull.area > 0 else mp.buffer(1.0)
    poly = gpd.GeoDataFrame(index=pd.Index(list(geoms), name="cell_id"), geometry=list(geoms.values()))
    poly = poly.loc[meta.index]
    txi = tx[["global_x", "global_y", "gene", "cell_id"]].reset_index(drop=True)
    print(S, base, "block", block, len(fv), "FOVs,", len(txi), "transcripts,", len(meta), "cells",
          round(time.time() - t0), "s", flush=True)
    from MisTIC.mistic_class import mistic

    m = mistic(cell_centroid_x_col="center_x", cell_centroid_y_col="center_y", celltype_col="cell_type",
               tx_x_col="global_x", tx_y_col="global_y", gene_col="gene", cell_col="cell_id")
    m.import_data(cell_metadata=meta, cell_boundary_polygons=poly, detected_transcripts=txi)
    m.patchfy_data()
    m.initialize_parameters()
    m.training_loop(n_epochs=20)
    m.compute_reassign_probs()
    m.correct_tx(reassign_threshold_grid=np.arange(start=0.1, stop=0.6, step=0.1),
                 remove_threshold_grid=np.arange(start=0, stop=0.4, step=0.1), choice_type="best")
    getattr(m, "criterion_df", pd.DataFrame()).to_csv(O / "criteria.csv")
    mol = pd.Series(tx.read_key.to_numpy(), index=[f"tx_{i}" for i in range(len(tx))])   # MisTIC numbers tx_0, tx_1, ...
    ra, rm = m.tx_to_reassign.copy(), m.tx_to_remove.copy()
    ra.to_pickle(O / "tx_to_reassign.pkl")
    rm.to_pickle(O / "tx_to_remove.pkl")
    mol.to_pickle(O / "molecule_keys.pkl")
    print("reassign columns", list(ra.columns), "| remove columns", list(rm.columns), flush=True)
    res = collect(ra, rm, mol)
    res.to_parquet(O / "result.parquet", index=False)
    (O / "fovs.txt").write_text("\n".join(fv) + "\n")
    print("reassigned", len(ra), "removed", len(rm), "of", len(tx), "| time", round(time.time() - t0), "s", flush=True)


def collect(ra, rm, mol):
    """MisTIC's tx_to_reassign / tx_to_remove tables -> result rows (read_key, cell_new; "" = removed)."""
    mid_a = ra["molecule_id"] if "molecule_id" in ra.columns else ra.index.to_series()
    mid_r = rm["molecule_id"] if "molecule_id" in rm.columns else rm.index.to_series()
    to_col = [c for c in ra.columns if c not in ("molecule_id", "from_cell_id") and "cell" in c][0]
    return pd.concat([pd.DataFrame({"read_key": mol.reindex(mid_a.astype(str)).to_numpy(),
                                    "cell_new": ra[to_col].astype(str).to_numpy()}),
                      pd.DataFrame({"read_key": mol.reindex(mid_r.astype(str)).to_numpy(), "cell_new": ""})],
                     ignore_index=True)


def collect_block(block_dir):
    """Rebuild result.parquet of a block from MisTIC's raw tables (e.g. to check the parsing without retraining)."""
    ra = pd.read_pickle(block_dir / "tx_to_reassign.pkl")
    rm = pd.read_pickle(block_dir / "tx_to_remove.pkl")
    mol = pd.read_pickle(block_dir / "molecule_keys.pkl")
    return collect(ra, rm, mol)
