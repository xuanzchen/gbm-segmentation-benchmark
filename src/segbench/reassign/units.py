"""Per-FOV inputs of the read reassignment methods for one sample and one base segmentation.

Bases: ``comseg`` (our ComSeg arm, labelled by hand) and ``r40`` (the labmate's original ClusterMap R40 result with his
labels). Per FOV the reads of ``data/<pos>/reads.parquet`` (read_id, x, y px, z slice, x_um, y_um, z_um, gene; the
spot table's rows in order) with the base's cell of each read (local id, -1 unassigned):

- comseg: ``runs/<comseg run>/<pos>/assign.parquet``;
- r40: his per-FOV ClusterMap run ``seg/clustermap_<run>/remain_reads_raw.csv`` in the lab tree (cell = column
  clustermap, is_noise -1 -> unassigned), row order checked against reads.parquet. ``<run>`` = the folder whose cells
  all sit at one constant offset from his stitched cells of that tile (his integration used one run per FOV).

Cells: local id -> stitched cell_barcode via the stitched cell table (tile = 3rd field of gridc_gridr_tilenum,
raw_cell_barcode = local id; cells the stitcher dropped in tile overlaps get -1), then the label of the stitched cell
(comseg: our hand label of its cluster; r40: his label). Writes ``reassign/units/<base>/``: reads/<pos>.parquet
(read_id, x, y, z, x_um, y_um, z_um, gene, cell), cells.parquet (position, cell, cell_global, n_reads, label,
family), fovs.txt, summary.json.
"""
import json

import numpy as np
import pandas as pd

from ..config import strip_sample
from ..families import FAMILY_OF
from ..evaluate.arms import his_labels, manual_labels

BASES = ("comseg", "r40")
COMSEG_ARM = "comseg"


def stitched_table(sample, base):
    f = sample.arm_centres(COMSEG_ARM) if base == "comseg" else sample.atlas_raw()[2]
    t = pd.read_csv(f, usecols=["cell_barcode", "column", "row", "raw_cell_barcode", "gridc_gridr_tilenum"])
    t["tile"] = t.gridc_gridr_tilenum.astype(str).str.split(",").str[2].astype(int)
    return t


def base_labels(sample, base):
    S = sample.name
    if base == "comseg":
        cl = pd.read_csv(sample.clusters_csv(COMSEG_ARM), dtype={"cellbarcode": str, "cluster": str}).set_index(
            "cellbarcode").cluster
        man = manual_labels(sample)
        lab = cl.map(man[man.arm == COMSEG_ARM].set_index("cluster").label)
    else:
        lab = his_labels(sample)
    lab.index = [strip_sample(n, S) for n in lab.index]
    return lab.fillna("unresolved")


def his_run(sample, pos, st):
    """the labmate's per-FOV ClusterMap run whose cells match his stitched cells of this tile by one constant offset"""
    tile = int(pos.replace("Position", ""))
    mine = st[st.tile == tile]
    best, score = None, -1
    cand = [d for d in sorted((sample.lab_root / pos / "seg").glob("clustermap_*"))
            if d.name not in ("clustermap_r32", "clustermap_linsize") and (d / "cell_center.csv").exists()]
    same = [d for d in cand if (d / f"{sample.match}_clean_genes.csv").exists()]   # runs on our spot table first
    for d in (same or cand):
        cc = pd.read_csv(d / "cell_center.csv")
        if "cell_barcode" not in cc.columns:   # empty or old-format run
            continue
        cc = cc.set_index("cell_barcode")
        m = mine[mine.raw_cell_barcode.isin(cc.index)]
        if not len(mine):
            return d, 1.0
        if not len(m):
            continue
        off = (m.column.to_numpy() - cc.loc[m.raw_cell_barcode, "x"].to_numpy(),
               m.row.to_numpy() - cc.loc[m.raw_cell_barcode, "y"].to_numpy())
        k = pd.Series(list(zip(*off))).value_counts()
        s_ = k.iloc[0] / len(mine)
        if s_ > score:
            best, score = d, s_
    return best, score


def build_units(sample, base):
    assert base in BASES, base
    S = sample.name
    out = sample.units(base)
    (out / "reads").mkdir(parents=True, exist_ok=True)
    comseg_run = sample.cfg.arm(COMSEG_ARM)["run"]
    st = stitched_table(sample, base)
    lab = base_labels(sample, base)
    glob_of = {(int(t), int(r)): int(c) for t, r, c in zip(st.tile, st.raw_cell_barcode, st.cell_barcode)}
    fovs = sorted(p.name for p in sample.data().glob("Position*") if (p / "reads.parquet").exists())
    cells, runs, bad = [], {}, []
    for pos in fovs:
        r = pd.read_parquet(sample.data(pos) / "reads.parquet",
                            columns=["read_id", "x", "y", "z", "x_um", "y_um", "z_um", "gene"])
        if base == "comseg":
            af = sample.run(comseg_run, pos) / "assign.parquet"
            if not af.exists():   # ComSeg skipped (almost) empty FOVs: no cells there
                r["cell"] = -1
                r.to_parquet(out / "reads" / f"{pos}.parquet", index=False)
                continue
            a = pd.read_parquet(af)
            assert (a.read_id.to_numpy() == r.read_id.to_numpy()).all(), pos
            cell = a.cell.to_numpy(np.int64)
        else:
            d, sc = his_run(sample, pos, st)
            if d is None:
                bad.append(pos)
                continue
            runs[pos] = [d.name, round(float(sc), 3)]
            if not (d / "remain_reads_raw.csv").exists() and len(r) < 100:   # (almost) empty FOV at the edge
                r["cell"] = -1
                r.to_parquet(out / "reads" / f"{pos}.parquet", index=False)
                continue
            cm = pd.read_csv(d / "remain_reads_raw.csv", usecols=["gene_name", "spot_location_1", "spot_location_2",
                                                                 "spot_location_3", "is_noise", "clustermap"])
            ok = (len(cm) == len(r) and (cm.spot_location_1.to_numpy() == r.x.to_numpy()).all()
                  and (cm.spot_location_2.to_numpy() == r.y.to_numpy()).all()
                  and (cm.spot_location_3.to_numpy() == r.z.to_numpy()).all())
            if not ok:
                bad.append(pos)
                continue
            cell = cm.clustermap.to_numpy(np.int64)
            cell[cm.is_noise.to_numpy() == -1] = -1
        r["cell"] = cell
        r.to_parquet(out / "reads" / f"{pos}.parquet", index=False)
        tile = int(pos.replace("Position", ""))
        ids, n = np.unique(cell[cell >= 0], return_counts=True)
        g = np.array([glob_of.get((tile, int(i)), -1) for i in ids], dtype=np.int64)
        cells.append(pd.DataFrame({"position": pos, "cell": ids, "cell_global": g, "n_reads": n}))
    c = pd.concat(cells, ignore_index=True)
    c["label"] = c.cell_global.astype(str).map(lab).where(c.cell_global >= 0)
    c["family"] = c.label.map(FAMILY_OF)
    c.to_parquet(out / "cells.parquet", index=False)
    (out / "fovs.txt").write_text("\n".join(p for p in fovs if p not in bad) + "\n")
    summ = {"sample": S, "base": base, "fovs": len(fovs) - len(bad), "fovs_failed": bad, "cells": int(len(c)),
            "cells_stitched": int((c.cell_global >= 0).sum()), "cells_labelled": int(c.label.notna().sum()),
            "labels": c.label.value_counts().to_dict(), "his_runs": runs}
    (out / "summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k != "his_runs"}), flush=True)
    if runs:
        print("his run match (lowest 5):", sorted(runs.items(), key=lambda kv: kv[1][1])[:5], flush=True)


def read_fovs(units_dir):
    return [l.strip() for l in (units_dir / "fovs.txt").read_text().splitlines() if l.strip()]


def typed_cells(cells):
    """Cells whose label is one cell type (labelled, family outside the low-quality and mixed families)."""
    from ..families import UNTYPED
    return cells[cells.label.notna() & ~cells.family.isin(UNTYPED)]
