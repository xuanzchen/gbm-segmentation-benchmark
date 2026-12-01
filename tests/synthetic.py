"""Small synthetic inputs in the lab's layout, and a site config pointing at them."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

from segbench.config import DEFAULT_STUDY, Config

GENES = ["PTPRZ1", "GFAP", "C1QC", "CD68", "VWF", "PLP1", "SNAP25", "ACTB"]


def make_site(tmp):
    tmp = Path(tmp)
    paths = {k: str(tmp / k) for k in ("work_dir", "raw_root", "downstream_root", "mirror_root", "auto_starfinder",
                                        "downstream_pkg", "split_reference")}
    paths["gbmap_core"] = str(tmp / "gbmap.h5ad")
    markers = tmp / "markers.csv"
    pd.DataFrame({"marker_group": ["Astrocyte", "Astrocyte", "TAM", "TAM", "Vascular", "OLG"],
                  "gene": ["GFAP", "PTPRZ1", "C1QC", "CD68", "VWF", "PLP1"]}).to_csv(markers, index=False)
    site = {"paths": paths, "marker_tables": {"cluster_v01": str(markers), "cluster_v02": str(markers),
                                              "annotation": str(markers)},
            "envs": {"scanpy": "python"}, "slurm": {"log_dir": str(tmp / "logs")}}
    f = tmp / "site.json"
    f.write_text(json.dumps(site))
    return Config.load(DEFAULT_STUDY, f)


def make_fov(sample, pos, shape=(4, 32, 32), seed=0):
    """A spot table and 3D nuclei labels (two cubes) for one FOV of a non-mirror sample; returns (reads, labels)."""
    rng = np.random.default_rng(seed)
    d, h, w = shape
    lab = np.zeros(shape, np.uint16)
    lab[1:3, 4:10, 4:10] = 1
    lab[1:3, 20:28, 18:26] = 2
    n = 200
    x, y, z = rng.integers(0, w, n), rng.integers(0, h, n), rng.integers(1, d + 1, n)
    genes = rng.choice(GENES, n)
    spots = pd.DataFrame({"x": x, "y": y, "z": z, "Gene": [g + "_" + rng.choice(["ntRNA", "rbRNA"]) for g in genes],
                          "intensity": rng.random(n), "channel": rng.integers(0, 3, n)})
    p = sample.root / pos
    (p / "seg" / "dapi_cellpose").mkdir(parents=True, exist_ok=True)
    spots.to_csv(sample.spot_table(pos), index=False)
    import tifffile
    tifffile.imwrite(sample.nuclei_labels(pos), lab, photometric="minisblack")
    return spots, lab


def make_units(sample, base, n_fov=2, seed=0):
    """Units of a base: per FOV reads assigned to 3 cells (+ unassigned reads); labelled, stitched cells."""
    rng = np.random.default_rng(seed)
    U = sample.units(base)
    (U / "reads").mkdir(parents=True, exist_ok=True)
    fovs, cells = [], []
    labels = ["AC_like", "TAM", "Vascular"]
    g = 0
    for i in range(n_fov):
        pos = f"Position{i + 1:03d}"
        fovs.append(pos)
        n = 120
        cell = np.repeat([0, 1, 2, -1], n // 4)
        gene = np.where(cell == 0, rng.choice(["PTPRZ1", "GFAP", "C1QC"], n),
                        np.where(cell == 1, rng.choice(["C1QC", "CD68", "GFAP"], n), rng.choice(["VWF", "PLP1"], n)))
        r = pd.DataFrame({"read_id": np.arange(n), "x": rng.integers(0, 100, n), "y": rng.integers(0, 100, n),
                          "z": rng.integers(1, 5, n)})
        r["x_um"], r["y_um"], r["z_um"] = r.x * 0.142, r.y * 0.142, (r.z - 1) * 0.339
        r["gene"], r["cell"] = gene, cell
        r.to_parquet(U / "reads" / f"{pos}.parquet", index=False)
        for c, lab in enumerate(labels):
            cells.append({"position": pos, "cell": c, "cell_global": g, "n_reads": int((cell == c).sum()), "label": lab})
            g += 1
    c = pd.DataFrame(cells)
    c["cell"] = c.cell.astype(np.int64)
    c["cell_global"] = c.cell_global.astype(np.int64)
    c["n_reads"] = c.n_reads.astype(np.int64)
    from segbench.families import FAMILY_OF
    c["family"] = c.label.map(FAMILY_OF)
    c.to_parquet(U / "cells.parquet", index=False)
    (U / "fovs.txt").write_text("\n".join(fovs) + "\n")
    return c
