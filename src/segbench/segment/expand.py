"""Reads outside every Cellpose mask go to the nearest mask within D um (3D distance, z in um).

Not part of the labmate's recipe: an add-on, because Cellpose masks on the merge leave many reads outside. Reads
``runs/<run>/<pos>/masks.tif`` (the 2x-binned grid of ``segbench cellpose``) and ``data/<pos>/reads.parquet``; writes
``runs/<run>_e<D>/<pos>/assign.parquet`` (cell -1 = unassigned). Reads at x or y = 2048 are looked up at 2047.
"""
import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

from .cellpose import F


def expanded_run(run, distance_um):
    return f"{run}_e{distance_um:g}"


def expand_masks(sample, run, distance_um, positions):
    cfg = sample.cfg
    last = cfg.image_px - 1
    out_run = expanded_run(run, distance_um)
    sampling = (cfg.z_um, cfg.xy_um * F, cfg.xy_um * F)
    for pos in positions:
        mk = tifffile.imread(sample.run(run, pos) / "masks.tif")
        r = pd.read_parquet(sample.data(pos) / "reads.parquet", columns=["read_id", "x", "y", "z"])
        zi, yi, xi = r.z.to_numpy() - 1, np.minimum(r.y.to_numpy(), last) // F, np.minimum(r.x.to_numpy(), last) // F
        dist, (iz, iy, ix) = ndi.distance_transform_edt(mk == 0, sampling=sampling, return_indices=True)
        near = mk[iz[zi, yi, xi], iy[zi, yi, xi], ix[zi, yi, xi]].astype(np.int64)
        cell = np.where(dist[zi, yi, xi] <= distance_um, near, 0)
        o = sample.run(out_run, pos)
        o.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"read_id": r.read_id.to_numpy(), "cell": np.where(cell > 0, cell, -1)}).to_parquet(
            o / "assign.parquet", index=False)
        inside = mk[zi, yi, xi] > 0
        print(f"{out_run} {pos}: inside masks {inside.mean():.3f}, after expansion {(cell > 0).mean():.3f}", flush=True)
