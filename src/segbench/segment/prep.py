"""Per-FOV inputs shared by every arm: the reads with their nucleus, and the nucleus table.

``prep_fov(sample, pos)`` writes ``data/<pos>/reads.parquet`` (one row per read of the spot table, ``read_id`` = row
number), ``data/<pos>/nuclei.parquet`` (one row per 3D Cellpose nucleus) and, for samples with IF channels,
``data/<pos>/if_hist.npz`` (256-bin histograms).

Reads: x = column, y = row, z = 1-based slice. The nearest nucleus and its distance come from a 3D distance transform
with z scaled by the z step / xy pixel ratio, so distances are in xy pixels. Reads at x or y = 2048 (one past the image
edge; GBM009 has ~60 per FOV) are looked up at 2047; the stored x / y stay as in the spot table.

IF (where configured): CD31, CD144, CA9 at the read voxel and as a 3x5x5 mean around it. The registered IF channels
hold only 0/1, so the raw copies (raw-647-CD31 etc.) are moved onto the reads with the shift of
``if_registration_shifts.csv``: aligned[z, y, x] = raw[z - dz, y - dy, x - dx], zero outside. Per nucleus: the protein
mean inside the nucleus and in the SHELL-px ring around it (voxels whose nearest nucleus it is).
"""
import time

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

IF_DIR = "IFraw_uint8"
SHELL = 8


def shift(img, dz, dy, dx):
    """out[z, y, x] = img[z - dz, y - dy, x - dx], 0 where that falls outside."""
    out = np.zeros_like(img)
    src = [slice(max(0, -s), n - max(0, s)) for s, n in zip((dz, dy, dx), img.shape)]
    dst = [slice(max(0, s), n - max(0, -s)) for s, n in zip((dz, dy, dx), img.shape)]
    out[tuple(dst)] = img[tuple(src)]
    return out


def prep_fov(sample, pos):
    cfg = sample.cfg
    xy_um, z_um = cfg.xy_um, cfg.z_um
    anis = z_um / xy_um
    channels = sample.if_channels
    root = sample.root
    t0 = time.time()
    out = sample.data(pos)
    out.mkdir(parents=True, exist_ok=True)
    r = pd.read_csv(sample.spot_table(pos))
    if r.empty:
        print(pos, "no reads, skipped", flush=True)
        return
    split = r.Gene.str.rsplit("_", n=1, expand=True)
    assert split[1].isin(["ntRNA", "rbRNA"]).all(), pos
    x, y, z = r.x.to_numpy(int), r.y.to_numpy(int), r.z.to_numpy(int) - 1
    lab = tifffile.imread(sample.nuclei_labels(pos))
    d, h, w = lab.shape
    assert ((x >= 0) & (x <= w) & (y >= 0) & (y <= h) & (z >= 0) & (z < d)).all(), pos
    n_edge = int(((x == w) | (y == h)).sum())
    if n_edge:
        print(pos, n_edge, "reads at x or y =", w, "-> looked up at", w - 1, flush=True)
    x_img, y_img = np.minimum(x, w - 1), np.minimum(y, h - 1)
    reads = pd.DataFrame({"read_id": np.arange(len(r)), "x": x, "y": y, "z": z + 1,
                          "x_um": x * xy_um, "y_um": y * xy_um, "z_um": z * z_um,
                          "gene_raw": r.Gene, "gene": split[0], "assay": split[1],
                          "intensity": r.intensity, "channel": r.channel,
                          "nucleus": lab[z, y_img, x_img].astype(np.int32)})
    nlab = int(lab.max())
    if nlab:
        dist, idx = ndi.distance_transform_edt(lab == 0, sampling=(anis, 1, 1), return_indices=True)
        near = lab[idx[0], idx[1], idx[2]]
        del idx
        reads["nn_label"] = near[z, y_img, x_img].astype(np.int32)
        reads["nn_dist"] = dist[z, y_img, x_img].astype(np.float32)
        shell = (dist > 0) & (dist <= SHELL)
    else:
        near = None
        reads["nn_label"] = 0
        reads["nn_dist"] = np.inf
    nuc = pd.DataFrame({"label": np.arange(1, nlab + 1)})
    nuc["voxels"] = np.bincount(lab.ravel(), minlength=nlab + 1)[1:]
    if nlab:
        com = np.array(ndi.center_of_mass(np.ones_like(lab, dtype=np.uint8), lab, nuc.label))
        nuc["cz"], nuc["cy"], nuc["cx"] = com[:, 0] + 1, com[:, 1], com[:, 2]
        nuc["shell_voxels"] = np.bincount(near[shell], minlength=nlab + 1)[1:]
    hists = {}
    if channels:
        s = pd.read_csv(root / IF_DIR / "if_registration_shifts.csv").set_index("position").loc[pos]
        dz, dy, dx = int(s.shift_z), int(s.applied_shift_y), int(s.applied_shift_x)
    for k, ch in channels.items():
        img = shift(tifffile.imread(root / IF_DIR / ch / f"{pos}.tif"), dz, dy, dx)
        assert img.shape == lab.shape, (pos, ch, img.shape)
        hists[k] = np.bincount(img.ravel(), minlength=256)
        reads[k] = img[z, y_img, x_img]
        reads[k + "_s"] = ndi.uniform_filter(img.astype(np.float32), size=(3, 5, 5))[z, y_img, x_img].astype(np.float32)
        if nlab:
            f = img.astype(np.float64)
            nuc[k + "_in"] = np.bincount(lab.ravel(), weights=f.ravel(), minlength=nlab + 1)[1:] / np.maximum(nuc.voxels, 1)
            nuc[k + "_shell"] = (np.bincount(near[shell], weights=f[shell], minlength=nlab + 1)[1:]
                                 / np.maximum(nuc.shell_voxels, 1))
    reads.to_parquet(out / "reads.parquet", index=False)
    nuc.to_parquet(out / "nuclei.parquet", index=False)
    if channels:
        np.savez(out / "if_hist.npz", **hists)
    print(pos, len(reads), "reads", nlab, "nuclei", f"{time.time() - t0:.0f}s", flush=True)
