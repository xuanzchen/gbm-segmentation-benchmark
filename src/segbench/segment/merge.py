"""Cytoplasm stand-in for Cellpose: the merge of every sequencing round and colour channel of the registered image.

Reads ``localRegistered_image.mat`` (HDF5 ``full_image`` (round, channel, z, X, Y), uint8; X = the spot tables' x =
column), the image the reads were decoded from, so it is in the reads' frame and in ref-DAPI's frame. Per voxel over
all rounds x channels: max ("max") and mean ("mean"). Turned to (z, row, column) like ref-DAPI, then xy binned 2x by
averaging (0.284 um). Writes ``data/<pos>/merge_bin2.npz`` with max, mean and dapi (ref-DAPI binned the same way),
float16.

Checks, printed per FOV: the merge's z projection must correlate with the read density better as kept than
transposed (FOVs with >= 2000 reads), and the DAPI must agree with the 3D Cellpose nuclei: mean inside the labels
> 1.2x the mean outside, and its z projection must correlate better with the label projection as kept than
transposed (FOVs with > 1% nucleus voxels).
"""
import time

import h5py
import numpy as np
import pandas as pd
import tifffile

F = 2
# ref-DAPI of the registration directory: GBM002/003/005 (IFraw_uint8), plate04 (15_IFuint8_Fiji); else a copy of
# round001 ch03, the image the 3D Cellpose nuclei were made from
DAPI_DIRS = ("IFraw_uint8/ref-DAPI", "15_IFuint8_Fiji/ref-DAPI")
DAPI_FALLBACK = "11_refRound1/raw-refDAPI"


def bin2(a):
    d, h, w = a.shape
    return a.reshape(d, h // F, F, w // F, F).mean((2, 4), dtype=np.float32)


def corr(a, b):
    return float(np.corrcoef(a.ravel(), b.ravel())[0, 1])


def dapi_file(root, pos):
    for d in DAPI_DIRS:
        f = root / d / f"{pos}.tif"
        if f.exists():
            return f
    return root / DAPI_FALLBACK / f"{pos}.tif"


def prep_merge(sample, pos):
    root = sample.root
    data = sample.data()
    t0 = time.time()
    f = h5py.File(root / pos / "localRegistered_image.mat", "r")["full_image"]
    NR, NC, NZ, NX, NY = f.shape
    mx = np.zeros((NZ, NX, NY), np.uint8)
    sm = np.zeros((NZ, NX, NY), np.uint32)
    for r in range(NR):
        img = f[r]                                   # (channel, z, X, Y)
        np.maximum(mx, img.max(0), out=mx)
        sm += img.sum(0, dtype=np.uint32)
    mx, mean = mx.transpose(0, 2, 1), (sm / (NR * NC)).astype(np.float32).transpose(0, 2, 1)   # -> (z, row, col)
    df = dapi_file(root, pos)
    dapi = tifffile.imread(df)
    assert dapi.shape == mx.shape, (df, dapi.shape, mx.shape)
    nuc = tifffile.imread(sample.nuclei_labels(pos)) > 0
    assert nuc.shape == dapi.shape, (nuc.shape, dapi.shape)
    d32 = dapi.astype(np.float32)
    ratio = float(d32[nuc].mean() / d32[~nuc].mean()) if nuc.any() else float("nan")
    dproj, nproj = d32.max(0), nuc.max(0).astype(np.float32)
    n_kept, n_other = corr(dproj, nproj), corr(dproj.T, nproj)
    r = pd.read_parquet(data / pos / "reads.parquet", columns=["x", "y"])
    dens = np.zeros((NY // 16, NX // 16))
    np.add.at(dens, ((r.y.to_numpy() - 1) // 16, (r.x.to_numpy() - 1) // 16), 1)
    proj = mx.max(0).astype(np.float32).reshape(NY // 16, 16, NX // 16, 16).mean((1, 3))
    c_kept, c_other = corr(proj, dens), corr(proj.T, dens)
    np.savez(data / pos / "merge_bin2.npz", max=bin2(mx).astype(np.float16), mean=bin2(mean).astype(np.float16),
             dapi=bin2(d32).astype(np.float16))
    print(f"{pos}: reads {len(r)}, orientation check r kept {c_kept:.3f} vs transposed {c_other:.3f}; "
          f"max p50/p99 {np.percentile(mx, 50):.0f}/{np.percentile(mx, 99):.0f}; DAPI {df.parent.name} {dapi.dtype}, "
          f"inside/outside nuclei {ratio:.2f}, vs nuclei r kept {n_kept:.3f} transposed {n_other:.3f}; "
          f"{time.time() - t0:.0f} s", flush=True)
    if len(r) >= 2000:   # off-tissue FOVs: too few reads for the check
        assert c_kept > c_other, f"{pos}: merge orientation does not match the reads"
    if nuc.mean() > 0.01:   # FOVs with a few nuclei at most: too little for the check
        assert ratio > 1.2 and n_kept > n_other, f"{pos}: DAPI does not match the 3D Cellpose nuclei"
