"""Whole-cell 3D Cellpose on two channels: the merge of all sequencing rounds (cytoplasm stand-in) and ref-DAPI.

The labmate's recipe from embryo samples: Cellpose's tissue model on the all-round merge as cytoplasm + DAPI as
nucleus. Models: ``tissuenet_cp3`` (Cellpose 3.1, the TissueNet model, channels = [cytoplasm, nucleus]; the
``cellpose3`` environment) or the Cellpose 4.2 generalists ``cpsam_v2`` / ``cpsam`` / ``cpdino`` (channels passed as
they are; the ``cellpose4`` environment), all fp32. Input ``data/<pos>/merge_bin2.npz`` (``segbench merge``): xy
binned 2x (0.284 um), z kept (0.339 um). ``smooth``: Gaussian on the merge in um (0 = as it is). ``mode`` 3d =
Cellpose's true 3D (do_3D, flows from xy, xz, yz); stitch = 2D per slice, masks stitched across z at IoU ``stitch``.

``segment_fov`` reads ``RUN_DIR/xyz.npy`` (x = column, y = row, z = 1-based slice) and writes ``RUN_DIR/cell.npy``
(mask label at each read, 0 = outside every mask) and ``RUN_DIR/masks.tif``. ``segment_fovs`` runs it per FOV in the
model's environment and turns ``cell.npy`` into ``runs/<run>/<pos>/assign.parquet``.

This module imports only numpy, scipy and tifffile at the top: the Cellpose environments have no pandas.
"""
import os
import shutil
import subprocess
import time

import numpy as np
import tifffile
from scipy import ndimage as ndi

F = 2
MODELS = ["tissuenet_cp3", "cpsam_v2", "cpsam", "cpdino", "cyto3"]
CELLPOSE3 = ("tissuenet_cp3", "cyto3")   # Cellpose 3 models (the cellpose3 environment); the others need Cellpose 4


def segment_fov(sample, pos, run_dir, model, cyto="max", smooth=0.0, diameter=None, cellprob=0.0, mode="3d",
                stitch=0.25, min_size=1000):
    cfg = sample.cfg
    xy, zu = cfg.xy_um, cfg.z_um
    last = cfg.image_px - 1
    t0 = time.time()
    z = np.load(sample.data(pos) / "merge_bin2.npz")
    cyto_img, dapi = z[cyto].astype(np.float32), z["dapi"].astype(np.float32)
    if smooth > 0:
        cyto_img = ndi.gaussian_filter(cyto_img, sigma=(smooth / zu, smooth / (xy * F), smooth / (xy * F)))
    img = np.stack([cyto_img, dapi], axis=1)          # (z, channel, row, col)
    x, y, zz = np.load(run_dir / "xyz.npy")
    zi, yi, xi = zz - 1, np.minimum(y, last) // F, np.minimum(x, last) // F

    import torch
    from cellpose import models, version

    if model in CELLPOSE3:
        # On the Xeon 6458Q nodes the Cellpose 3 net gives different, often broken flows from run to run with more than
        # one torch thread (|dP| up to 1e20; mkldnn off and AVX2 do not fix it); 1 thread is stable. The Cellpose 4
        # models are stable at 16 threads.
        torch.set_num_threads(1)

    kw = dict(channel_axis=1, z_axis=0, diameter=diameter, cellprob_threshold=cellprob, min_size=min_size,
              batch_size=32)
    if mode == "3d":
        kw.update(do_3D=True, anisotropy=zu / (xy * F))
    else:
        kw.update(do_3D=False, stitch_threshold=stitch)
    if model in CELLPOSE3:                             # Cellpose 3: channels = [cytoplasm, nucleus], 1-based
        net = models.CellposeModel(gpu=True, model_type=model)
        if diameter is None:
            kw["diameter"] = net.diam_mean
        kw["channels"] = [1, 2]
    else:
        net = models.CellposeModel(gpu=True, pretrained_model=model, use_bfloat16=False)
    out = net.eval(img, **kw)
    masks = out[0].astype(np.uint32)
    cell = masks[zi, yi, xi]
    np.save(run_dir / "cell.npy", cell)
    tifffile.imwrite(run_dir / "masks.tif", masks, compression="zlib")
    print(pos, f"cellpose {version}, {model}, {int(masks.max())} cells, {np.mean(cell > 0):.3f} of reads inside, "
          f"{time.time() - t0:.0f} s", flush=True)


def cellpose_options(opts):
    """Command-line options of ``segbench cellpose-fov`` from a dict (model, cyto, diameter, ...)."""
    args = []
    for k, v in opts.items():
        if v is None:
            continue
        args += [f"--{k.replace('_', '-')}", str(v)]
    return args


def segment_fovs(sample, run, positions, opts, python=None):
    """Cellpose on each FOV (skipping FOVs with an assign.parquet), each in its own process of the model's environment.

    ``opts``: model, cyto, diameter, ... as ``segment_fov`` takes them. ``python``: the interpreter of the Cellpose
    environment (default: ``envs.cellpose3`` for Cellpose 3 models, else ``envs.cellpose4`` of the site config).
    """
    import pandas as pd   # this part runs in the analysis environment

    cfg = sample.cfg
    model = opts["model"]
    py = python or cfg.env("cellpose3" if model in CELLPOSE3 else "cellpose4")
    src = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    env = dict(os.environ, PYTHONPATH=src + os.pathsep + os.environ.get("PYTHONPATH", ""))
    timer = ["/usr/bin/time", "-f", "%e s wall, %M kB peak"] if shutil.which("/usr/bin/time") else []
    for pos in positions:
        o = sample.run(run, pos)
        o.mkdir(parents=True, exist_ok=True)
        if (o / "assign.parquet").exists():
            continue
        r = pd.read_parquet(sample.data(pos) / "reads.parquet", columns=["x", "y", "z"])
        np.save(o / "xyz.npy", r[["x", "y", "z"]].to_numpy(np.int64).T)
        cmd = timer + [py, "-m", "segbench", "--study", str(cfg.study_path), "--site", str(cfg.site_path),
                       "cellpose-fov", sample.name, pos, str(o)] + cellpose_options(opts)
        subprocess.run(cmd, check=True, env=env)
        c = np.load(o / "cell.npy").astype(np.int64)
        pd.DataFrame({"read_id": np.arange(len(c)), "cell": np.where(c > 0, c, -1)}).to_parquet(
            o / "assign.parquet", index=False)
        os.remove(o / "xyz.npy")
        os.remove(o / "cell.npy")
    print("cellpose", run, "python", py, "positions", len(positions), flush=True)
