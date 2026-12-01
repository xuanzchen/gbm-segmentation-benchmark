"""Whole-sample cell x gene h5ad of one arm, built exactly like the lab's delivered results.

``publish(sample, arm)``: per-FOV assignments -> lab layout (``lab_layout``) -> the lab's stitcher with the lab's tile
configuration of the sample -> the lab's ``csv2CountMatrix.py``. Output: ``publish/03_integration001_<S>/
cr_integ_<suffix>-<spot table>/`` (coords.csv, tuned_coords.csv, cell_centers_*.csv, remain_reads_*.csv, adata_*.h5ad).
The tile coordinates must equal those of the lab's own integration of the sample (``coords_reference``); the check
is printed.

``publish_clustermap(sample, arm)``: the same for a ClusterMap arm run with the lab's own scripts in the mirror
(linsize of the mirror samples, ``slurm/mirror_sample.sh``): its per-FOV output is staged (hard links), the lab's
``p21_restore_rna_suffix.py`` restores the read suffixes per FOV, then stitcher and count matrix as above.
"""
import filecmp
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .layout import lab_layout

UPSTREAM = Path("01_upstream_pipeline")


def _env(cfg):
    src = str(Path(__file__).resolve().parents[2])
    return dict(os.environ, SEGBENCH_STUDY=str(cfg.study_path), SEGBENCH_SITE=str(cfg.site_path),
                PYTHONPATH=src + os.pathsep + os.environ.get("PYTHONPATH", ""))


def _link_tiles(sample, reg):
    reg.mkdir(parents=True, exist_ok=True)
    tile = reg / sample.tiles
    if not os.path.lexists(tile):
        tile.symlink_to(sample.root / sample.tiles)
    return tile


def stitch_and_count(sample, reg, label, suffix):
    """The lab's stitcher (with the empty-FOV fix) and count matrix on a staged registration directory."""
    cfg = sample.cfg
    S = sample.name
    out = sample.integration(suffix)
    out.mkdir(parents=True, exist_ok=True)
    tile = reg / sample.tiles
    env = _env(cfg)
    subprocess.run([sys.executable, "-u", "-m", "segbench.publish.stitch",
                    "--tile_initial", str(tile / "TileConfiguration.initial.txt"),
                    "--tile_registered", str(tile / "TileConfiguration.Fiji.txt"),
                    "--tile_grid", str(tile / "tile_summary.csv"), "--input_reg_dir", str(reg), "--output_dir", str(out),
                    "--coords_output", str(out / "coords.csv"), "--tuned_coords_output", str(out / "tuned_coords.csv"),
                    "--cell_centers_output", str(out / f"cell_centers_{S}_clustermap_{suffix}.csv"),
                    "--remain_reads_output", str(out / f"remain_reads_{S}_clustermap_{suffix}.csv"),
                    "--figure_output_dir", str(out), "--image_width", str(cfg.image_px), "--seg_method", "clustermap",
                    "--project_name", S, "--output_suffix", suffix, "--clean_gene_match_string", sample.match,
                    "--clustermap_output_label", label], check=True, env=env)
    subprocess.run([sys.executable, "-u", str(cfg.path("auto_starfinder") / UPSTREAM / "04_CellReadsIntegration" /
                                              "csv2CountMatrix.py"),
                    "--input_csv", str(out / f"remain_reads_{S}_clustermap_{suffix}.csv"),
                    "--output_h5ad", str(out / f"adata_{S}_clustermap_{suffix}.h5ad")], check=True, env=env)
    ref = sample.coords_reference
    for f in ("coords.csv", "tuned_coords.csv"):
        if ref is None:
            print(f"{f}: no coords_reference for {S}, not checked")
        elif (ref / f).exists() and filecmp.cmp(out / f, ref / f, shallow=False):
            print(f"{f} identical to {ref}")
        else:
            print(f"{f} DIFFERS from {ref}")
    return out


def publish(sample, arm):
    a = sample.cfg.arm(arm)
    reg = sample.publish_reg
    _link_tiles(sample, reg)
    lab_layout(sample, a["run"], a["label"], reg, a.get("centres", "nucleus"))
    out = stitch_and_count(sample, reg, a["label"], a["suffix"])
    print(f"STATUS: SUCCESS {arm} -> {out}")


def _restore(cfg, log_dir, pos_dir, label, match):
    """The lab's RNA suffix restore of one FOV, written under a temporary name first so that a killed run never leaves
    a partial file a rerun would skip. A FOV where ClusterMap found no cell has no remain_reads_raw.csv and nothing to
    restore (the stitcher skips it), nor has a FOV without ClusterMap output."""
    cm = pos_dir / "seg" / f"clustermap_{label}"
    if (cm / "remain_reads_assigned.csv").exists():
        return
    centres = cm / "cell_center.csv"
    n_lines = sum(1 for _ in open(centres)) if centres.exists() else 0
    if not (cm / "remain_reads_raw.csv").exists() and n_lines <= 1:
        return
    tmp = cm / "remain_reads_assigned.csv.tmp"
    with open(log_dir / f"{pos_dir.name}.log", "w") as log:
        subprocess.run([sys.executable, "-u", str(cfg.path("auto_starfinder") / UPSTREAM / "03_maskGeneration" /
                                                  "p21_restore_rna_suffix.py"),
                        "--raw_csv", str(pos_dir / f"{match}.csv"), "--processed_csv", str(cm / "remain_reads_raw.csv"),
                        "--output_csv", str(tmp), "--img_c", str(cfg.image_px), "--img_r", str(cfg.image_px),
                        "--rotation_deg", "0", "--tolerance", "2"], check=True, stdout=log, stderr=subprocess.STDOUT,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    tmp.rename(cm / "remain_reads_assigned.csv")


def publish_clustermap(sample, arm, workers=None):
    """Stage, restore, stitch and count one ClusterMap arm of the mirror (``arm.clustermap`` = its output label there).

    Staged in ``publish/lab_<label>/02_registration001_<S>``: per FOV the spot table (copied as a link), the ClusterMap
    output (hard links, renamed clustermap_<label>) and the 3D nuclei (hard links).
    """
    cfg = sample.cfg
    a = cfg.arm(arm)
    if not sample.mirror:
        raise SystemExit(f"{sample.name} {arm}: not a mirror sample, the lab's delivered result is used as it is")
    label, run = a["label"], a["clustermap"]
    reg = sample.work / "publish" / f"lab_{label}" / f"02_registration001_{sample.name}"
    _link_tiles(sample, reg)
    staged = 0
    for src in sorted(sample.root.glob("Position*")):
        p = reg / src.name
        (p / "seg").mkdir(parents=True, exist_ok=True)
        if not os.path.lexists(p / f"{sample.match}.csv"):
            subprocess.run(["cp", "-P", str(src / f"{sample.match}.csv"), str(p) + "/"], check=True)
        for name, dst in ((f"clustermap_{run}", f"clustermap_{label}"), ("dapi_cellpose", "dapi_cellpose")):
            if (src / "seg" / name).is_dir() and not os.path.lexists(p / "seg" / dst):
                subprocess.run(["cp", "-al", str(src / "seg" / name), str(p / "seg" / dst)], check=True)
        staged += (p / "seg" / f"clustermap_{label}").is_dir()
    print(f"{sample.name} {arm}: {staged} positions staged", flush=True)
    log_dir = cfg.work / "logs" / "restore" / f"{sample.name}_{label}"
    log_dir.mkdir(parents=True, exist_ok=True)
    positions = sorted(d for d in reg.glob("Position*") if d.is_dir())
    with ThreadPoolExecutor(max_workers=workers or int(os.environ.get("SLURM_CPUS_PER_TASK", "1"))) as ex:
        list(ex.map(lambda d: _restore(cfg, log_dir, d, label, sample.match), positions))
    print("restore done", flush=True)
    out = stitch_and_count(sample, reg, label, a["suffix"])
    print(f"STATUS: SUCCESS {arm} -> {out}")
