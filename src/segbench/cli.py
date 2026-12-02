"""Command line: ``segbench [--study S] [--site S] <command> ...`` (or ``python -m segbench``).

Every command works on one sample of the study config and runs in the environment named in its help (the analysis
environment unless stated). Heavy steps are meant for compute nodes; ``slurm/`` has the job scripts and drivers.
Imports are local to each command, so that the light environments (ComSeg, Cellpose) need only what their command
uses.
"""
import argparse
import sys

from . import __version__
from .config import Config, ConfigError


def _sample(args):
    return args.cfg.sample(args.sample)


# ---- segmentation
def cmd_prep(args):
    from .segment.prep import prep_fov
    s = _sample(args)
    for p in args.positions:
        prep_fov(s, p)


def cmd_comseg(args):
    from .segment.comseg import run_comseg
    s = _sample(args)
    a = args.cfg.arm(args.arm)
    run_comseg(s, args.position, a["run"], float(a["comseg"]["diameter_um"]), float(a["comseg"]["max_radius_um"]))


def cmd_cellpose_fovs(args):
    from .segment.fovs import cellpose_fovs
    cellpose_fovs(_sample(args))


def cmd_merge(args):
    from .segment.merge import prep_merge
    s = _sample(args)
    for p in args.positions:
        if args.skip_done and (s.data(p) / "merge_bin2.npz").exists():
            continue
        prep_merge(s, p)


def cmd_cellpose(args):
    from .segment.cellpose import segment_fovs
    s = _sample(args)
    a = args.cfg.arm(args.arm)
    segment_fovs(s, a["run"], args.positions, a["cellpose"], python=args.python)


def cmd_cellpose_fov(args):
    from pathlib import Path

    from .segment.cellpose import segment_fov
    segment_fov(_sample(args), args.position, Path(args.run_dir), args.model, cyto=args.cyto, smooth=args.smooth,
                diameter=args.diameter, cellprob=args.cellprob, mode=args.mode, stitch=args.stitch,
                min_size=args.min_size)


def cmd_expand(args):
    from .segment.expand import expand_masks
    s = _sample(args)
    e = args.cfg.arm(args.arm)["expand"]
    expand_masks(s, e["from_run"], e["distance_um"], args.positions)


# ---- publishing
def cmd_publish(args):
    from .publish.publish import publish, publish_clustermap
    s = _sample(args)
    if "clustermap" in args.cfg.arm(args.arm):
        publish_clustermap(s, args.arm)
    else:
        publish(s, args.arm)


# ---- annotation
def cmd_draft(args):
    from .annotate.draft import draft_labels
    draft_labels(_sample(args), args.arm)


def cmd_markers(args):
    from .annotate.markers import marker_labels
    s = _sample(args)
    for arm in args.arms:
        marker_labels(s, arm)


def cmd_evidence(args):
    from .annotate.evidence import evidence_sheet
    evidence_sheet(_sample(args), args.arm, borrowed=args.borrowed)


# ---- evaluation
def cmd_viewer_export(args):
    from .evaluate.viewer import export_viewer
    export_viewer(_sample(args))


def cmd_viewer_purity(args):
    from .evaluate.purity import add_purity
    add_purity(_sample(args))


def cmd_fair_compare(args):
    from .evaluate.purity import fair_compare
    fair_compare(_sample(args))


# ---- reassignment
def cmd_units(args):
    from .reassign.units import build_units
    build_units(_sample(args), args.base)


def cmd_rcorr_input(args):
    from .reassign.rcorr import write_inputs
    write_inputs(_sample(args), args.method, args.base, args.block_fovs)


def cmd_rcorr_parse(args):
    from .reassign.rcorr import parse
    parse(_sample(args), args.method, args.base)


def cmd_mistic(args):
    from .reassign.mistic import run_mistic
    run_mistic(_sample(args), args.base, args.block, args.block_fovs)


def cmd_resolvi(args):
    from .reassign import resolvi
    s = _sample(args)
    if args.collect_only:
        resolvi.collect(s, args.base)
    else:
        resolvi.run_resolvi(s, args.base)


def cmd_split_input(args):
    from .reassign.split import write_inputs
    write_inputs(_sample(args), args.base)


def cmd_split_parse(args):
    from .reassign.split import parse
    parse(_sample(args), args.base)


def cmd_readlevel(args):
    from .reassign.readlevel import readlevel_counts
    readlevel_counts(_sample(args), args.base, args.method)


def cmd_evaluate(args):
    from .reassign.evaluate import evaluate
    evaluate(_sample(args))


def cmd_summarize(args):
    from .reassign.summarize import summarize
    summarize(args.cfg)


def build_parser():
    p = argparse.ArgumentParser(prog="segbench", description=__doc__.split("\n\n")[0])
    p.add_argument("--version", action="version", version=f"segbench {__version__}")
    p.add_argument("--study", help="study config (default: $SEGBENCH_STUDY or configs/gbm.json)")
    p.add_argument("--site", help="site config (default: $SEGBENCH_SITE)")
    sub = p.add_subparsers(dest="command", metavar="command")
    sub.required = True

    def add(name, func, help_, sample=True):
        q = sub.add_parser(name, help=help_, description=help_)
        q.set_defaults(func=func)
        if sample:
            q.add_argument("sample")
        return q

    q = add("prep", cmd_prep, "per-FOV reads with their nucleus, and the nucleus table (data/<pos>/)")
    q.add_argument("positions", nargs="+")
    q = add("comseg", cmd_comseg, "ComSeg on one FOV (ComSeg environment)")
    q.add_argument("position")
    q.add_argument("--arm", default="comseg")
    add("cellpose-fovs", cmd_cellpose_fovs, "FOVs to run Cellpose on (fovs_cpm.txt)")
    q = add("merge", cmd_merge, "all-round merge image of each FOV, the Cellpose cytoplasm channel")
    q.add_argument("positions", nargs="+")
    q.add_argument("--skip-done", action="store_true", help="skip FOVs that have merge_bin2.npz")
    q = add("cellpose", cmd_cellpose, "Cellpose arm on FOVs: each FOV in the model's environment, then assign.parquet")
    q.add_argument("arm")
    q.add_argument("positions", nargs="+")
    q.add_argument("--python", help="python of the Cellpose environment (default: from the site config)")
    q = add("cellpose-fov", cmd_cellpose_fov, "Cellpose on one FOV (Cellpose environment; used by `cellpose`)")
    q.add_argument("position")
    q.add_argument("run_dir")
    q.add_argument("--model", required=True, choices=["tissuenet_cp3", "cpsam_v2", "cpsam", "cpdino", "cyto3"])
    q.add_argument("--cyto", default="max", choices=["max", "mean"])
    q.add_argument("--smooth", type=float, default=0.0)
    q.add_argument("--diameter", type=float, default=None)
    q.add_argument("--cellprob", type=float, default=0.0)
    q.add_argument("--mode", default="3d", choices=["3d", "stitch"])
    q.add_argument("--stitch", type=float, default=0.25)
    q.add_argument("--min-size", type=int, default=1000)
    q = add("expand", cmd_expand, "expanded Cellpose arm: reads outside the masks to the nearest mask within D um")
    q.add_argument("arm")
    q.add_argument("positions", nargs="+")
    q = add("publish", cmd_publish, "whole-sample h5ad of an arm through the lab's stitcher and count matrix")
    q.add_argument("arm")
    q = add("draft-labels", cmd_draft, "draft cluster labels borrowed from the labmate's R40 labels by shared reads")
    q.add_argument("arm")
    q = add("marker-labels", cmd_markers, "marker-only cluster labels and their agreement with the other labels")
    q.add_argument("arms", nargs="+")
    q = add("evidence", cmd_evidence, "per-cluster evidence sheet for labelling an arm by hand")
    q.add_argument("arm")
    q.add_argument("--borrowed", action="store_true", help="add the label shares of draft-labels")
    add("viewer-export", cmd_viewer_export, "data of the comparison page (viewer/data/<S>.json)")
    add("viewer-purity", cmd_viewer_purity, "add the purity table and the equal-depth dot plot to the page data")
    add("fair-compare", cmd_fair_compare, "purity table per arm and family (metrics/fair_compare.csv)")
    q = add("units", cmd_units, "reassignment inputs of a base segmentation (reassign/units/<base>)")
    q.add_argument("base", choices=["comseg", "r40"])
    q = add("rcorr-input", cmd_rcorr_input, "FastReseg / cellAdmix input blocks")
    q.add_argument("method", choices=["fastreseg", "celladmix"])
    q.add_argument("base", choices=["comseg", "r40"])
    q.add_argument("--block-fovs", type=int, help="FOVs per block (default: 10 for cellAdmix, all for FastReseg)")
    q = add("rcorr-parse", cmd_rcorr_parse, "FastReseg / cellAdmix results -> counts.h5ad")
    q.add_argument("method", choices=["fastreseg", "celladmix"])
    q.add_argument("base", choices=["comseg", "r40"])
    q = add("mistic", cmd_mistic, "MisTIC on one block of FOVs (mistic environment)")
    q.add_argument("base", choices=["comseg", "r40"])
    q.add_argument("block", type=int)
    q.add_argument("--block-fovs", type=int, default=20)
    q = add("resolvi", cmd_resolvi, "resolVI on the whole sample (resolvi environment, GPU)")
    q.add_argument("base", choices=["comseg", "r40"])
    q.add_argument("--collect-only", action="store_true", help="only rebuild counts.h5ad from corrected_all.npy")
    q = add("split-input", cmd_split_input, "SPLIT input matrix")
    q.add_argument("base", choices=["comseg", "r40"])
    q = add("split-parse", cmd_split_parse, "SPLIT purified counts -> counts.h5ad")
    q.add_argument("base", choices=["comseg", "r40"])
    q = add("readlevel-parse", cmd_readlevel, "read-level reassignment results (MisTIC) -> counts.h5ad")
    q.add_argument("base", choices=["comseg", "r40"])
    q.add_argument("method")
    add("evaluate", cmd_evaluate, "before / after numbers of the reassignment methods (reassign/eval.json, pool.json)")
    add("summarize", cmd_summarize, "reassignment summary over samples (summary/reassign_long.csv, reassign.md)",
        sample=False)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    try:
        args.cfg = Config.load(args.study, args.site)
    except ConfigError as e:
        sys.exit(f"segbench: {e}")
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
