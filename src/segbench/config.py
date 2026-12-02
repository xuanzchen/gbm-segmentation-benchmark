"""Study and site configuration.

Two JSON files:

- the **study config** (``configs/gbm.json`` in this repository): voxel size, the segmentation arms, the samples and
  their settings, the labmate's annotation round the comparison uses;
- the **site config** (template ``configs/site.example.json``): where the lab's data, the lab's pipelines, the
  reference results, the work directory and the software environments are on this machine.

They are found from the ``--study`` / ``--site`` options or the ``SEGBENCH_STUDY`` / ``SEGBENCH_SITE`` environment
variables (the study config defaults to the one of this repository). Relative paths in the study config are relative
to the study config's directory.

Only the standard library is used, and the module runs on Python 3.8 (the ComSeg environment imports it).
"""
from __future__ import annotations

import json
import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DEFAULT_STUDY = REPO / "configs" / "gbm.json"


def _drop_doc(obj):
    """The config files carry ``_doc`` keys as comments; they are removed on reading."""
    if isinstance(obj, dict):
        return {k: _drop_doc(v) for k, v in obj.items() if not k.startswith("_")}
    if isinstance(obj, list):
        return [_drop_doc(v) for v in obj]
    return obj


def _read(path):
    with open(path, encoding="utf-8") as f:
        return _drop_doc(json.load(f))


class ConfigError(RuntimeError):
    pass


class Config:
    """Study settings plus the site's paths. ``Config.load()`` reads both files."""

    def __init__(self, study, site, study_path=None, site_path=None):
        self.study = study
        self.site = site
        self.study_path = Path(study_path) if study_path else None
        self.site_path = Path(site_path) if site_path else None

    @classmethod
    def load(cls, study=None, site=None):
        study_path = Path(study or os.environ.get("SEGBENCH_STUDY") or DEFAULT_STUDY)
        site_path = site or os.environ.get("SEGBENCH_SITE")
        if not site_path:
            raise ConfigError("no site config: pass --site or set SEGBENCH_SITE (template: configs/site.example.json)")
        return cls(_read(study_path), _read(site_path), study_path, site_path)

    # ---- site
    def path(self, key):
        """A path of the site config (``work_dir``, ``raw_root``, ``downstream_root``, ...)."""
        try:
            return Path(self.site["paths"][key])
        except KeyError:
            raise ConfigError(f"site config has no paths.{key}") from None

    def env(self, key):
        """An executable or environment of the site config (``envs.<key>``)."""
        try:
            return self.site["envs"][key]
        except KeyError:
            raise ConfigError(f"site config has no envs.{key}") from None

    def marker_table(self, key):
        """One of the labmate's marker tables (``marker_tables.<key>``: cluster_v01, cluster_v02, annotation)."""
        try:
            return Path(self.site["marker_tables"][key])
        except KeyError:
            raise ConfigError(f"site config has no marker_tables.{key}") from None

    @property
    def work(self):
        return self.path("work_dir")

    # ---- study
    def _study_relative(self, value):
        p = Path(value)
        if p.is_absolute() or self.study_path is None:
            return p
        return (self.study_path.parent / p).resolve()

    @property
    def xy_um(self):
        return float(self.study["voxel_um"]["xy"])

    @property
    def z_um(self):
        return float(self.study["voxel_um"]["z"])

    @property
    def image_px(self):
        return int(self.study["image_px"])

    @property
    def labels_dir(self):
        """Directory of the hand-made cluster labels, ``<S>.csv`` (arm, cluster, label, reason)."""
        return self._study_relative(self.study["manual_labels"])

    @property
    def atlas(self):
        return self.study["atlas"]

    @property
    def arms(self):
        return self.study["arms"]

    def arm(self, key):
        try:
            return self.study["arms"][key]
        except KeyError:
            raise ConfigError(f"unknown arm {key!r}; known: {', '.join(self.study['arms'])}") from None

    @property
    def viewer_arms(self):
        return list(self.study["viewer_arms"])

    @property
    def sample_names(self):
        return list(self.study["samples"])

    def sample(self, name):
        try:
            settings = self.study["samples"][name]
        except KeyError:
            raise ConfigError(f"unknown sample {name!r}; known: {', '.join(self.study['samples'])}") from None
        return Sample(self, name, settings)

    @property
    def summary_dir(self):
        """Tables over all samples (reassignment summary)."""
        return self.work / "summary"


class Sample:
    """One sample: its settings and the paths of its inputs and outputs.

    Inputs follow the lab's layout (Auto_starFinder): ``<raw_root>/<S>/02_registration001_<S>/PositionNNN/`` with the
    spot table ``goodPoints_max3d_<spot>_tri.csv``, the 3D Cellpose nuclei ``seg/dapi_cellpose/<pos>_dapi3d_cellpose.tif``
    and the registered image ``localRegistered_image.mat``. Samples whose lab tree has no 3D nuclei use a mirror of it
    (``<mirror_root>/<S>/02_registration001_<S>``, see ``slurm/mirror_sample.sh``). Outputs go to ``<work_dir>/<S>/``.
    """

    def __init__(self, cfg, name, settings):
        self.cfg = cfg
        self.name = name
        self.s = settings

    def __repr__(self):
        return f"Sample({self.name!r})"

    # ---- settings
    @property
    def spot(self):
        return str(self.s["spot"])

    @property
    def match(self):
        """Stem of the spot table the sample's arms use (``goodPoints_max3d_<spot>_tri``)."""
        return f"goodPoints_max3d_{self.spot}_tri"

    @property
    def tiles(self):
        """Tile configuration directory (under the registration directory) the lab's stitching used."""
        return self.s["tiles"]

    @property
    def normal(self):
        return bool(self.s.get("normal", False))

    @property
    def mirror(self):
        return bool(self.s.get("mirror", False))

    @property
    def atlas_k(self):
        return str(self.s["atlas_k"])

    @property
    def atlas_res(self):
        return str(self.s["atlas_res"])

    @property
    def atlas_tag(self):
        return self.s["atlas_tag"]

    @property
    def if_channels(self):
        """IF stains looked up at every read (only where the raw IF stacks exist): {name: channel directory}."""
        return dict(self.s.get("if_channels", {}))

    # ---- inputs
    @property
    def lab_registration(self):
        """Name of the sample's registration directory in the lab's tree."""
        return self.s.get("lab_registration", f"02_registration001_{self.name}")

    @property
    def lab_root(self):
        """The lab's registration directory (spot tables, the labmate's per-FOV ClusterMap runs)."""
        return self.cfg.path("raw_root") / self.name / self.lab_registration

    @property
    def root(self):
        """Registration directory the arms read: the lab's own, or the mirror for samples without 3D nuclei there."""
        if self.mirror:
            return self.cfg.path("mirror_root") / self.name / f"02_registration001_{self.name}"
        return self.cfg.path("raw_root") / self.name / f"02_registration001_{self.name}"

    def spot_table(self, pos):
        return self.root / pos / f"{self.match}.csv"

    def nuclei_labels(self, pos):
        return self.root / pos / "seg" / "dapi_cellpose" / f"{pos}_dapi3d_cellpose.tif"

    def positions(self):
        return sorted(p.name for p in self.root.glob("Position[0-9][0-9][0-9]"))

    @property
    def coords_reference(self):
        """The lab's integration whose tile coordinates our published arms must reproduce (checked by ``publish``)."""
        ref = self.s.get("coords_reference")
        return self.cfg.path("raw_root") / ref.format(S=self.name, match=self.match) if ref else None

    # ---- outputs
    @property
    def work(self):
        return self.cfg.work / self.name

    def fov_list(self, name):
        return self.work / f"fovs_{name}.txt"

    def read_fovs(self, name):
        return self.fov_list(name).read_text().split()

    def data(self, pos=None):
        d = self.work / "data"
        return d / pos if pos else d

    def run(self, run, pos=None):
        d = self.work / "runs" / run
        return d / pos if pos else d

    @property
    def publish_reg(self):
        """Staging of the per-FOV results in the lab's layout, read by the lab's stitcher."""
        return self.work / "publish" / f"02_registration001_{self.name}"

    def integration(self, suffix):
        return self.work / "publish" / f"03_integration001_{self.name}" / f"cr_integ_{suffix}-{self.match}"

    def arm_dir(self, arm):
        """Stitched result of an arm: ours under publish/; linsize of a non-mirror sample = the lab's delivery."""
        a = self.cfg.arm(arm)
        if a.get("source") == "lab" and not self.mirror:
            return (self.cfg.path("raw_root") / self.name / f"03_integration001_{self.name}" /
                    f"cr_integ_{a['suffix']}-{self.match}")
        return self.integration(a["suffix"])

    def arm_h5ad(self, arm):
        return self.arm_dir(arm) / f"adata_{self.name}_clustermap_{self.cfg.arm(arm)['suffix']}.h5ad"

    def arm_centres(self, arm):
        return self.arm_dir(arm) / f"cell_centers_{self.name}_clustermap_{self.cfg.arm(arm)['suffix']}.csv"

    def arm_reads(self, arm):
        return self.arm_dir(arm) / f"remain_reads_{self.name}_clustermap_{self.cfg.arm(arm)['suffix']}.csv"

    # ---- the labmate's annotation round (atlas) and our runs of his pipeline
    @property
    def atlas_dir(self):
        return self.cfg.path("downstream_root") / self.cfg.atlas["dir"]

    @property
    def atlas_pipeline(self):
        return self.atlas_dir / self.cfg.atlas["pipeline"]

    @property
    def atlas_param(self):
        """His r002 parameter folder name for the sample's settings (dims 1:30, k, Louvain, UMAP, t-SNE, seed, res)."""
        k = self.atlas_k
        return f"d1to30_k{k}_a1_u{k}_md0.001_sp3_p30_s1234_r{self.atlas_res}"

    @property
    def cluster_key(self):
        return f"cluster.single.res{self.atlas_res}"

    def atlas_raw(self):
        """His atlas input of this sample (R40 ClusterMap): raw h5ad, points parquet, cell centres."""
        r = self.atlas_dir / "001_rawh5ad"
        tag = self.atlas_tag
        return (r / f"adata_{self.name}_clustermap_{tag}.h5ad", r / f"adata_{self.name}_clustermap_{tag}_points.parquet",
                r / f"cell_centers_{self.name}_clustermap_{tag}.csv")

    def atlas_annotation(self):
        """His annotated metadata of the sample (cell_barcode, rough_celltype, his clusters)."""
        return (self.atlas_pipeline / f"saveout107_annotation_seurat.{self.cfg.atlas['annotation']}" / self.name /
                f"{self.name}_annotated_metadata.csv")

    def atlas_map(self):
        return (self.atlas_pipeline / "config_bysample" /
                f"step107_annotation_map.{self.cfg.atlas['annotation']}.{self.name}.csv")

    def annot(self, arm):
        """Our run of his single-sample pipeline on one arm (save001 / save101 / save102 / save106)."""
        return self.work / "annot_atlas" / arm

    def clusters_csv(self, arm):
        if arm == "orig":
            return (self.atlas_pipeline / f"saveout102_cluster_seurat.{self.cfg.atlas['clusters']}.k{self.atlas_k}" /
                    self.name / self.atlas_param / f"{self.name}_cells.csv")
        return self.annot(arm) / "save102" / self.name / self.atlas_param / f"{self.name}_cells.csv"

    def afte_h5ad(self, arm):
        if arm == "orig":
            return self.atlas_pipeline / "saveout001_pp_scanpy" / self.name / f"{self.name}_afTE.h5ad"
        return self.annot(arm) / "save001" / self.name / f"{self.name}_afTE.h5ad"

    def deg_dir(self, arm):
        if arm == "orig":
            return (self.atlas_pipeline / f"saveout106_deg_seurat.{self.cfg.atlas['clusters']}" / self.name /
                    self.cluster_key)
        return self.annot(arm) / "save106" / self.name / self.cluster_key

    @property
    def draft_dir(self):
        v = self.cfg.atlas["markers_version"]
        return self.work / "annot_atlas" / ("draft" if self.cfg.atlas["annotation"] == "atlas_v01" else f"draft_{v}")

    @property
    def manual_labels(self):
        return self.cfg.labels_dir / f"{self.name}.csv"

    # ---- evaluation and reassignment
    @property
    def viewer_json(self):
        return self.cfg.work / "viewer" / "data" / f"{self.name}.json"

    @property
    def fair_compare_csv(self):
        return self.work / "metrics" / "fair_compare.csv"

    def units(self, base):
        return self.work / "reassign" / "units" / base

    def reassign_run(self, base, method):
        return self.work / "reassign" / "runs" / base / method

    @property
    def reassign_eval(self):
        return self.work / "reassign" / "eval.json"

    @property
    def reassign_pool(self):
        """Read sums per base cluster before / after every method (the change views of the reassignment page)."""
        return self.work / "reassign" / "pool.json"


def strip_sample(name, sample):
    """Cell barcode without the ``<S>_`` prefix the labmate's pipeline adds."""
    name = str(name)
    return name[len(sample) + 1:] if name.startswith(sample + "_") else name
