"""The lab's stitcher (Auto_starFinder ``segResultsStitch_v1_20260112.py``) unchanged, except that FOVs where the
segmentation found no cell are skipped instead of raising.

Such FOVs (tissue-free edges) get no ``remain_reads_raw.csv``, so the RNA restore writes no
``remain_reads_assigned.csv`` and ``select_clustermap_source`` raises FileNotFoundError. The July version of the
stitcher (used for the lab's mat260714 matrices) skipped them. Here such a FOV is loaded as its own empty
remain_reads.csv / cell_center.csv: ``integrate_tiles`` appends nothing for an empty FOV and leaves the cell barcode
offset alone, so the result equals skipping it. Any other missing file still raises.

Run as ``python -m segbench.publish.stitch <the stitcher's arguments>``; the stitcher is taken from
``<auto_starfinder>/01_upstream_pipeline/04_CellReadsIntegration`` of the site config (``SEGBENCH_SITE``).
"""
import sys
from pathlib import Path

import pandas as pd

STITCHER_DIR = Path("01_upstream_pipeline") / "04_CellReadsIntegration"
STITCHER = "segResultsStitch_v1_20260112"


def load_stitcher(auto_starfinder):
    sys.path.insert(0, str(Path(auto_starfinder) / STITCHER_DIR))
    st = __import__(STITCHER)
    _select, _load = st.select_clustermap_source, st.load_clustermap_source

    def no_cell_dir(seg_dir, output_label):
        d = Path(seg_dir) / f"clustermap_{output_label}"
        centers = d / "cell_center.csv"
        if output_label == "auto" or not centers.is_file() or (d / "remain_reads_raw.csv").exists():
            return None
        return d if pd.read_csv(centers, index_col=0).empty else None

    def select_clustermap_source(seg_dir, output_label, clean_gene_match_string):
        try:
            return _select(seg_dir, output_label, clean_gene_match_string)
        except FileNotFoundError:
            d = no_cell_dir(seg_dir, output_label)
            if d is None:
                raise
            print(f"- {Path(seg_dir).parent.name}: ClusterMap found no cell, skipped")
            return d

    def load_clustermap_source(source_dir):
        d = Path(source_dir)
        if (d / "remain_reads_assigned.csv").is_file():
            return _load(source_dir)
        rr = pd.read_csv(d / "remain_reads.csv", index_col=0)
        cc = pd.read_csv(d / "cell_center.csv", index_col=0)
        # for a FOV without any cell ClusterMap may write just "" (no header) to both files
        if "spot_location_1" not in rr.columns:
            rr = pd.DataFrame(columns=["gene_name", "spot_location_1", "spot_location_2", "spot_location_3", "gene",
                                       "is_noise", "clustermap"])
        if "cell_barcode" not in cc.columns:
            cc = pd.DataFrame(columns=["cell_barcode", "column", "row", "z_axis"])
        return rr, cc

    st.select_clustermap_source, st.load_clustermap_source = select_clustermap_source, load_clustermap_source
    return st


def main():
    from segbench.config import Config

    cfg = Config.load()
    st = load_stitcher(cfg.path("auto_starfinder"))
    return st.main()


if __name__ == "__main__":
    sys.exit(main())
