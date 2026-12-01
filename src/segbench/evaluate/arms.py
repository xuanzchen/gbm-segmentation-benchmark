"""The labelled cells of one arm, as every comparison reads them.

Arm "orig" = the labmate's R40 result: his clusters (his atlas_v01 run, his settings of the sample) and his
atlas_manual_v02 labels per cell. Other arms = our runs of his pipeline with his settings of the sample, labelled
cluster by cluster by hand (``labels/manual_v02/<S>.csv``). Cells without a label are "unresolved".
"""
import pandas as pd


def manual_labels(sample):
    return pd.read_csv(sample.manual_labels, dtype={"cluster": str})


def his_labels(sample):
    return pd.read_csv(sample.atlas_annotation(), usecols=["cell_barcode", "rough_celltype"],
                       dtype={"cell_barcode": str}).set_index("cell_barcode").rough_celltype


def cell_table(sample, arm, man=None):
    """Cells of the arm (index = cell barcode without the sample prefix): cluster, his UMAP columns, label."""
    t = pd.read_csv(sample.clusters_csv(arm), dtype={"cellbarcode": str, "cluster": str}).set_index("cellbarcode")
    if arm == "orig":
        t["label"] = his_labels(sample).reindex(t.index).fillna("unresolved")
    else:
        man = manual_labels(sample) if man is None else man
        mp = man[man.arm == arm].set_index("cluster").label
        t["label"] = t.cluster.map(mp).fillna("unresolved")
    return t
