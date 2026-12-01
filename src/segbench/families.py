"""Cell-type labels, their families, and the lineage marker genes of the purity metric.

The labels are the labmate's (atlas_manual_v02: tumour states, normal cell types, mixed classes, low quality). The
comparison reports them by family. The purity metric counts, for the cells of a family, the reads of the marker genes
of every lineage; the reads of lineages other than the family's own are the "other-type marker reads".
"""

# family key, display name, colour, labels
FAMILIES = [
    ("tumour", "Tumour", "#2a78d6", ["Malig.cand", "AC_like", "OPC_like", "NPC_like", "MES_like", "ECM_like"]),
    ("glia", "Normal glia", "#0f8a8a", ["Astrocytes", "OPC"]),
    ("oligo", "Oligodendrocyte", "#eda100", ["OLG", "OLG_like"]),
    ("myeloid", "Myeloid", "#eb6834", ["TAM", "Microglia", "DC"]),
    ("vascular", "Vascular", "#1baf7a", ["Vascular"]),
    ("neuron", "Neuron", "#5b67cf", ["Neuron"]),
    ("immune", "Lymphoid / other immune", "#e87ba4", ["T", "B", "Plasma", "Mast", "IFN_enriched"]),
    ("mixed", "Mixed", "#a58ad9", ["TAM_ECM-mixed", "TAM_Glial-mixed", "TAM_OLG-mixed", "MG_OLG-mixed", "Glial-mixed"]),
    ("low", "Low quality / unresolved", "#c3c2b7", ["Malig.cand.low", "unresolved"]),
]
FAMILY_OF = {label: fam for fam, _, _, labels in FAMILIES for label in labels}

# families that are not one cell type: left out of the reassignment methods' cell types
UNTYPED = {"low", "mixed"}

# marker genes per lineage (genes specific to one lineage in this panel; ambiguous genes such as CHI3L1, VCAN, CD74,
# OLIG2 left out)
LINEAGE_MARKERS = {
    "glial": ["PTPRZ1", "PTN", "EGFR", "SOX2", "GFAP", "AQP4", "SLC1A3", "GPM6A"],
    "myeloid": ["C1QC", "C1QB", "CD68", "CD163", "LYZ", "MSR1", "P2RY12", "CX3CR1", "ITGB2", "CSF1R"],
    "vascular": ["VWF", "PECAM1", "CLDN5", "RGS5", "PDGFRB", "COL4A1", "COL4A2"],
    "oligo": ["PLP1", "MBP", "MOG", "CLDN11", "MAG"],
    "neuron": ["SNAP25", "SYT1", "RBFOX3", "STMN2", "GAD1", "SLC17A7"],
}
# each family's own lineage (tumour cells are glial)
OWN_LINEAGE = {"tumour": "glial", "glia": "glial", "myeloid": "myeloid", "vascular": "vascular", "oligo": "oligo",
               "neuron": "neuron"}

# the segmentation comparison (viewer purity table, fair comparison) predates the neuron samples: four lineages,
# five families
PURITY_LINEAGES = {k: v for k, v in LINEAGE_MARKERS.items() if k != "neuron"}
PURITY_OWN = {k: v for k, v in OWN_LINEAGE.items() if k != "neuron"}
