# Evaluation

## Label families

The labels are grouped into families (`src/segbench/families.py`): tumour (Malig.cand and the tumour states AC_like,
OPC_like, NPC_like, MES_like, ECM_like), normal glia (Astrocytes, OPC), oligodendrocyte (OLG, OLG_like), myeloid (TAM,
Microglia, DC), vascular, neuron, lymphoid / other immune, mixed (the labmate's *-mixed classes), low quality /
unresolved.

## Other-type marker reads

Marker genes per lineage, specific in this panel (ambiguous genes such as CHI3L1, VCAN, CD74, OLIG2 left out):

| lineage | genes |
|---|---|
| glial (own lineage of tumour and normal glia) | PTPRZ1 PTN EGFR SOX2 GFAP AQP4 SLC1A3 GPM6A |
| myeloid | C1QC C1QB CD68 CD163 LYZ MSR1 P2RY12 CX3CR1 ITGB2 CSF1R |
| vascular | VWF PECAM1 CLDN5 RGS5 PDGFRB COL4A1 COL4A2 |
| oligodendrocyte | PLP1 MBP MOG CLDN11 MAG |
| neuron (reassignment only) | SNAP25 SYT1 RBFOX3 STMN2 GAD1 SLC17A7 |

For the cells of a family, pooled: reads of each lineage's marker genes / all reads of those cells. The
**other-type marker share** is the sum over the lineages that are not the family's own. A bigger cell that stays pure
keeps the same shares; a cell that takes in a neighbour's RNA raises the share of the neighbour's lineage. So depth
alone does not change it, unlike the fraction of cells with a read of a gene.

- Segmentation arms (`viewer-purity`): per arm and family (tumour, normal glia, myeloid, vascular, oligodendrocyte;
  >= 30 cells), with the genes on the panel of every arm; the summary per arm pools the non-tumour families.
- Read reassignment (`evaluate`): per base, method and family (>= 20 cells), the same cells before and after;
  summarised over samples as the mean change and the number of samples where it went down (`summarize`), with the
  reads kept = the family's reads after / before.

## Equal depth

The page's dot plots can be shown after every cell is thinned to ~100 reads (binomial, p = 100 / reads of the cell;
cells with < 100 reads left out), then log(CP10k + 1): the share of cells with a read of a gene is then comparable
between arms of different depth. `fair-compare` writes, per arm and family, the marker shares, `det100` = % of cells
with >= 1 read of the lineage after thinning, and `kept` = % of cells with >= 100 reads.

## Cluster dot plots

Per cluster of an arm (or of a base, before / after each reassignment method), for the genes of the labmate's
annotation marker table: mean log(CP10k + 1) and % of cells with a read.
