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

Per cluster of an arm (or of a base, after each reassignment method), for the genes of the labmate's annotation
marker table: mean log(CP10k + 1) and % of cells with a read.

## Per-cluster change after reassignment

`evaluate` also writes `reassign/pool.json`: per cluster of the base (its clusters from the labmate's pipeline), the
cells, all reads, the reads of each lineage's marker genes (the table above) and the reads of each gene of the
annotation marker table, for the base and after each method. Sums add up, so clusters can be pooled into labels over
samples before a share is taken. Where a method returns only some of the cells (resolVI: cells with >= 10 genes;
SPLIT: >= 10 reads), the sums before are also taken over those cells: before and after are always the same cells.

The reassignment page shows them per cluster of a sample, or per label pooled over the samples where the method ran:

- lineage view: each lineage's marker share (its marker reads / all reads of the row's cells), after minus before in
  percentage points, with the row's own lineage outlined; the other-type share; the reads kept (after / before over
  all the row's cells);
- gene view: each marker gene's reads per 10,000 reads of the row, after / before as a fold change; genes with fewer
  than 5 reads before are not drawn, genes with no read left are marked as emptied;
- the dot plot after reassignment (mean log(CP10k + 1) and % of cells with a read, from `eval.json`), for reference.

A share stays when a cell gains or loses reads evenly, and drops only when the reads of another type are taken out.
The % of cells with a read in the dot plot also moves with depth, which some methods change a lot (SPLIT keeps about
half of the reads).
