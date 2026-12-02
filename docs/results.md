# Results (November 2026)

Ten samples: GBM002, GBM003, GBM005, GBM006, GBM007, GBM009 (tumour, plates p1–p3), GBM010 and GBM016 (normal tissue,
plate p4), GBM019 and GBM024 (tumour with neurons, plates p5 / p6). Labels: the labmate's atlas_manual_v02 labels for
the original R40 result, hand labels of every cluster for the other arms (`labels/manual_v02/`). Metrics:
[evaluation.md](evaluation.md).

## Segmentation arms

Other-type marker reads of the non-tumour cells (normal glia, myeloid, vascular, oligodendrocyte pooled; % of their
reads), then median reads per cell and cells after the labmate's QC. Lowest share per sample in bold.

| sample | original R40 | linsize | ComSeg | TissueNet + 4 µm | cpsam v2 + 4 µm |
|---|---|---|---|---|---|
| GBM002 | 0.75 · 720 · 78,400 | 0.68 · 553 · 100,066 | **0.53** · 459 · 103,702 | 0.59 · 469 · 114,989 | 0.58 · 460 · 115,195 |
| GBM003 | 0.48 · 351 · 65,099 | 0.48 · 272 · 82,451 | **0.42** · 245 · 90,337 | 0.49 · 203 · 102,242 | 0.47 · 199 · 102,353 |
| GBM005 | 9.44 · 385 · 69,900 | 9.23 · 295 · 88,835 | **7.94** · 255 · 99,517 | 8.76 · 220 · 110,098 | 8.51 · 201 · 115,620 |
| GBM006 | 2.76 · 596 · 49,770 | 2.69 · 433 · 68,418 | **2.08** · 420 · 65,642 | 2.53 · 390 · 71,824 | 2.50 · 400 · 69,110 |
| GBM007 | 1.70 · 811 · 54,563 | 1.62 · 606 · 71,781 | **1.36** · 526 · 71,507 | 1.57 · 512 · 82,651 | 1.54 · 499 · 81,409 |
| GBM009 | 3.34 · 560 · 72,166 | 3.23 · 391 · 105,064 | **2.69** · 319 · 119,664 | 3.02 · 288 · 126,873 | 2.96 · 262 · 130,976 |
| GBM010 | 4.64 · 641 · 13,399 | 4.54 · 620 · 13,098 | 3.55 · 417 · 14,116 | 3.63 · 447 · 14,816 | **3.40** · 415 · 14,868 |
| GBM016 | 4.43 · 763 · 10,536 | 4.40 · 692 · 11,088 | **3.39** · 449 · 11,721 | 3.96 · 503 · 13,266 | 3.69 · 504 · 11,754 |
| GBM019 | 8.25 · 718 · 28,769 | 8.57 · 560 · 35,115 | **7.32** · 429 · 37,918 | 7.60 · 407 · 44,144 | 7.35 · 398 · 43,203 |
| GBM024 | 11.03 · 539 · 42,942 | 9.80 · 389 · 57,039 | 8.73 · 312 · 65,380 | 9.22 · 313 · 66,444 | **8.72** · 281 · 70,949 |

Every arm finds more cells than the original R40 result except linsize on GBM010, with fewer reads per cell. The
comparison page shows the same per family, as cluster dot plots of the labmate's marker genes (also after thinning
every cell to 100 reads), and as tissue maps.

## Read reassignment

Change of the other-type marker share against the base segmentation (percentage points, mean over samples; negative =
cleaner) per cell family, and the reads kept (mean over samples; range over the families). cellAdmix was run on 7 samples (not GBM009, GBM019,
GBM024: about 85–90% of the compute for little change); normal glia exists only in GBM010 / GBM016 and neurons only in
GBM019 / GBM024.

Base ComSeg:

| method | tumour | myeloid | vascular | oligodendrocyte | normal glia | neuron | reads kept |
|---|---|---|---|---|---|---|---|
| FastReseg | −0.01 | −0.01 | −0.04 | −0.00 | −0.01 | −0.02 | 98.8–99.8% |
| cellAdmix | −0.06 | −0.08 | −0.11 | −0.12 | −0.00 | – | 98.4–99.8% |
| resolVI | −0.03 | +0.62 | −0.00 | +0.48 | +0.78 | −0.03 | 99.7–99.8% |
| SPLIT | −0.27 | −0.70 | −0.65 | +0.02 | −0.66 | +0.71 | 46.4–63.4% |
| MisTIC | −0.11 | −0.66 | −0.54 | −0.71 | −1.15 | −2.04 | 94.7–99.1% |

Base R40:

| method | tumour | myeloid | vascular | oligodendrocyte | normal glia | neuron | reads kept |
|---|---|---|---|---|---|---|---|
| FastReseg | −0.01 | −0.01 | −0.04 | −0.01 | −0.00 | −0.00 | 99.5–100.0% |
| cellAdmix | −0.06 | −0.11 | −0.05 | −0.01 | +0.00 | – | 98.2–99.9% |
| resolVI | −0.02 | +1.16 | +0.47 | +0.95 | +1.19 | +0.52 | 99.8–99.9% |
| SPLIT | −0.29 | +0.45 | −0.56 | +0.51 | −1.19 | +2.21 | 44.0–61.2% |
| MisTIC | −0.13 | −0.29 | −0.75 | −0.95 | −1.31 | −2.59 | 93.9–98.9% |

Base levels (no reassignment), other-type share in %: ComSeg tumour 0.82, myeloid 4.75, vascular 3.65,
oligodendrocyte 4.77, normal glia 3.37, neuron 7.16; R40 0.87, 5.94, 4.74, 5.67, 4.17, 9.29. Per sample: the
reassignment page, and `summary/reassign_long.csv` from `segbench summarize`.

Per cluster (`reassign/pool.json`, the lineage and gene views of the page), pooled by label over the samples: MisTIC
lowers the other-type share in 12 of the 16 cell-type labels on both bases (ComSeg: neurons −2.13 points, astrocytes
−1.29, microglia −1.06, OLG −0.84, TAM −0.48, vascular −0.40). The exception that stands out is OLG_like, which gets
dirtier (ComSeg +3.12: 1,751 cells, all from GBM010; R40 +1.41: GBM010 and GBM016). SPLIT's family means hide changes
of opposite sign within one sample: in GBM005 (ComSeg) the glial marker share of the TAM cluster c5 (7,000 cells)
rises by 3.19 points, while the other-type share of the TAM cluster c7 (6,307 cells) drops by 2.99.

Open points:

- SPLIT keeps only the genes of its Core GBmap reference (2,608 of the panel): MOG is missing, so no MOG read is left
  in any sample. Of the B cell, plasma cell, mast cell and dendritic cell markers it keeps under 10% of the reads in
  6 to 10 of the 10 samples, depending on the gene (XBP1 aside: about 60%), and on GBM002 / GBM003 also of VCAN,
  STMN2, PDGFRA and SOX10 (0–4% left, against 11–80% in the other samples). Why was not checked.
- MisTIC is seeded (a rerun gives the same result), but about one block in 15 hangs at random and must be rerun.
