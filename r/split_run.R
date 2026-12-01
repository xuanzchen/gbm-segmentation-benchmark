# split_run.R DIR N_CORES REF_DIR (rsplit environment): RCTD (spacexr) doublet mode with the Core GBmap level-3 reference,
# then SPLIT purification, with the settings of SPLIT's Xenium tutorial (vignettes/Run_RCTD_and_SPLIT_on_Xenium.Rmd):
# Reference(min_UMI = 10, require_int), create.RCTD(UMI_min = 10, counts_MIN = 10, UMI_min_sigma = 100, class_df),
# run.RCTD(doublet_mode = "doublet"), run_post_process_RCTD, purify(DO_purify_singlets = TRUE,
# DO_remove_residual_contamination = TRUE). CELL_MIN_INSTANCE 20 (tutorial 25) so the 22 GBmap neurons stay a type.
# class_df = GBmap annotation_level_2 of each level-3 type. Inputs from `segbench split-input` (DIR/input); writes
# DIR/purified_counts.mtx (genes x cells), purified_genes.txt, purified_cells.txt, cell_meta.csv, rctd.rds.
suppressPackageStartupMessages({ library(spacexr); library(SPLIT); library(Matrix) })
args <- commandArgs(TRUE); d <- args[1]; nc <- as.integer(args[2])
ref_d <- args[3]   # the RCTD reference (segbench/reassign/reference.py)
rc <- as(readMM(file.path(ref_d, "counts.mtx")), "CsparseMatrix")
rownames(rc) <- readLines(file.path(ref_d, "genes.txt"))
rm_ <- read.csv(file.path(ref_d, "cells.csv")); colnames(rc) <- rm_$cell
rm_$cell_type <- gsub("/", "_", rm_$cell_type)   # RCTD refuses "/" in type names (GBmap "CD4/CD8")
sc <- as(readMM(file.path(d, "input", "counts.mtx")), "CsparseMatrix")
rownames(sc) <- readLines(file.path(d, "input", "genes.txt"))
cm <- read.csv(file.path(d, "input", "cells.csv")); colnames(sc) <- cm$cell
common <- intersect(rownames(sc), rownames(rc))
cat(ncol(sc), "cells,", length(common), "genes shared with the reference\n")
ref <- Reference(rc[common, ], cell_types = setNames(factor(rm_$cell_type), rm_$cell), nUMI = setNames(colSums(rc[common, ]), rm_$cell),
                 min_UMI = 10, require_int = TRUE)
coords <- data.frame(x = cm$x, y = cm$y, row.names = cm$cell)
puck <- SpatialRNA(coords = coords, counts = sc[common, ], require_int = TRUE)
cls <- read.csv(file.path(ref_d, "class_df.csv")); cls$cell_type <- gsub("/", "_", cls$cell_type)
class_df <- data.frame(class = cls$class, row.names = cls$cell_type)
t0 <- Sys.time()
if (file.exists(file.path(d, "rctd.rds"))) {   # resume: RCTD already done (it is the slow part)
  rctd <- readRDS(file.path(d, "rctd.rds")); cat("reusing rctd.rds\n")
} else {
rctd <- create.RCTD(puck, ref, UMI_min = 10, counts_MIN = 10, UMI_min_sigma = 100, max_cores = nc, CELL_MIN_INSTANCE = 20,
                    class_df = class_df)
rctd <- run.RCTD(rctd, doublet_mode = "doublet")
cat("RCTD done", format(Sys.time() - t0), "\n")
saveRDS(rctd, file.path(d, "rctd.rds"))
}
rctd <- SPLIT::run_post_process_RCTD(rctd)
res <- SPLIT::purify(counts = sc[common, ], rctd = rctd, DO_purify_singlets = TRUE, DO_remove_residual_contamination = TRUE)
pc <- res$purified_counts
writeMM(as(pc, "CsparseMatrix"), file.path(d, "purified_counts.mtx"))
writeLines(rownames(pc), file.path(d, "purified_genes.txt")); writeLines(colnames(pc), file.path(d, "purified_cells.txt"))
write.csv(res$cell_meta, file.path(d, "cell_meta.csv"))
cat("SPLIT done", format(Sys.time() - t0), ":", ncol(pc), "cells, purified", sum(pc), "of", sum(sc[common, colnames(pc)]), "counts\n")
print(table(rctd@results$results_df$spot_class))
