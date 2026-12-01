# fastreseg_run.R INPUT_DIR PERCENT_CORES: FastReseg full pipeline (flag, trim, split, merge) with its defaults, in 3D.
# Reference profiles and cutoffs come from the typed cells' counts and clusters (clust given, refProfiles NULL);
# coordinates in px / slices with the GBM005 voxel size; FOVs kept 1000 um apart by stage_X. Trimmed transcripts are
# dropped (combine_extra FALSE). Writes result.parquet (read_key, cell_new) in INPUT_DIR.
suppressPackageStartupMessages({
  library(FastReseg); library(arrow); library(Matrix)
})
args <- commandArgs(TRUE)
d <- args[1]; pc <- as.numeric(args[2])
cnt <- as.data.frame(read_parquet(file.path(d, "counts.parquet")))
cells <- factor(cnt$cell); genes <- factor(cnt$gene)
counts <- as.matrix(sparseMatrix(i = as.integer(cells), j = as.integer(genes), x = as.numeric(cnt$n),
                                 dims = c(nlevels(cells), nlevels(genes)), dimnames = list(levels(cells), levels(genes))))
cl <- read.csv(file.path(d, "clust.csv"))
clust <- setNames(cl$celltype, cl$cell)[rownames(counts)]
stopifnot(!anyNA(clust))
info <- read.csv(file.path(d, "fileinfo.csv"))
cat(nrow(counts), "cells", ncol(counts), "genes", nrow(info), "FOVs\n"); print(table(clust))
t0 <- Sys.time()
res <- fastReseg_full_pipeline(
  counts = counts, clust = clust, refProfiles = NULL,
  transDF_fileInfo = info, filepath_coln = "file_path", prefix_colns = NULL,
  fovOffset_colns = c("stage_X", "stage_Y"), pixel_size = 0.142, zstep_size = 0.339,
  transID_coln = "read_key", transGene_coln = "target", cellID_coln = "CellId", spatLocs_colns = c("x", "y", "z"),
  invert_y = FALSE, path_to_output = file.path(d, "fastreseg_out"), transDF_export_option = 2,
  save_intermediates = FALSE, return_perCellData = FALSE, combine_extra = FALSE, seed_process = 1,
  percentCores = pc)
cat("pipeline done", format(Sys.time() - t0), "\n")
print(res$cutoffs_list)
out <- do.call(rbind, lapply(res$updated_transDF_list, function(t) {
  id <- if ("read_key" %in% names(t)) "read_key" else "UMI_transID"
  data.frame(read_key = as.character(t[[id]]), cell_new = as.character(t$updated_cellID))
}))
cat(nrow(out), "transcripts kept of", sum(cnt$n), "\n")
write_parquet(out, file.path(d, "result.parquet"))
