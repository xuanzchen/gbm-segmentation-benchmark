# celladmix_run.R INPUT_DIR N_CORES: cellAdmix as in its full-data NSCLC tutorial (automated factor annotation).
# KNN neighbourhood vectors (h 20) -> joint NMF (10 factors) on 2000 cells sampled evenly over cell types -> CRF factor
# label per molecule -> cell-bridge test (p 0.1) -> false-positive check -> drop molecules whose factor is foreign to
# their cell's type. Writes result.parquet (mol_id, factor, removed) and celladmix_state.rds in INPUT_DIR.
# The tutorial runs devtools::load_all(), so it also reaches unexported helpers: take get_mol_knn and check_fp from the
# namespace (attaching the whole namespace breaks NMF's byte compiler). NMF and CRF results are kept in INPUT_DIR
# (nmf.rds, crf.rds) and reused on a rerun (~1 h at 8 cores).
suppressPackageStartupMessages({  # the tutorial's attached packages: cellAdmix helpers call some unqualified
  library(cellAdmix); library(arrow); library(dplyr); library(magrittr); library(Matrix); library(data.table)
  library(sccore); library(NMF); library(CRF); library(igraph); library(gtools); library(RANN); library(reshape2)
})
get_mol_knn <- cellAdmix:::get_mol_knn
check_fp <- cellAdmix:::check_fp
args <- commandArgs(TRUE)
d <- args[1]; n.cores <- as.integer(args[2])
set.seed(1)
df <- as.data.frame(read_parquet(file.path(d, "mols.parquet")))
rownames(df) <- df$mol_id   # 2026-11-28: get_adj_pairs looks molecules up by row name (df_sub[mol_ids, "cell"]); without
                            # this every self cell was NA, the bridge test failed silently and nothing was removed
cell_meta <- as.data.frame(read_parquet(file.path(d, "cells.parquet")))
rownames(cell_meta) <- cell_meta$cell
cat(nrow(df), "molecules", nrow(cell_meta), "cells\n"); print(table(cell_meta$celltype))
num_factors <- 10
t0 <- Sys.time()
if (file.exists(file.path(d, "crf.rds"))) {
  res <- readRDS(file.path(d, "nmf.rds")); crf_res <- readRDS(file.path(d, "crf.rds"))
  cat("reusing nmf.rds and crf.rds\n")
} else {
  df_sub <- samp_ct_equal(df, cell_meta, num.cells.samp = 2000)
  res <- run_knn_nmf(df_sub, k = num_factors, h = 20, nmol.dsamp = 10000, n.cores = n.cores)
  saveRDS(res, file.path(d, "nmf.rds"))
  cat("nmf done", format(Sys.time() - t0), "\n")
  crf_res <- run_crf_all(df, res, num.nn = 10, same.label.ratio = 5, normalize.by = "gene", n.cores = n.cores)
  saveRDS(crf_res, file.path(d, "crf.rds"))
  cat("crf done", format(Sys.time() - t0), "\n")
}
knn_res <- get_mol_knn(df, knn_k = 10)
bridge_raw <- run_bridge_test(df, crf_res, cell_meta, knn_res[[1]], knn_res[[2]], ncells.samp = 200, knn.k = 20,
                              n.cores = n.cores)
bridge_res <- extract_bridge_res(bridge_raw, all.ctypes = unique(cell_meta$celltype), n.factors = num_factors,
                                 nmf.type = "joint", p.thresh = .1, adj.pvals = FALSE)
fp_checks <- check_fp(df, cell_meta, crf_res, bridge_res, do_clean = TRUE, knn_k = 100, median_thresh = .1)
cat("annotation done", format(Sys.time() - t0), "\n")
df$factor <- crf_res[, 1]
removed <- paste(df$factor, df$celltype, sep = "_") %in% fp_checks
write_parquet(data.frame(mol_id = df$mol_id, factor = as.integer(df$factor), removed = removed),
              file.path(d, "result.parquet"))
saveRDS(list(nmf = res, bridge = bridge_res, removed_pairs = fp_checks), file.path(d, "celladmix_state.rds"))
cat("removed factor_celltype pairs:", fp_checks, "\n")
cat("molecules removed:", mean(removed), "\n"); print(tapply(removed, df$celltype, mean))
writeLines("rownames fix 2026-11-28", file.path(d, "result_v2.txt"))
