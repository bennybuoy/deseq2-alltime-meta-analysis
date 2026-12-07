#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13623953)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13623953
# ---------------------------------------------------------------------------
# Empirical immunity verification for PMC13623953 (Hu et al., Nature Communications 2026)
# DOI: 10.1038/s41467-026-77325-2
#
# Primary-source audit of all 3 transcriptomic datasets cited in the paper:
#   1. GSE166239 (human renal biopsy bulk RNA-seq; raw integer counts on NCBI GEO):
#      18 samples total = Ctrl (n=6), T2DN/DKD (n=6), HN (n=6) [despite Fig 3C caption misstating n=10].
#      Max design cell n = 6 < 7 (minReplicatesForReplace = 7 cannot trigger).
#   2. PRJNA1443278 (newly generated mouse primary PRF adipocyte RNA-seq; verified on ENA):
#      12 bulk RNA-seq runs = CN_1..6 (n=6) vs ADRB3_KO_1..6 (n=6); plus 4 scRNA-seq runs (Seurat v4).
#      Max design cell n = 6 < 7 (minReplicatesForReplace = 7 cannot trigger).
#   3. GSE2508 (cited as obesity cohort):
#      Verified on NCBI GEO as a 2005 Affymetrix HG-U95Av2-E microarray (GPL8300/GPL91-95) of
#      subcutaneous adipocytes with continuous MAS5 intensities (no RNA-seq, 0 SRA runs, 0 raw counts).
#
# This script verifies empirically on GSE166239_Nordbo_et_al_counts.txt that DESeq2 + apeglm
# produces 0 Cook's-replaced samples, 0 replaced genes, and 0 difference between default and fixed runs.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
})

counts_path <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13623953", "GSE166239_Nordbo_et_al_counts.txt")
cnt <- read.table(counts_path, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
cat("GSE166239 raw matrix dim:", nrow(cnt), "x", ncol(cnt), "\n")
cat("Columns:", paste(colnames(cnt), collapse = ", "), "\n")

run_check <- function(mat, grp_vec, ref_lvl, coef_name, label) {
  keep <- rowSums(mat) >= 10
  mat_f <- as.matrix(mat[keep, , drop = FALSE])
  storage.mode(mat_f) <- "integer"
  cd <- data.frame(group = relevel(factor(grp_vec), ref = ref_lvl), row.names = colnames(mat_f))
  dds <- DESeqDataSetFromMatrix(mat_f, cd, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  res_raw <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  tested <- !is.na(res_raw$padj)
  max_delta <- max(abs(res_fix$log2FoldChange[tested] - res_bug$log2FoldChange[tested]), na.rm = TRUE)
  cat(sprintf("[%s] max_cell_n=%d filtered=%d tested=%d replaceCounts=%s n_replaced=%d max|delta|=%.6g\n",
              label, max(table(grp_vec)), nrow(mat_f), sum(tested), as.character(has_rep), n_rep, max_delta))
}

# 1. Pairwise Ctrl (n=6) vs T2DN/DKD (n=6)
run_check(cnt[, 1:12], c(rep("Ctrl", 6), rep("T2DN", 6)), "Ctrl", "group_T2DN_vs_Ctrl", "GSE166239_Ctrl6_vs_T2DN6")

# 2. All 3 groups: Ctrl (n=6) vs T2DN (n=6) vs HN (n=6)
run_check(cnt, c(rep("Ctrl", 6), rep("T2DN", 6), rep("HN", 6)), "Ctrl", "group_T2DN_vs_Ctrl", "GSE166239_3group_6v6v6")
