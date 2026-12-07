#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11607634)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11607634
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11607634")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11607634", "summary_PMC11607634.json")

cat("=== Replay PMC11607634 (FASEB J 2024; GSE225110 RiboTag-seq) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

meta <- read.delim(file.path(data_dir, "metadata_ip.tsv"), stringsAsFactors = FALSE)
rownames(meta) <- meta$gsm
raw_df <- read.delim(gzfile(file.path(data_dir, "counts_ip_rounded.tsv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
cts <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cts) <- raw_df[[1]]
storage.mode(cts) <- "integer"
stopifnot(all(colnames(cts) == rownames(meta)))

cat("Loaded IP matrix:", nrow(cts), "genes x", ncol(cts), "samples\n")
print(table(meta$cell_type, paste(meta$treatment, meta$time)))

run_contrast <- function(cell_type_sel, cond_a_tr, cond_a_tm, cond_b_tr, cond_b_tm, label) {
  idx_a <- which(meta$cell_type == cell_type_sel & meta$treatment == cond_a_tr & meta$time == cond_a_tm)
  idx_b <- which(meta$cell_type == cell_type_sel & meta$treatment == cond_b_tr & meta$time == cond_b_tm)
  idx <- c(idx_a, idx_b)
  m_sub <- meta[idx, , drop = FALSE]
  m_sub$cond <- factor(c(rep("ref", length(idx_a)), rep("test", length(idx_b))), levels = c("ref", "test"))
  c_sub <- cts[, idx, drop = FALSE]
  # Keep expressed genes (rowSums >= 10, standard DESeq2 prefilter)
  keep <- rowSums(c_sub) >= 10
  c_sub <- c_sub[keep, , drop = FALSE]

  cat(sprintf("\n--- %s (%s: %s_%s [n=%d] vs %s_%s [n=%d], %d genes) ---\n",
      label, cell_type_sel, cond_b_tr, cond_b_tm, length(idx_b), cond_a_tr, cond_a_tm, length(idx_a), nrow(c_sub)))

  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = m_sub, design = ~ cond)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = "cond_test_vs_ref")
  res_buggy <- lfcShrink(dds, coef = "cond_test_vs_ref", type = "apeglm", res = res_wald, quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = "cond_test_vs_ref", type = "apeglm", res = res_wald, quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # limma-voom
  dge <- DGEList(counts = c_sub)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ cond, data = m_sub)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "condtest"]

  # Wilcoxon AUC
  cpm_mat <- cpm(dge)
  i_test <- which(m_sub$cond == "test")
  i_ref  <- which(m_sub$cond == "ref")
  calc_auc <- function(g) {
    x <- cpm_mat[g, i_test]
    y <- cpm_mat[g, i_ref]
    r <- rank(c(x, y))
    (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
  }

  df <- data.frame(
    gene = rownames(res_wald),
    baseMean = res_wald$baseMean,
    wald_lfc = res_wald$log2FoldChange,
    wald_stat = res_wald$stat,
    pvalue = res_wald$pvalue,
    padj = res_wald$padj,
    buggy_lfc = res_buggy$log2FoldChange,
    fixed_lfc = res_fixed$log2FoldChange,
    replaced = replaced_flag,
    voom_lfc = voom_lfc[rownames(res_wald)],
    stringsAsFactors = FALSE
  )
  df$delta <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$sig05_fc15 <- df$sig05 & !is.na(df$buggy_lfc) & abs(df$buggy_lfc) >= log2(1.5)
  df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$flip_sig05 <- df$sig05 & df$flip

  flips_sig <- df[df$flip_sig05, , drop = FALSE]
  if (nrow(flips_sig) > 0) {
    flips_sig$wilcox_auc <- sapply(flips_sig$gene, calc_auc)
    flips_sig$voom_agree_fixed <- sign(flips_sig$voom_lfc) == sign(flips_sig$fixed_lfc)
    flips_sig$auc_agree_fixed  <- ifelse(flips_sig$fixed_lfc > 0, flips_sig$wilcox_auc > 0.5, flips_sig$wilcox_auc < 0.5)
    flips_sig <- flips_sig[order(-flips_sig$abs_delta), , drop = FALSE]
  }
  sig_df <- df[df$sig05, , drop = FALSE]

  cat(sprintf("n_tested=%d | n_replaced=%d | n_sig05=%d | flips_all=%d | flips_sig05=%d | shift>=1_sig05=%d | max|d|_sig=%.4f | voom=%d/%d | auc=%d/%d\n",
      nrow(df), sum(df$replaced), sum(df$sig05), sum(df$flip), nrow(flips_sig),
      sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
      if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
      if (nrow(flips_sig) > 0) sum(flips_sig$voom_agree_fixed, na.rm = TRUE) else 0, nrow(flips_sig),
      if (nrow(flips_sig) > 0) sum(flips_sig$auc_agree_fixed, na.rm = TRUE) else 0, nrow(flips_sig)))

  if (nrow(flips_sig) > 0) {
    print(head(flips_sig[, c("gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "voom_agree_fixed", "wilcox_auc", "auc_agree_fixed")], 12))
  }

  list(
    arm = label,
    cell_type = cell_type_sel,
    n_ref = length(idx_a),
    n_test = length(idx_b),
    n_replaceable = length(idx_a) + length(idx_b),
    n_tested = nrow(df),
    n_replaced = sum(df$replaced),
    n_sig05 = sum(df$sig05),
    n_sig05_fc15_buggy = sum(df$sig05_fc15),
    n_flips_all = sum(df$flip),
    n_flips_sig05 = nrow(flips_sig),
    n_shift1_sig05 = sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig05 = if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
    voom_agree_n = if (nrow(flips_sig) > 0) sum(flips_sig$voom_agree_fixed, na.rm = TRUE) else 0,
    auc_agree_n  = if (nrow(flips_sig) > 0) sum(flips_sig$auc_agree_fixed, na.rm = TRUE) else 0,
    top_flips = head(flips_sig, 20)
  )
}

arms <- list(
  astro_4h_vs_sham = run_contrast("Astrocyte", "Sham", "4 hours", "Stroke", "4 hours", "astro_4h_vs_sham"),
  astro_3d_vs_sham = run_contrast("Astrocyte", "Sham", "3 days", "Stroke", "3 days", "astro_3d_vs_sham"),
  micro_4h_vs_sham = run_contrast("Microglia", "Sham", "4 hours", "Stroke", "4 hours", "micro_4h_vs_sham"),
  micro_3d_vs_sham = run_contrast("Microglia", "Sham", "3 days", "Stroke", "3 days", "micro_3d_vs_sham")
)

out <- list(
  pmcid = "PMC11607634",
  accession = "GSE225110",
  note = "Skipped 2 truncated GEO files (GSM7039584, GSM7039618 in Microglia Stroke 3d -> n=10 vs 12); all 8 cells have n=9..20 >= 7.",
  arms = arms
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved:", out_json, "\n")
