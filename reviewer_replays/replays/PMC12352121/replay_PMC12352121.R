#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12352121)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12352121
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12352121")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC12352121", "summary_PMC12352121.json")

cat("=== Replay PMC12352121 (AJP Endo Metab 2025; GSE293163) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# Load counts
raw_df <- read.delim(gzfile(file.path(data_dir, "GSE293163_PBMC_raw_counts.txt.gz")), check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- raw_df[[1]]
cts <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cts) <- gene_ids
storage.mode(cts) <- "integer"

# Parse GSE293163_gsm.soft
soft_lines <- readLines(file.path(data_dir, "GSE293163_gsm.soft"))
titles <- sub("^!Sample_title = ", "", grep("^!Sample_title = ", soft_lines, value = TRUE))
# Format: "22719X31 01 Pre Young"
parts <- strsplit(trimws(titles), "\\s+")
meta <- data.frame(
  sample = sapply(parts, `[`, 1),
  subject = sapply(parts, `[`, 2),
  time = sapply(parts, `[`, 3),
  age = sapply(parts, `[`, 4),
  stringsAsFactors = FALSE
)
rownames(meta) <- meta$sample
stopifnot(all(colnames(cts) %in% rownames(meta)))
meta <- meta[colnames(cts), , drop = FALSE]
meta$age <- factor(meta$age, levels = c("Young", "Old"))
meta$time <- factor(meta$time, levels = c("Pre", "Post"))
meta$group4 <- factor(paste0(meta$age, "_", meta$time), levels = c("Young_Pre", "Old_Pre", "Young_Post", "Old_Post"))

cat("Total samples:", ncol(cts), "Total genes:", nrow(cts), "\n")
print(table(meta$age, meta$time))

# Check paper filter: "remove 1) genes with zero counts across all samples and 2) genes with fewer than 5 reads in every sample"
# i.e. keep genes with max(count) >= 5 (or >=5 in at least 1 sample) vs >=5 in all samples — check exact match to 19,762!
cat("Filter counts check (paper reports 19,762 genes):\n")
cat("  rowSums > 0:", sum(rowSums(cts) > 0), "\n")
cat("  apply max >= 5 (not <5 in every sample):", sum(apply(cts, 1, max) >= 5), "\n")
cat("  Pre-only max >= 5:", sum(apply(cts[, meta$time == "Pre"], 1, max) >= 5), "\n")
cat("  rowMeans >= 5:", sum(rowMeans(cts) >= 5), "\n")
cat("  rowSums(cts >= 5) == ncol:", sum(rowSums(cts >= 5) == ncol(cts)), "\n")
cat("  rowSums(cts >= 5) >= 7:", sum(rowSums(cts >= 5) >= 7), "\n")
cat("  rowSums(cts >= 5) >= 15:", sum(rowSums(cts >= 5) >= 15), "\n")
cat("  rowSums(cts >= 10) >= 7:", sum(rowSums(cts >= 10) >= 7), "\n")

run_contrast <- function(cts_in, meta_in, design_formula, coef_name, grp_pos, grp_neg, grp_col, label) {
  cat(sprintf("\n--- Arm: %s | coef=%s | n_genes=%d | n_samp=%d ---\n", label, coef_name, nrow(cts_in), ncol(cts_in)))
  dds <- DESeqDataSetFromMatrix(countData = cts_in, colData = meta_in, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", res = res_wald, quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", res = res_wald, quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # limma-voom
  dge <- DGEList(counts = cts_in)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(design_formula, data = meta_in)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  # map coef_name to mm column
  mm_col <- if (coef_name == "age_Old_vs_Young") "ageOld" else if (coef_name == "group4_Old_Pre_vs_Young_Pre") "group4Old_Pre" else colnames(mm)[2]
  voom_lfc <- fit$coefficients[, mm_col]

  # Wilcoxon AUC
  cpm_mat <- cpm(dge)
  idx_pos <- which(meta_in[[grp_col]] == grp_pos)
  idx_neg <- which(meta_in[[grp_col]] == grp_neg)
  calc_auc <- function(g) {
    x <- cpm_mat[g, idx_pos]
    y <- cpm_mat[g, idx_neg]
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
  df$sig01 <- !is.na(df$padj) & df$padj < 0.01
  df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$flip_sig05 <- df$sig05 & df$flip
  df$flip_sig01 <- df$sig01 & df$flip

  flips_sig <- df[df$flip_sig05, , drop = FALSE]
  if (nrow(flips_sig) > 0) {
    flips_sig$wilcox_auc <- sapply(flips_sig$gene, calc_auc)
    flips_sig$voom_agree_fixed <- sign(flips_sig$voom_lfc) == sign(flips_sig$fixed_lfc)
    flips_sig$auc_agree_fixed  <- ifelse(flips_sig$fixed_lfc > 0, flips_sig$wilcox_auc > 0.5, flips_sig$wilcox_auc < 0.5)
    flips_sig <- flips_sig[order(-flips_sig$abs_delta), , drop = FALSE]
  }
  sig_df <- df[df$sig05, , drop = FALSE]

  cat(sprintf("n_tested=%d | n_replaced=%d | n_sig05=%d (up=%d,dn=%d) | n_sig01=%d (up=%d,dn=%d) | flips_all=%d | flips_sig05=%d (sig01=%d) | shift>=1_sig05=%d | max|d|_sig=%.4f\n",
      nrow(df), sum(df$replaced),
      sum(df$sig05), sum(df$sig05 & df$buggy_lfc > 0), sum(df$sig05 & df$buggy_lfc < 0),
      sum(df$sig01), sum(df$sig01 & df$buggy_lfc > 0), sum(df$sig01 & df$buggy_lfc < 0),
      sum(df$flip), nrow(flips_sig), sum(df$flip_sig01),
      sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
      if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0))

  if (nrow(flips_sig) > 0) {
    cat("Top flipped padj<0.05 genes:\n")
    print(head(flips_sig[, c("gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "voom_agree_fixed", "wilcox_auc", "auc_agree_fixed")], 20))
  } else if (sum(df$sig05 & df$abs_delta >= 0.5, na.rm = TRUE) > 0) {
    cat("Top shifted padj<0.05 genes:\n")
    sh <- sig_df[order(-sig_df$abs_delta), ]
    print(head(sh[, c("gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "replaced", "voom_lfc")], 10))
  }

  list(
    arm = label,
    n_samples = ncol(cts_in),
    n_tested = nrow(df),
    n_replaced = sum(df$replaced),
    n_sig05 = sum(df$sig05),
    n_sig05_up = sum(df$sig05 & df$buggy_lfc > 0),
    n_sig05_dn = sum(df$sig05 & df$buggy_lfc < 0),
    n_sig01 = sum(df$sig01),
    n_sig01_up = sum(df$sig01 & df$buggy_lfc > 0),
    n_sig01_dn = sum(df$sig01 & df$buggy_lfc < 0),
    n_flips_all = sum(df$flip),
    n_flips_sig05 = nrow(flips_sig),
    n_flips_sig01 = sum(df$flip_sig01),
    n_shift1_sig05 = sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig05 = if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
    voom_agree_n = if (nrow(flips_sig) > 0) sum(flips_sig$voom_agree_fixed, na.rm = TRUE) else 0,
    auc_agree_n  = if (nrow(flips_sig) > 0) sum(flips_sig$auc_agree_fixed, na.rm = TRUE) else 0,
    flipped_sig05_genes = head(flips_sig, 30)
  )
}

# Primary: Baseline Pre-exercise Old (n=8) vs Young (n=7) with exact paper filter (remove zero & <5 in every sample -> max >= 5)
pre_idx <- which(meta$time == "Pre")
cts_pre <- cts[, pre_idx]
meta_pre <- meta[pre_idx, ]
keep_pre_max5 <- apply(cts_pre, 1, max) >= 5
keep_all_max5 <- apply(cts, 1, max) >= 5

arm_pre_max5 <- run_contrast(cts_pre[keep_pre_max5, ], meta_pre, ~ age, "age_Old_vs_Young", "Old", "Young", "age", "primary_pre_max5")
arm_pre_allmax5 <- run_contrast(cts_pre[keep_all_max5, ], meta_pre, ~ age, "age_Old_vs_Young", "Old", "Young", "age", "sens_pre_allmax5")
arm_4grp_max5 <- run_contrast(cts[keep_all_max5, ], meta, ~ group4, "group4_Old_Pre_vs_Young_Pre", "Old_Pre", "Young_Pre", "group4", "sens_4grp_OldPre_vs_YoungPre")

# Also check Post-exercise Old (n=8) vs Young (n=7)
post_idx <- which(meta$time == "Post")
cts_post <- cts[, post_idx]
meta_post <- meta[post_idx, ]
arm_post_max5 <- run_contrast(cts_post[apply(cts_post, 1, max) >= 5, ], meta_post, ~ age, "age_Old_vs_Young", "Old", "Young", "age", "sens_post_max5")

out <- list(
  pmcid = "PMC12352121",
  accession = "GSE293163",
  arms = list(
    primary_pre_max5 = arm_pre_max5,
    sens_pre_allmax5 = arm_pre_allmax5,
    sens_4grp_OldPre_vs_YoungPre = arm_4grp_max5,
    sens_post_max5 = arm_post_max5
  )
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved:", out_json, "\n")
