#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13801073)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13801073
# ---------------------------------------------------------------------------
# Standalone replay script for PMC13801073
# Cells (2026-11-16), DOI: 10.3390/cells15222092
# "Urinary microRNA Profiles Distinguishing Prostate Cancer from Benign Prostatic Hyperplasia:
#  An Exploratory Two-Cohort Small-RNA Sequencing Study"
#
# Reproduces exact author scripts 06_deseq2_lab_prefilter.R & 30_deseq2_without_antisense.R
# on expanded_n25 (13 PCa vs 12 BPH) deposited rawCounts (GSE350283) and strand-aware forward counts.
# Design: ~ group (levels = c("BPH", "PCa")), contrast PCa vs BPH
# Prefilter: rowSums(counts >= 10) >= 12 (smallest group size)
# Shrinkage: lfcShrink(dds, coef = "group_PCa_vs_BPH", type = "apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13801073")
out_json <- file.path(data_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_matrix <- function(count_path, label, pub_apeglm_path = NULL) {
  cat("\n============================================================\n")
  cat("Matrix:", label, "| Path:", count_path, "\n")
  counts <- as.matrix(read.delim(count_path, row.names = 1, check.names = FALSE))
  storage.mode(counts) <- "integer"
  group <- factor(ifelse(grepl("^PCa", colnames(counts)), "PCa", "BPH"), levels = c("BPH", "PCa"))
  smallest <- min(table(group))
  keep <- rowSums(counts >= 10) >= smallest
  counts_f <- counts[keep, , drop = FALSE]
  cd <- data.frame(group = group, row.names = colnames(counts_f))

  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = cd, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "group_PCa_vs_BPH"
  res_mle <- results(dds, contrast = c("group", "PCa", "BPH"), alpha = 0.05)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom
  mm <- model.matrix(~ group, data = cd)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "groupPCa", number = Inf, sort.by = "none")

  norm_counts <- counts(dds, normalized = TRUE)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- cd$group == "PCa"
  ctrl_mask <- cd$group == "BPH"
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    is_replaced = replaced_flag,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    })
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
  all_rep <- add_details(df[df$is_replaced, ][order(-df$abs_delta[df$is_replaced]), ])

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- nrow(sig_flips)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_input=%d | n_tested=%d | replaceable=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              nrow(counts_f), n_tested, sum(dds$replaceable), n_replaced, n_total_flips,
              n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  if (nrow(all_rep) > 0) {
    cat("--- ALL REPLACED miRNAs ---\n")
    print(head(all_rep[, c("gene", "mle_lfc", "buggy_lfc", "fixed_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "sign_flip", "n_samples_replaced")], 20))
  }

  list(
    label = label,
    n_samples = ncol(counts_f),
    n_pca = sum(case_mask),
    n_bph = sum(ctrl_mask),
    replaceable_samples = sum(dds$replaceable),
    n_genes_input = nrow(counts_f),
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    voom_agree = sprintf("%d/%d", sum(sig_flips$voom_agrees_fixed), nrow(sig_flips)),
    wilcox_agree = sprintf("%d/%d", sum(sig_flips$auc_agrees_fixed), nrow(sig_flips)),
    sig_flips = sig_flips,
    top_replaced = head(all_rep, 20)
  )
}

res_all <- list(
  deposited_expanded_n25 = run_matrix(
    file.path(data_dir, "GSE350283_rawCounts_expanded_n25.tsv.gz"),
    "deposited_expanded_n25"
  ),
  forward_expanded_n25 = run_matrix(
    file.path(data_dir, "supp_inner/Supplementary_Code/strand/counts_forward_expanded_n25.tsv"),
    "forward_expanded_n25"
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(res_all, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote", out_json, "\n")
