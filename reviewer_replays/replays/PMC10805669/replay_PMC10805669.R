#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10805669)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10805669
# ---------------------------------------------------------------------------
# Standalone replay script for PMC10805669
# Winek et al., Molecular Metabolism (2023-12-22), DOI: 10.1016/j.molmet.2023.101856
# "Lysine tRNA fragments and miR-194-5p co-regulate hepatic steatosis via beta-Klotho and perilipin 2"
#
# Data: GEO GSE248319 (liver small RNA-seq: miRs & tRFs; raw integer count tables)
#   - 24 DIO/RCD mouse liver samples: AM132 (n=8), AM608/Ctrl (n=8), RCD (n=8)
#   - Exact outlier exclusions stated in Methods:
#       * miR analysis: RCD.3 excluded -> AM132 n=8, AM608 n=8, RCD n=7 (23 samples; ALL cells >= 7)
#       * tRF analysis: AM132.8 excluded -> AM132 n=7, AM608 n=8, RCD n=8 (23 samples; ALL cells >= 7)
# Design: ~ group (purely categorical 3-group model; primary contrast AM132 vs AM608 [Ctrl], plus AM608 vs RCD & AM132 vs RCD)
# Shrinkage: lfcShrink(..., type = "apeglm") as explicitly stated in Methods.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10805669")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_contrast_audit <- function(dds, dds_rep, coef_name, case_grp, ctrl_grp, label) {
  cat("\n------------------------------------------------------------\n")
  cat("Audit:", label, "| coef:", coef_name, "\n")

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom comparator
  cd <- as.data.frame(colData(dds))
  mm <- model.matrix(~ group, data = cd)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_coef <- paste0("group", case_grp)
  voom_tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")

  norm_c <- counts(dds, normalized = TRUE)
  raw_c  <- counts(dds, replaced = FALSE)
  rep_c  <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- cd$group == case_grp
  ctrl_mask <- cd$group == ctrl_grp

  df <- data.frame(
    feature = rownames(dds),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    is_replaced = !is.na(mcols(dds)$replace) & mcols(dds)$replace,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  n_genes_input <- nrow(df)
  n_genes_tested <- sum(!is.na(df$padj))
  n_sig05 <- sum(df$sig05)
  n_up_bug <- sum(df$sig05 & df$buggy_lfc > 0, na.rm = TRUE)
  n_dn_bug <- sum(df$sig05 & df$buggy_lfc < 0, na.rm = TRUE)
  n_up_fix <- sum(df$sig05 & df$fixed_lfc > 0, na.rm = TRUE)
  n_dn_fix <- sum(df$sig05 & df$fixed_lfc < 0, na.rm = TRUE)
  n_replaceable_samples <- sum(dds$replaceable)
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_input=%d | n_tested=%d | n_sig05=%d (bug up=%d/dn=%d, fix up=%d/dn=%d) | replaceable=%d | n_replaced=%d\n",
              n_genes_input, n_genes_tested, n_sig05, n_up_bug, n_dn_bug, n_up_fix, n_dn_fix, n_replaceable_samples, n_replaced))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  sig_flip_df <- df[df$sign_flip & df$sig05, , drop = FALSE]
  sig_flip_df <- sig_flip_df[order(sig_flip_df$padj), , drop = FALSE]

  voom_fix <- NA_integer_; voom_bug <- NA_integer_
  wilcox_fix <- NA_integer_; wilcox_bug <- NA_integer_; wilcox_ties <- NA_integer_
  flip_records <- list()

  if (nrow(sig_flip_df) > 0) {
    sig_flip_df$wilcox_auc <- sapply(sig_flip_df$feature, function(g) {
      calc_wilcox_auc(norm_c[g, case_mask], norm_c[g, ctrl_mask])
    })
    sig_flip_df$wilcox_dir <- ifelse(sig_flip_df$wilcox_auc > 0.5, 1, ifelse(sig_flip_df$wilcox_auc < 0.5, -1, 0))
    sig_flip_df$voom_agrees_with <- ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$fixed_lfc), "fixed",
                                    ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))
    sig_flip_df$wilcox_agrees_with <- ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$fixed_lfc), "fixed",
                                      ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))
    sig_flip_df$n_outlier_samples <- sapply(sig_flip_df$feature, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sig_flip_df$max_raw_outlier <- sapply(sig_flip_df$feature, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else max(raw_c[g, w])
    })
    sig_flip_df$replaced_val_at_max <- sapply(sig_flip_df$feature, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else round(rep_c[g, w[which.max(raw_c[g, w])]], 1)
    })

    voom_fix <- sum(sig_flip_df$voom_agrees_with == "fixed")
    voom_bug <- sum(sig_flip_df$voom_agrees_with == "buggy")
    wilcox_fix <- sum(sig_flip_df$wilcox_agrees_with == "fixed")
    wilcox_bug <- sum(sig_flip_df$wilcox_agrees_with == "buggy")
    wilcox_ties <- sum(sig_flip_df$wilcox_agrees_with == "tie")

    cat(sprintf("Comparator on %d sig05 flips: voom FIXED %d/%d (bug %d) | Wilcox AUC FIXED %d/%d (bug %d, tie %d)\n",
                nrow(sig_flip_df), voom_fix, nrow(sig_flip_df), voom_bug, wilcox_fix, nrow(sig_flip_df), wilcox_bug, wilcox_ties))
    print(sig_flip_df[, c("feature", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "max_raw_outlier", "replaced_val_at_max")])
    flip_records <- lapply(seq_len(min(nrow(sig_flip_df), 50)), function(i) as.list(sig_flip_df[i, ]))
  }

  # Also check top sig shifts (|delta| >= 0.5) even if no sign flip
  top_shifts_df <- df[df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 0.5, , drop = FALSE]
  top_shifts_df <- top_shifts_df[order(-top_shifts_df$abs_delta), , drop = FALSE]
  if (nrow(top_shifts_df) > 0) {
    cat("Top sig05 |delta| >= 0.5 shifts:\n")
    print(head(top_shifts_df[, c("feature", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc")], 10))
  }

  # Check miR-194-5p if present
  mir194 <- NULL
  if ("mmu-miR-194-5p" %in% df$feature) {
    mir194 <- as.list(df[df$feature == "mmu-miR-194-5p", ])
    cat("Published key gene mmu-miR-194-5p: buggy=", mir194$buggy_lfc, "fixed=", mir194$fixed_lfc, "padj=", mir194$padj, "replaced=", mir194$is_replaced, "\n")
  }

  list(
    label = label,
    coef = coef_name,
    n_genes_input = n_genes_input,
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
    n_up_buggy = n_up_bug,
    n_dn_buggy = n_dn_bug,
    n_up_fixed = n_up_fix,
    n_dn_fixed = n_dn_fix,
    n_replaceable_samples = n_replaceable_samples,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agrees_with_fixed = voom_fix,
    voom_agrees_with_buggy = voom_bug,
    wilcox_agrees_with_fixed = wilcox_fix,
    wilcox_agrees_with_buggy = wilcox_bug,
    wilcox_ties = wilcox_ties,
    sig_flips = flip_records,
    top_sig_shifts = lapply(seq_len(min(nrow(top_shifts_df), 15)), function(i) as.list(top_shifts_df[i, ])),
    mir194_check = mir194
  )
}

# === 1. LIVER miRNAs (exclude RCD_3 per Methods) ===
cat("================ LIVER miRNAs (GSE248319) ================\n")
mir_df <- read.csv(file.path(data_dir, "GSE248319_raw_counts_liver_miR.csv.gz"), row.names = 1, check.names = FALSE)
mir_mat <- as.matrix(mir_df)
storage.mode(mir_mat) <- "integer"
mir_grp <- ifelse(grepl("AM132", colnames(mir_mat)), "AM132",
           ifelse(grepl("AM608", colnames(mir_mat)), "Ctrl", "RCD"))
keep_mir_samp <- !grepl("RCD_3", colnames(mir_mat))
mir_mat <- mir_mat[rowSums(mir_mat[, keep_mir_samp]) > 0, keep_mir_samp, drop = FALSE]
mir_cd <- data.frame(group = factor(mir_grp[keep_mir_samp], levels = c("Ctrl", "AM132", "RCD")),
                     row.names = colnames(mir_mat))
print(table(mir_cd$group))

dds_mir <- DESeq(DESeqDataSetFromMatrix(mir_mat, mir_cd, ~ group), quiet = TRUE)
dds_mir_rep <- dds_mir
if ("replaceCounts" %in% assayNames(dds_mir_rep)) counts(dds_mir_rep) <- counts(dds_mir, replaced = TRUE)

res_mir_am132_vs_ctrl <- run_contrast_audit(dds_mir, dds_mir_rep, "group_AM132_vs_Ctrl", "AM132", "Ctrl", "liver_miR_AM132_vs_Ctrl")
res_mir_rcd_vs_ctrl   <- run_contrast_audit(dds_mir, dds_mir_rep, "group_RCD_vs_Ctrl", "RCD", "Ctrl", "liver_miR_RCD_vs_Ctrl")

# === 2. LIVER tRFs (exclude AM132-8 per Methods) ===
cat("\n================ LIVER tRFs (GSE248319) ================\n")
trf_df <- read.csv(file.path(data_dir, "GSE248319_raw_counts_liver_tRFs.csv.gz"), row.names = 1, check.names = FALSE)
trf_mat <- as.matrix(trf_df)
storage.mode(trf_mat) <- "integer"
trf_grp <- ifelse(grepl("AM132", colnames(trf_mat)), "AM132",
           ifelse(grepl("AM608", colnames(trf_mat)), "Ctrl", "RCD"))
keep_trf_samp <- !grepl("AM132-8", colnames(trf_mat))
trf_mat <- trf_mat[rowSums(trf_mat[, keep_trf_samp]) > 0, keep_trf_samp, drop = FALSE]
trf_cd <- data.frame(group = factor(trf_grp[keep_trf_samp], levels = c("Ctrl", "AM132", "RCD")),
                     row.names = colnames(trf_mat))
print(table(trf_cd$group))

dds_trf <- DESeq(DESeqDataSetFromMatrix(trf_mat, trf_cd, ~ group), quiet = TRUE)
dds_trf_rep <- dds_trf
if ("replaceCounts" %in% assayNames(dds_trf_rep)) counts(dds_trf_rep) <- counts(dds_trf, replaced = TRUE)

res_trf_am132_vs_ctrl <- run_contrast_audit(dds_trf, dds_trf_rep, "group_AM132_vs_Ctrl", "AM132", "Ctrl", "liver_tRF_AM132_vs_Ctrl")
res_trf_rcd_vs_ctrl   <- run_contrast_audit(dds_trf, dds_trf_rep, "group_RCD_vs_Ctrl", "RCD", "Ctrl", "liver_tRF_RCD_vs_Ctrl")

# Also check pairwise 2-group AM132 vs Ctrl (in case paper subsetted to 2 groups!)
keep_trf_2g <- trf_cd$group %in% c("Ctrl", "AM132")
trf_cd_2g <- droplevels(trf_cd[keep_trf_2g, , drop = FALSE])
trf_mat_2g <- trf_mat[rowSums(trf_mat[, keep_trf_2g]) > 0, keep_trf_2g, drop = FALSE]
dds_trf2 <- DESeq(DESeqDataSetFromMatrix(trf_mat_2g, trf_cd_2g, ~ group), quiet = TRUE)
dds_trf2_rep <- dds_trf2
if ("replaceCounts" %in% assayNames(dds_trf2_rep)) counts(dds_trf2_rep) <- counts(dds_trf2, replaced = TRUE)
res_trf_2g <- run_contrast_audit(dds_trf2, dds_trf2_rep, "group_AM132_vs_Ctrl", "AM132", "Ctrl", "liver_tRF_pairwise_AM132_vs_Ctrl")

keep_mir_2g <- mir_cd$group %in% c("Ctrl", "AM132")
mir_cd_2g <- droplevels(mir_cd[keep_mir_2g, , drop = FALSE])
mir_mat_2g <- mir_mat[rowSums(mir_mat[, keep_mir_2g]) > 0, keep_mir_2g, drop = FALSE]
dds_mir2 <- DESeq(DESeqDataSetFromMatrix(mir_mat_2g, mir_cd_2g, ~ group), quiet = TRUE)
dds_mir2_rep <- dds_mir2
if ("replaceCounts" %in% assayNames(dds_mir2_rep)) counts(dds_mir2_rep) <- counts(dds_mir2, replaced = TRUE)
res_mir_2g <- run_contrast_audit(dds_mir2, dds_mir2_rep, "group_AM132_vs_Ctrl", "AM132", "Ctrl", "liver_miR_pairwise_AM132_vs_Ctrl")

out <- list(
  pmcid = "PMC10805669",
  doi = "10.1016/j.molmet.2023.101856",
  dataset = "GSE248319 (liver miRs & tRFs)",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    liver_miR_AM132_vs_Ctrl = res_mir_am132_vs_ctrl,
    liver_miR_RCD_vs_Ctrl = res_mir_rcd_vs_ctrl,
    liver_miR_pairwise_AM132_vs_Ctrl = res_mir_2g,
    liver_tRF_AM132_vs_Ctrl = res_trf_am132_vs_ctrl,
    liver_tRF_RCD_vs_Ctrl = res_trf_rcd_vs_ctrl,
    liver_tRF_pairwise_AM132_vs_Ctrl = res_trf_2g
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote", out_json, "\n")
