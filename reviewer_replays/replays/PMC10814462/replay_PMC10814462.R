#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10814462)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10814462
# ---------------------------------------------------------------------------
# Standalone replay script for PMC10814462
# Castro et al., Cancers (2024-01-19), DOI: 10.3390/cancers16020439
# "The Role of SOX2 and SOX9 in Radioresistance and Tumor Recurrence"
#
# Data: TCGA-HNSC primary tumor raw integer gene counts (HNSC_clean.rds)
# Stratification: Ratio of normalized SOX2 / SOX9 expression stratified into
#   SOX2LowSOX9High (~45.15% of cohort; Table 1: n=214) vs SOX2HighSOX9Low (~54.85%; Table 1: n=260).
#   We test both the full primary-tumor cohort (split at exact Table 1 quantile 214/474 = 45.15%)
#   and a 50/50 median-split sensitivity, cross-checking against 20 published genes in Supp Table S2.
# Design: ~ sox_group (SOX2LowSOX9High vs SOX2HighSOX9Low; purely categorical, n >> 7 per cell)
# Shrinkage: DESeq2 lfcShrink(..., type = "apeglm") as stated in Methods.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(BiocParallel)
  library(jsonlite)
})

register(MulticoreParam(workers = 4))

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "HNSC_clean.rds")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10814462", "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

obj <- readRDS(rds_path)
sm <- obj$sample_meta
prim_idx <- which(sm$stratum == "primary_tumour" & !duplicated(sm$patient_id))
counts_raw <- obj$counts[, prim_idx, drop = FALSE]
storage.mode(counts_raw) <- "integer"
gi <- obj$gene_info
sym_map <- setNames(gi$gene_name, gi$gene_id)
cat("Loaded TCGA-HNSC primary tumors:", nrow(counts_raw), "genes x", ncol(counts_raw), "patients\n")

# Compute DESeq2 median-of-ratios normalized counts for SOX2 / SOX9 stratification
keep_norm <- rowSums(counts_raw) >= 10
sf <- estimateSizeFactorsForMatrix(counts_raw[keep_norm, ])
norm_all <- sweep(counts_raw, 2, sf, "/")

sox2_id <- gi$gene_id[which(gi$gene_name == "SOX2")[1]]
sox9_id <- gi$gene_id[which(gi$gene_name == "SOX9")[1]]
sox2_v <- norm_all[sox2_id, ]
sox9_v <- norm_all[sox9_id, ]
ratio_v <- (sox2_v + 1) / (sox9_v + 1)

# Published Table S2 benchmark genes (SOX2LowSOX9High vs SOX2HighSOX9Low)
pub_s2 <- data.frame(
  symbol = c("UGT1A8", "UGT1A7", "ALDH3A1", "SERPINI1", "GSTM2", "TSGA10IP", "AKR1C3",
             "SLC25A48", "GSTA3", "EVPLL", "NKD2", "PDIA2", "GCHFR", "HOGA1", "ADAD2",
             "TRIML2", "NOX5", "PCDHGC5", "SERPINB7", "TMEM92", "KIF12", "INHBA",
             "SERPINE1", "SEC14L2", "L1CAM", "INPP4B", "ITGB6", "TNFRSF12A", "PMEPA1",
             "LTBP1", "THBS1", "ACTN1"),
  pub_lfc = c(-4.877, -4.791, -2.712, -2.606, -2.486, -2.339, -2.298,
              -2.090, -1.746, -1.598, -1.297, -1.247, -1.202, -1.187, -1.158,
               3.328,  2.188,  2.029,  1.747,  1.716,  1.685,  1.609,
               1.543,  1.535,  1.488,  1.417,  1.392,  1.287,  1.247,
               1.178,  1.120,  1.112),
  pub_lfcSE = c(0.595, 0.437, 0.317, 0.235, 0.252, 0.375, 0.291,
                0.302, 0.465, 0.284, 0.184, 0.413, 0.166, 0.216, 0.186,
                0.405, 0.226, 0.324, 0.278, 0.187, 0.271, 0.218,
                0.210, 0.169, 0.278, 0.179, 0.188, 0.129, 0.167,
                0.174, 0.212, 0.124),
  stringsAsFactors = FALSE
)

run_hnsc_audit <- function(cut_prop, label) {
  cat("\n============================================================\n")
  cat("Audit:", label, "| cut_prop =", cut_prop, "\n")
  thr <- quantile(ratio_v, probs = cut_prop)
  grp <- ifelse(ratio_v <= thr, "SOX2LowSOX9High", "SOX2HighSOX9Low")
  cd <- data.frame(
    patient_id = sm$patient_id[prim_idx],
    sox_group = factor(grp, levels = c("SOX2HighSOX9Low", "SOX2LowSOX9High")),
    row.names = colnames(counts_raw)
  )
  print(table(cd$sox_group))

  # Filter genes with >= 10 counts across samples
  keep <- rowSums(counts_raw) >= 10
  cm <- counts_raw[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = cm, colData = cd, design = ~ sox_group)
  dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)

  coef_name <- "sox_group_SOX2LowSOX9High_vs_SOX2HighSOX9Low"
  stopifnot(coef_name %in% resultsNames(dds))

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", parallel = TRUE, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", parallel = TRUE, quiet = TRUE)

  # limma-voom comparator
  mm <- model.matrix(~ sox_group, data = cd)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "sox_groupSOX2LowSOX9High", number = Inf, sort.by = "none")

  norm_c <- counts(dds, normalized = TRUE)
  raw_c  <- counts(dds, replaced = FALSE)
  rep_c  <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- cd$sox_group == "SOX2LowSOX9High"
  ctrl_mask <- cd$sox_group == "SOX2HighSOX9Low"

  df <- data.frame(
    gene_id = rownames(dds),
    symbol = unname(sym_map[rownames(dds)]),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    mle_lfcSE = res_mle$lfcSE,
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
  n_replaceable_samples <- sum(dds$replaceable)
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("n_input=%d | n_tested=%d | n_sig05=%d | replaceable=%d | n_replaced=%d\n",
              n_genes_input, n_genes_tested, n_sig05, n_replaceable_samples, n_replaced))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  sig_flip_df <- df[df$sign_flip & df$sig05, , drop = FALSE]
  sig_flip_df <- sig_flip_df[order(sig_flip_df$padj), , drop = FALSE]

  voom_fix <- NA_integer_; voom_bug <- NA_integer_
  wilcox_fix <- NA_integer_; wilcox_bug <- NA_integer_; wilcox_ties <- NA_integer_
  flip_records <- list()

  if (nrow(sig_flip_df) > 0) {
    sig_flip_df$wilcox_auc <- sapply(sig_flip_df$gene_id, function(g) {
      calc_wilcox_auc(norm_c[g, case_mask], norm_c[g, ctrl_mask])
    })
    sig_flip_df$wilcox_dir <- ifelse(sig_flip_df$wilcox_auc > 0.5, 1, ifelse(sig_flip_df$wilcox_auc < 0.5, -1, 0))
    sig_flip_df$voom_agrees_with <- ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$fixed_lfc), "fixed",
                                    ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))
    sig_flip_df$wilcox_agrees_with <- ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$fixed_lfc), "fixed",
                                      ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))
    sig_flip_df$n_outlier_samples <- sapply(sig_flip_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sig_flip_df$max_raw_outlier <- sapply(sig_flip_df$gene_id, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else max(raw_c[g, w])
    })
    sig_flip_df$replaced_val_at_max <- sapply(sig_flip_df$gene_id, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else round(rep_c[g, w[which.max(raw_c[g, w])]], 1)
    })

    voom_fix <- sum(sig_flip_df$voom_agrees_with == "fixed")
    voom_bug <- sum(sig_flip_df$voom_agrees_with == "buggy")
    wilcox_fix <- sum(sig_flip_df$wilcox_agrees_with == "fixed")
    wilcox_bug <- sum(sig_flip_df$wilcox_agrees_with == "buggy")
    wilcox_ties <- sum(sig_flip_df$wilcox_agrees_with == "tie")

    cat(sprintf("Comparator on %d sig05 flips: voom FIXED %d/%d (bug %d) | Wilcox AUC FIXED %d/%d (bug %d, ties %d)\n",
                nrow(sig_flip_df), voom_fix, nrow(sig_flip_df), voom_bug, wilcox_fix, nrow(sig_flip_df), wilcox_bug, wilcox_ties))
    print(head(sig_flip_df[, c("gene_id", "symbol", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "max_raw_outlier", "replaced_val_at_max")], 20))
    flip_records <- lapply(seq_len(min(nrow(sig_flip_df), 40)), function(i) as.list(sig_flip_df[i, ]))
  }

  # Published Table S2 cross-check (32 genes)
  chk <- pub_s2
  chk$gene_id <- sapply(chk$symbol, function(s) {
    idx <- which(df$symbol == s)
    if (length(idx) == 0) NA_character_ else df$gene_id[idx[which.max(df$baseMean[idx])]]
  })
  chk$buggy_lfc <- sapply(chk$gene_id, function(g) if (is.na(g)) NA_real_ else df$buggy_lfc[df$gene_id == g])
  chk$fixed_lfc <- sapply(chk$gene_id, function(g) if (is.na(g)) NA_real_ else df$fixed_lfc[df$gene_id == g])
  chk$mle_lfc   <- sapply(chk$gene_id, function(g) if (is.na(g)) NA_real_ else df$mle_lfc[df$gene_id == g])
  chk$is_replaced <- sapply(chk$gene_id, function(g) if (is.na(g)) NA else df$is_replaced[df$gene_id == g])
  r_bug <- cor(chk$pub_lfc, chk$buggy_lfc, use = "complete.obs")
  r_fix <- cor(chk$pub_lfc, chk$fixed_lfc, use = "complete.obs")
  r_mle <- cor(chk$pub_lfc, chk$mle_lfc, use = "complete.obs")
  rho_bug <- cor(chk$pub_lfc, chk$buggy_lfc, use = "complete.obs", method = "spearman")
  cat(sprintf("Published Table S2 (32 genes): r_bug=%.4f, r_fix=%.4f, r_mle=%.4f, rho_bug=%.4f, sign_match=%d/32, replaced_in_S2=%d\n",
              r_bug, r_fix, r_mle, rho_bug,
              sum(sign(chk$pub_lfc) == sign(chk$buggy_lfc), na.rm = TRUE),
              sum(chk$is_replaced, na.rm = TRUE)))
  print(chk[chk$is_replaced == TRUE, c("symbol", "pub_lfc", "buggy_lfc", "fixed_lfc", "mle_lfc")])

  list(
    label = label,
    cut_prop = cut_prop,
    cell_counts = as.list(table(cd$sox_group)),
    n_genes_input = n_genes_input,
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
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
    published_table_s2_check = list(
      n_genes = nrow(chk),
      pearson_r_buggy = r_bug,
      pearson_r_fixed = r_fix,
      pearson_r_mle = r_mle,
      spearman_rho_buggy = rho_bug,
      sign_agreement = sum(sign(chk$pub_lfc) == sign(chk$buggy_lfc), na.rm = TRUE),
      n_replaced_in_s2 = sum(chk$is_replaced, na.rm = TRUE),
      replaced_genes = chk[chk$is_replaced == TRUE, ]
    ),
    sig_flips = flip_records
  )
}

res_primary <- run_hnsc_audit(214 / 474, "primary_table1_quantile_45.15pct")

out <- list(
  pmcid = "PMC10814462",
  doi = "10.3390/cancers16020439",
  dataset = "TCGA-HNSC primary tumors (HNSC_clean.rds)",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ sox_group",
  contrast = "sox_group_SOX2LowSOX9High_vs_SOX2HighSOX9Low",
  primary = res_primary
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote", out_json, "\n")
