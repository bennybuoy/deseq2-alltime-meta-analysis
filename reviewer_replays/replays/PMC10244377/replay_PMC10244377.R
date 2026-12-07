#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10244377)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10244377
# ---------------------------------------------------------------------------
# Replay audit of PMC10244377 (Nature Communications 2023, DOI: 10.1038/s41467-023-38797-8)
# Title: LIS1 RNA-binding orchestrates the mechanosensitive properties of embryonic stem cells in AGO2-dependent and independent ways
# Data:
#   1) Primary: Published Supplementary Data 10 (41467_2023_38797_MOESM13_ESM.xlsx -> moesm13_rnaseqA.tsv)
#      20 ComBat_seq-adjusted mESC RNA-seq samples (8 OE [OE1.1-4, OE2.1-4], 4 WT [WT1.1-4], 8 F/- [F/-1.1-4, F/-2.1-4])
#      Bit-exact integer counts recovered from DESeq2 size-factor normalized counts (max_int_err <= 9.8e-9 across all 20 samples)
#      + exact published OE.vs.F/- DESeq2 + apeglm table (baseMean, log2FoldChange, lfcSE, pvalue, padj) for 42,655 genes.
#   2) Sensitivity: Direct unadjusted raw integer counts from GEO GSE198390_RAW.tar (GSM5945441..GSM5945460, same 20 samples).
# Design: ~ genotype (F/- [n=8] ref, WT [n=4], OE [n=8]; 16/20 samples replaceable under minReplicatesForReplace=7)
# Shrinkage: lfcShrink(dds, coef="genotype_OE_vs_FLX", type="apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10244377")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10244377", "replay_output.json")

cat("=== Replay PMC10244377 (Nat Commun 2023; GSE198390 + MOESM13 Supplementary Data 10) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 1. Load MOESM13 TSV and recover bit-exact ComBat_seq integer counts
moesm_df <- read.delim(file.path(data_dir, "moesm13_rnaseqA.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
# Handle any duplicate gene symbols uniquely
genes_pub <- make.unique(as.character(moesm_df$gene))
samp_cols <- colnames(moesm_df)[2:21]
stopifnot(length(samp_cols) == 20)

norm_mat <- as.matrix(moesm_df[, samp_cols, drop = FALSE])
storage.mode(norm_mat) <- "double"
rownames(norm_mat) <- genes_pub

raw_rec <- matrix(0L, nrow = nrow(norm_mat), ncol = ncol(norm_mat), dimnames = list(genes_pub, samp_cols))
max_errs <- numeric(ncol(norm_mat))
for (j in seq_len(ncol(norm_mat))) {
  x <- norm_mat[, j]
  xp <- x[!is.na(x) & x > 0]
  u <- min(xp)
  sc <- x / u
  max_errs[j] <- max(abs(sc[!is.na(x) & x > 0] - round(sc[!is.na(x) & x > 0])))
  v <- round(sc); v[is.na(v)] <- 0
  raw_rec[, j] <- as.integer(v)
}
cat(sprintf("MOESM13 integer count recovery: %d genes x %d samples, max_int_err=%.3e\n",
            nrow(raw_rec), ncol(raw_rec), max(max_errs)))
stopifnot(max(max_errs) < 1e-4)

geno_vec <- ifelse(grepl("^OE", samp_cols), "OE",
            ifelse(grepl("^WT", samp_cols), "WT", "FLX"))
col_df <- data.frame(
  sample = samp_cols,
  genotype = factor(geno_vec, levels = c("FLX", "WT", "OE")),
  row.names = samp_cols,
  stringsAsFactors = FALSE
)
cat("Design cells:\n"); print(table(col_df$genotype))

pub_lfc  <- setNames(as.numeric(moesm_df[["OE.vs.F/-.log2FoldChange"]]), genes_pub)
pub_padj <- setNames(as.numeric(moesm_df[["OE.vs.F/-.padj"]]), genes_pub)
pub_bm   <- setNames(as.numeric(moesm_df[["OE.vs.F/-.baseMean"]]), genes_pub)

run_audit <- function(cnt_mat, col_meta, label, check_pub = FALSE) {
  cat(sprintf("\n--- %s (%d genes x %d samples) ---\n", label, nrow(cnt_mat), ncol(cnt_mat)))
  dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_meta, design = ~ genotype)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "genotype_OE_vs_FLX"
  stopifnot(coef_name %in% resultsNames(dds))

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if (has_rep) counts(dds, replaced = TRUE) else raw_c
  replaced_flag <- rowSums(raw_c != rep_c) > 0

  # limma-voom comparator
  keep_v <- rowSums(raw_c) > 0
  dge <- calcNormFactors(DGEList(counts = raw_c[keep_v, , drop = FALSE]))
  des <- model.matrix(~ genotype, data = col_meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "genotypeOE", number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  norm_c <- counts(dds, normalized = TRUE)
  idx1 <- which(col_meta$genotype == "OE")
  idx0 <- which(col_meta$genotype == "FLX")

  tested <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig05 <- tested & (res_mle$padj < 0.05)
  delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
  flips_all <- tested & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  flips_sig <- sig05 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  sig_d1 <- sig05 & (abs(delta) >= 1)

  flip_idx <- which(flips_sig)
  n_flips_sig <- length(flip_idx)
  voom_fix <- NA_integer_; wilcox_fix <- NA_integer_; wilcox_ties <- NA_integer_
  top_flips <- data.frame()

  pub_summary <- NULL
  if (check_pub) {
    pl <- pub_lfc[rownames(dds)]
    pp <- pub_padj[rownames(dds)]
    ok_p <- tested & !is.na(pl)
    ok_rep <- ok_p & replaced_flag
    pub_summary <- list(
      n_matched = sum(ok_p),
      r_pub_bug_all = suppressWarnings(cor(pl[ok_p], res_bug$log2FoldChange[ok_p])),
      r_pub_fix_all = suppressWarnings(cor(pl[ok_p], res_fix$log2FoldChange[ok_p])),
      mae_pub_bug_all = mean(abs(pl[ok_p] - res_bug$log2FoldChange[ok_p])),
      mae_pub_fix_all = mean(abs(pl[ok_p] - res_fix$log2FoldChange[ok_p])),
      n_replaced_matched = sum(ok_rep),
      r_pub_bug_rep = if (sum(ok_rep) > 2) suppressWarnings(cor(pl[ok_rep], res_bug$log2FoldChange[ok_rep])) else NA_real_,
      r_pub_fix_rep = if (sum(ok_rep) > 2) suppressWarnings(cor(pl[ok_rep], res_fix$log2FoldChange[ok_rep])) else NA_real_,
      mae_pub_bug_rep = if (any(ok_rep)) mean(abs(pl[ok_rep] - res_bug$log2FoldChange[ok_rep])) else NA_real_,
      mae_pub_fix_rep = if (any(ok_rep)) mean(abs(pl[ok_rep] - res_fix$log2FoldChange[ok_rep])) else NA_real_,
      pub_sig_flips_match_buggy_sign = if (n_flips_sig > 0) sum(sign(pl[flip_idx]) == sign(res_bug$log2FoldChange[flip_idx]), na.rm = TRUE) else 0L,
      pub_sig_flips_match_fixed_sign = if (n_flips_sig > 0) sum(sign(pl[flip_idx]) == sign(res_fix$log2FoldChange[flip_idx]), na.rm = TRUE) else 0L
    )
    cat(sprintf("Published MOESM13 match: r_all(bug=%.6f, fix=%.6f) MAE_all(bug=%.6f, fix=%.6f) | replaced(%d): r(bug=%.6f, fix=%.6f) MAE(bug=%.6f, fix=%.6f) | pub_flips_match_BUG=%d/%d\n",
                pub_summary$r_pub_bug_all, pub_summary$r_pub_fix_all,
                pub_summary$mae_pub_bug_all, pub_summary$mae_pub_fix_all,
                pub_summary$n_replaced_matched, pub_summary$r_pub_bug_rep, pub_summary$r_pub_fix_rep,
                pub_summary$mae_pub_bug_rep, pub_summary$mae_pub_fix_rep,
                pub_summary$pub_sig_flips_match_buggy_sign, n_flips_sig))
  }

  if (n_flips_sig > 0) {
    aucs <- sapply(flip_idx, function(i) calc_auc(norm_c[i, idx1], norm_c[i, idx0]))
    s_fix <- sign(res_fix$log2FoldChange[flip_idx])
    s_voom <- sign(voom_lfc[flip_idx])
    s_auc <- sign(aucs - 0.5)
    voom_fix <- sum(s_voom == s_fix, na.rm = TRUE)
    wilcox_fix <- sum(s_auc == s_fix, na.rm = TRUE)
    wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)
    raw_sub <- raw_c[flip_idx, , drop = FALSE]
    rep_sub <- rep_c[flip_idx, , drop = FALSE]
    mc <- max.col(raw_sub, ties.method = "first")
    top_flips <- data.frame(
      gene = rownames(dds)[flip_idx],
      baseMean = as.numeric(res_mle$baseMean[flip_idx]),
      pub_lfc = if (check_pub) as.numeric(pub_lfc[rownames(dds)[flip_idx]]) else NA_real_,
      pub_padj = if (check_pub) as.numeric(pub_padj[rownames(dds)[flip_idx]]) else NA_real_,
      mle_lfc = as.numeric(res_mle$log2FoldChange[flip_idx]),
      buggy_lfc = as.numeric(res_bug$log2FoldChange[flip_idx]),
      fixed_lfc = as.numeric(res_fix$log2FoldChange[flip_idx]),
      delta_lfc = as.numeric(delta[flip_idx]),
      padj = as.numeric(res_mle$padj[flip_idx]),
      voom_lfc = as.numeric(voom_lfc[flip_idx]),
      wilcox_auc = as.numeric(aucs),
      max_raw_outlier = raw_sub[cbind(seq_len(n_flips_sig), mc)],
      replaced_val_at_max = rep_sub[cbind(seq_len(n_flips_sig), mc)],
      stringsAsFactors = FALSE
    )
    top_flips <- top_flips[order(top_flips$padj, -abs(top_flips$delta_lfc)), ]
  }

  max_d_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
  max_d_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_sig05=%d | n_replaced=%d | flips_all=%d | flips_sig05=%d | sig_d>=1=%d | max|d|_sig=%.4f | max|d|_all=%.4f\n",
              sum(tested), sum(sig05), sum(replaced_flag), sum(flips_all), n_flips_sig, sum(sig_d1), max_d_sig, max_d_all))
  if (n_flips_sig > 0) {
    cat(sprintf("Comparators on %d sig05 flips: voom FIXED %d/%d | Wilcox FIXED %d/%d (ties %d)\n",
                n_flips_sig, voom_fix, n_flips_sig, wilcox_fix, n_flips_sig, wilcox_ties))
    print(head(top_flips, 20))
  }

  list(
    label = label,
    coef = coef_name,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(table(col_meta$genotype)[table(col_meta$genotype) >= 7]),
    n_genes_input = nrow(dds),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    has_replace_counts = has_rep,
    n_replaced = sum(replaced_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = n_flips_sig,
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = max_d_sig,
    max_abs_delta_all = max_d_all,
    voom_fixed = voom_fix,
    voom_total = n_flips_sig,
    wilcox_fixed = wilcox_fix,
    wilcox_total = n_flips_sig,
    wilcox_ties = wilcox_ties,
    published_match = pub_summary,
    top_sig_flips = head(top_flips, 30)
  )
}

res_moesm <- run_audit(raw_rec, col_df, "MOESM13_ComBatSeq_exact_OE8_WT4_FLX8", check_pub = TRUE)

# Sensitivity: Direct unadjusted raw GEO GSE198390 counts (GSM5945441..GSM5945460)
geo_files <- sort(list.files(file.path(data_dir, "raw"), pattern = "^GSM59454(4[1-9]|5[0-9]|60)_.*_counts\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(geo_files) == 20)
geo_snames <- sub("^GSM\\d+_LIS1_([^_]+)_counts\\.txt\\.gz$", "\\1", basename(geo_files))
geo_lst <- lapply(geo_files, function(f) {
  d <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE)
  setNames(as.integer(d[[2]]), d[[1]])
})
g_names <- names(geo_lst[[1]])
geo_mat <- do.call(cbind, geo_lst)
rownames(geo_mat) <- g_names; colnames(geo_mat) <- geo_snames; storage.mode(geo_mat) <- "integer"
geo_geno <- ifelse(grepl("^OE", geo_snames), "OE", ifelse(grepl("^WT", geo_snames), "WT", "FLX"))
geo_col <- data.frame(sample = geo_snames, genotype = factor(geo_geno, levels = c("FLX", "WT", "OE")), row.names = geo_snames)
res_geo <- run_audit(geo_mat[rowSums(geo_mat) > 0, , drop = FALSE], geo_col, "GSE198390_unadjusted_raw_OE8_WT4_FLX8", check_pub = FALSE)

out <- list(
  pmcid = "PMC10244377",
  doi = "10.1038/s41467-023-38797-8",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  max_moesm13_integer_recovery_error = max(max_errs),
  contrasts = list(
    MOESM13_ComBatSeq_OE_vs_FLX = res_moesm,
    GSE198390_raw_OE_vs_FLX = res_geo
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
