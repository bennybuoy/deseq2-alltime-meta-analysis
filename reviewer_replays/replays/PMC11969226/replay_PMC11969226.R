#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11969226)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11969226
# ---------------------------------------------------------------------------
# Standalone replay for PMC11969226 (Nature 2024, Goto et al. - SOX17 colorectal tumors)
# GEO GSE245668_ngoto_230707Yil_intCt.txt.gz (24 samples, raw integer counts)
# Flagship contrast (Extended Data Fig 2b-d): Autochthonous AKPVT tumors (n = 7) vs Normal colonic crypts (n = 4)
# Also tests full 5-group model (~ group across all 24 samples, where AKPVT has n = 7)
# Compares default buggy lfcShrink(type="apeglm") vs fixed replaced-counts lfcShrink(type="apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
ct_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11969226", "GSE245668_intCt.txt.gz")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11969226", "replay_PMC11969226_out.json")

cat("=== PMC11969226 Replay: GSE245668 Normal Colon (n=4) vs Autochthonous AKPVT Tumors (n=7) ===\n")
raw_df <- read.delim(gzfile(ct_path), stringsAsFactors = FALSE, check.names = FALSE)
gene_ids <- raw_df[[1]]
mat <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(mat) <- gene_ids
storage.mode(mat) <- "integer"

# Parse groups from column names (verified against GSE245668_series_matrix.txt.gz)
cn <- colnames(mat)
grp <- ifelse(grepl("^Naive\\.", cn), "Naive_AKP",
       ifelse(grepl("^AKPtumor\\.", cn), "Bulk_AKP",
       ifelse(grepl("^Crypt\\.", cn), "Normal_Crypt",
       ifelse(grepl("^AKPVT", cn), "AKPVT_Tumor",
       ifelse(grepl("^tdT\\.", cn), "Sorted_tdT", NA)))))
stopifnot(!any(is.na(grp)))
cat("All GSE245668 sample groups:\n")
print(table(grp))

run_contrast <- function(sub_mat, sub_grp, ref_lvl, test_lvl, label) {
  keep <- rowSums(sub_mat) >= 10
  sub_mat <- sub_mat[keep, , drop = FALSE]
  col_df <- data.frame(group = factor(sub_grp, levels = c(ref_lvl, setdiff(unique(sub_grp), ref_lvl))),
                       row.names = colnames(sub_mat))
  dds <- DESeqDataSetFromMatrix(countData = sub_mat, colData = col_df, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- paste0("group_", test_lvl, "_vs_", ref_lvl)
  res_mle <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  replaced_flag <- rowSums(raw_c != rep_c) > 0
  n_replaced <- sum(replaced_flag)
  n_replaced_cells <- sum(raw_c != rep_c)

  df <- data.frame(
    gene_id = rownames(dds),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    wald_stat = res_mle$stat,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    replaced = replaced_flag,
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_fixed - df$lfc_buggy
  df$abs_delta <- abs(df$delta)
  df$is_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$is_sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$is_sig_flip <- df$is_flip & df$is_sig05
  df$is_sig_deg_flip <- df$is_sig_flip & (abs(df$lfc_buggy) > 1 | abs(df$lfc_fixed) > 1)
  df$is_sig_delta_ge_1 <- df$is_sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1

  # Orthogonal check: limma-voom + Wilcoxon AUC
  dge <- calcNormFactors(DGEList(counts = sub_mat))
  design_mat <- model.matrix(~ group, data = col_df)
  v <- voom(dge, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  voom_col <- paste0("group", test_lvl)
  df$voom_lfc <- fit$coefficients[df$gene_id, voom_col]

  norm_c <- counts(dds, normalized = TRUE)
  idx0 <- which(col_df$group == ref_lvl)
  idx1 <- which(col_df$group == test_lvl)

  sig_flips <- df[df$is_sig_flip, , drop = FALSE]
  if (nrow(sig_flips) > 0) {
    sig_flips$wilcox_auc <- sapply(sig_flips$gene_id, function(g) {
      x0 <- norm_c[g, idx0]; x1 <- norm_c[g, idx1]
      r <- rank(c(x0, x1))
      u <- sum(r[(length(x0) + 1):length(r)]) - length(x1) * (length(x1) + 1) / 2
      u / (length(x0) * length(x1))
    })
    sig_flips$voom_agrees_fixed <- sign(sig_flips$voom_lfc) == sign(sig_flips$lfc_fixed)
    sig_flips$auc_agrees_fixed <- ifelse(sig_flips$lfc_fixed > 0, sig_flips$wilcox_auc > 0.5, sig_flips$wilcox_auc < 0.5)
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
  }

  # Check Sox17 (ENSMUSG00000025902)
  sox17 <- df[df$gene_id == "ENSMUSG00000025902", , drop = FALSE]
  cat(sprintf("\n[%s] tested=%d | replaced=%d (cells=%d) | total_flips=%d | sig05_flips=%d (|LFC|>1: %d) | sig_delta>=1=%d | max|d|_sig=%.4f | voom=%d/%d | AUC=%d/%d\n",
    label, nrow(df), n_replaced, n_replaced_cells, sum(df$is_flip), sum(df$is_sig_flip), sum(df$is_sig_deg_flip),
    sum(df$is_sig_delta_ge_1),
    if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0,
    if (nrow(sig_flips) > 0) sum(sig_flips$voom_agrees_fixed, na.rm = TRUE) else 0, nrow(sig_flips),
    if (nrow(sig_flips) > 0) sum(sig_flips$auc_agrees_fixed, na.rm = TRUE) else 0, nrow(sig_flips)))
  if (nrow(sox17) > 0) {
    cat("  Sox17:", sprintf("buggy=%.4f fixed=%.4f padj=%.3e replaced=%s\n",
      sox17$lfc_buggy[1], sox17$lfc_fixed[1], sox17$padj[1], sox17$replaced[1]))
  }
  if (nrow(sig_flips) > 0) {
    print(head(sig_flips[, c("gene_id","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc")], 10), row.names = FALSE)
  }

  list(
    label = label,
    n_ref = length(idx0),
    n_test = length(idx1),
    n_genes_tested = nrow(df),
    n_genes_finite_padj = sum(!is.na(df$padj)),
    n_replaced = n_replaced,
    n_replaced_cells = n_replaced_cells,
    n_total_flips = sum(df$is_flip),
    n_sig_flips = sum(df$is_sig_flip),
    n_sig_deg_flips_lfc1 = sum(df$is_sig_deg_flip),
    n_sig_delta_ge_1 = sum(df$is_sig_delta_ge_1),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig = if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0,
    voom_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$voom_agrees_fixed, na.rm = TRUE) else 0,
    wilcox_auc_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$auc_agrees_fixed, na.rm = TRUE) else 0,
    sox17 = if (nrow(sox17) > 0) as.list(sox17[1, c("gene_id","mle_lfc","lfc_buggy","lfc_fixed","padj","replaced")]) else NULL,
    top_sig_flips = if (nrow(sig_flips) > 0) head(sig_flips[, c("gene_id","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","auc_agrees_fixed")], 15) else list(),
    top_sig_shifts = head(df[df$is_sig05 & df$replaced, c("gene_id","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc")][order(-df$abs_delta[df$is_sig05 & df$replaced]), , drop = FALSE], 10)
  )
}

# 1) Pairwise contrast directly matching Extended Data Fig 2b-d: AKPVT_Tumor (n=7) vs Normal_Crypt (n=4)
idx_pw <- grp %in% c("Normal_Crypt", "AKPVT_Tumor")
res_pw <- run_contrast(mat[, idx_pw, drop = FALSE], grp[idx_pw], "Normal_Crypt", "AKPVT_Tumor",
                       "Pairwise_AKPVT_7_vs_Crypt_4")

# 2) Sensitivity: full 5-group GSE245668 matrix (n=24, AKPVT_Tumor n=7 vs Normal_Crypt n=4)
res_full <- run_contrast(mat, grp, "Normal_Crypt", "AKPVT_Tumor",
                         "Full24_AKPVT_7_vs_Crypt_4")

out <- list(pmcid = "PMC11969226", pairwise = res_pw, full24_sensitivity = res_full)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote", out_json, "\n")
