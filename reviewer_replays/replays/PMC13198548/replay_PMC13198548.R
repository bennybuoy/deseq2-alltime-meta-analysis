#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13198548)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13198548
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13198548")

# Helper to compute Wilcoxon AUC on normalized counts
calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_contrast_audit <- function(counts_mat, coldata, design_formula, coef_name,
                               case_mask, ctrl_mask, label,
                               prefilter_mode = "paper_half",
                               pub_padj_thresh = 0.01,
                               pub_lfc_thresh = log2(1.5)) {
  cat("\n====================================================\n")
  cat("Running contrast:", label, "\n")
  cat("Raw matrix dim:", nrow(counts_mat), "x", ncol(counts_mat), "\n")
  storage.mode(counts_mat) <- "integer"

  dds <- DESeqDataSetFromMatrix(countData = counts_mat,
                                colData = coldata,
                                design = design_formula)
  if (prefilter_mode == "paper_half") {
    keep <- rowSums(counts(dds) >= 10) >= (ncol(dds) / 2)
  } else {
    keep <- rowSums(counts(dds) >= 10) >= 3
  }
  dds <- dds[keep, ]
  cat("Genes after filter:", nrow(dds), "\n")

  dds <- DESeq(dds)
  cat("resultsNames:", paste(resultsNames(dds), collapse = ", "), "\n")
  cat("sum(dds$replaceable):", sum(dds$replaceable), "\n")
  replaced_genes <- rownames(dds)[!is.na(mcols(dds)$replace) & mcols(dds)$replace]
  cat("n_replaced:", length(replaced_genes), "\n")

  # Default buggy lfcShrink
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_mle <- results(dds, name = coef_name)

  # Replacement-consistent fixed lfcShrink
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom comparator
  mm <- model.matrix(design_formula, data = coldata)
  dge_counts <- counts(dds)
  v <- voom(dge_counts, mm, plot = FALSE)
  fit <- lmFit(v, mm)
  fit <- eBayes(fit)
  # Find column matching coef_name or second column
  col_idx <- which(colnames(mm) == coef_name)
  if (length(col_idx) == 0) col_idx <- 2
  voom_tt <- topTable(fit, coef = col_idx, number = Inf, sort.by = "none")

  norm_counts <- counts(dds, normalized = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_bug$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    is_replaced = rownames(dds) %in% replaced_genes,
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
  df$sig_pub <- !is.na(df$padj) & df$padj < pub_padj_thresh &
    (abs(df$buggy_lfc) > pub_lfc_thresh | abs(df$fixed_lfc) > pub_lfc_thresh)

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_pub_flips <- sum(df$sign_flip & df$sig_pub)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  n_sig_delta_ge_05 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 0.5)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | pub_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              n_tested, n_replaced, n_total_flips, n_sig_flips, n_pub_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  # Compute Wilcoxon AUC and replacement details for all sig05 flips and top 15 sig05 deltas
  sig_flips_df <- df[df$sign_flip & df$sig05, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    })
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    raw_c <- counts(dds, replaced = FALSE)
    rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
    sub_df$n_samples_replaced <- sapply(sub_df$gene, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$max_raw_replaced <- sapply(sub_df$gene, function(g) {
      idx <- which(raw_c[g, ] != rep_c[g, ])
      if (length(idx) == 0) NA_real_ else max(raw_c[g, idx])
    })
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- add_details(sig_flips_df)
  top_sig_delta <- df[df$sig05 & df$is_replaced, ]
  top_sig_delta <- head(top_sig_delta[order(-top_sig_delta$abs_delta), ], 15)
  top_sig_delta <- add_details(top_sig_delta)

  if (nrow(sig_flips_df) > 0) {
    cat("\n--- SIGNIFICANT (padj < 0.05) SIGN FLIPS ---\n")
    print(sig_flips_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced")])
  } else if (nrow(top_sig_delta) > 0) {
    cat("\n--- TOP SIGNIFICANT (padj < 0.05) REPLACED SHIFTS ---\n")
    print(head(top_sig_delta[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "n_samples_replaced")], 10))
  }

  # Also check published cutoff flips/misclassifications (padj < 0.01 & |lfc| > log2(1.5))
  bug_called <- !is.na(df$padj) & df$padj < pub_padj_thresh & abs(df$buggy_lfc) > pub_lfc_thresh
  fix_called <- !is.na(df$padj) & df$padj < pub_padj_thresh & abs(df$fixed_lfc) > pub_lfc_thresh
  misclass_df <- df[bug_called != fix_called, ]
  cat("Published cutoff (padj<0.01, |lfc|>log2(1.5)) bug_called:", sum(bug_called),
      "fix_called:", sum(fix_called), "misclassified:", nrow(misclass_df), "\n")

  list(
    label = label,
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_pub_flips = n_pub_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    n_sig_delta_ge_05 = n_sig_delta_ge_05,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$voom_agrees_fixed) else NA,
    auc_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$auc_agrees_fixed) else NA,
    pub_cutoff_bug_n = sum(bug_called),
    pub_cutoff_fix_n = sum(fix_called),
    pub_cutoff_misclassified_n = nrow(misclass_df),
    sig_flips = sig_flips_df,
    top_sig_shifts = top_sig_delta,
    full_df = df
  )
}

# ==========================================================
# 1. Human HCM vs Control (GSE249925)
# ==========================================================
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE249925_series_matrix.txt.gz")))
titles <- gsub('"', '', strsplit(sm_lines[grep("^!Sample_title", sm_lines)[1]], "\t")[[1]][-1])
group_line <- sm_lines[grep('^!Sample_characteristics_ch1.*"group:', sm_lines)[1]]
groups <- gsub('"', '', gsub('group: ', '', strsplit(group_line, "\t")[[1]][-1]))
coldata_hcm <- data.frame(sample = titles, status = factor(groups, levels = c("Control", "HCM")), row.names = titles)

raw_hcm <- read.delim(gzfile(file.path(data_dir, "GSE249925_raw_counts.tsv.gz")), check.names = FALSE, stringsAsFactors = FALSE)
gene_ids_hcm <- raw_hcm[[1]]
mat_hcm <- as.matrix(raw_hcm[, -c(1, 2)])
rownames(mat_hcm) <- gene_ids_hcm
mat_hcm <- mat_hcm[, rownames(coldata_hcm)]

res_hcm <- run_contrast_audit(
  counts_mat = mat_hcm,
  coldata = coldata_hcm,
  design_formula = ~ status,
  coef_name = "status_HCM_vs_Control",
  case_mask = coldata_hcm$status == "HCM",
  ctrl_mask = coldata_hcm$status == "Control",
  label = "GSE249925_Human_HCM_vs_Control"
)

# Check key TFs from Fig 6b/6c (HAND2, KLF7, ZEB1, SP1, MED1)
tfs <- c("HAND2", "KLF7", "ZEB1", "SP1", "MED1")
cat("\n--- Published Fig 6c TFs in GSE249925 replay ---\n")
tf_rows <- res_hcm$full_df[sapply(res_hcm$full_df$gene, function(g) {
  parts <- strsplit(g, "@")[[1]]
  length(parts) >= 3 && parts[3] %in% tfs
}), ]
print(tf_rows[, c("gene", "buggy_lfc", "fixed_lfc", "padj", "is_replaced")])

# ==========================================================
# 2. Mouse Cardiac Development (GSE213233): Postnatal vs Prenatal
# ==========================================================
raw_m <- read.delim(gzfile(file.path(data_dir, "GSE213233_raw_counts.txt.gz")), check.names = FALSE, stringsAsFactors = FALSE)
rownames(raw_m) <- raw_m[[1]]
mat_m <- as.matrix(raw_m[, -1])
snames <- colnames(mat_m)
stage <- ifelse(grepl("^E", snames), "Prenatal",
         ifelse(grepl("^P1", snames), "Birth", "Postnatal"))
coldata_m <- data.frame(sample = snames, status = factor(stage, levels = c("Prenatal", "Birth", "Postnatal")), row.names = snames)
cat("\nGSE213233 stage counts:\n")
print(table(coldata_m$status))

res_m_post_vs_pre <- run_contrast_audit(
  counts_mat = mat_m,
  coldata = coldata_m,
  design_formula = ~ status,
  coef_name = "status_Postnatal_vs_Prenatal",
  case_mask = coldata_m$status == "Postnatal",
  ctrl_mask = coldata_m$status == "Prenatal",
  label = "GSE213233_Mouse_Postnatal_vs_Prenatal"
)

out_json <- list(
  pmcid = "PMC13198548",
  hcm = res_hcm[names(res_hcm) != "full_df"],
  mouse_dev = res_m_post_vs_pre[names(res_m_post_vs_pre) != "full_df"]
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_json, file.path(data_dir, "replay_PMC13198548_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC13198548_results.json\n")
