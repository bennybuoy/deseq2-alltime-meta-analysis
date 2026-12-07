#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13302798)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13302798
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13302798")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13302798", "summary_PMC13302798.json")

cat("=== Replay PMC13302798 (Neuro-Oncology Advances 2026; E-MTAB-16818) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# Load Raw_counts.txt
raw_df <- read.delim(file.path(data_dir, "Raw_counts.txt"), check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- raw_df[[1]]
if (any(duplicated(gene_ids))) {
  cat("Duplicate gene IDs found:", sum(duplicated(gene_ids)), "— making unique\n")
  gene_ids <- make.unique(gene_ids)
}
cts <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cts) <- gene_ids
storage.mode(cts) <- "integer"

# Load SDRF metadata
sdrf <- read.delim(file.path(data_dir, "E-MTAB-16818.sdrf.txt"), check.names = FALSE, stringsAsFactors = FALSE)
meta <- sdrf[!duplicated(sdrf[["Source Name"]]), c("Source Name", "Factor Value[genotype]", "Characteristics[sex]", "Characteristics[batch]")]
colnames(meta) <- c("sample", "genotype_raw", "sex", "batch")
rownames(meta) <- meta$sample
stopifnot(all(colnames(cts) %in% rownames(meta)))
meta <- meta[colnames(cts), , drop = FALSE]
meta$genotype <- factor(ifelse(meta$genotype_raw == "SNP", "SNP", "WT"), levels = c("WT", "SNP"))
cat("Samples:", ncol(cts), "Genes:", nrow(cts), "\n")
print(table(meta$genotype))

run_arm <- function(cts_in, meta_in, label, filter_desc, lfc_thresh = 0.6) {
  cat(sprintf("\n--- Arm: %s (%s) ---\n", label, filter_desc))
  dds <- DESeqDataSetFromMatrix(countData = cts_in, colData = meta_in, design = ~ genotype)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = "genotype_SNP_vs_WT")
  res_buggy <- lfcShrink(dds, coef = "genotype_SNP_vs_WT", type = "apeglm", res = res_wald, quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = "genotype_SNP_vs_WT", type = "apeglm", res = res_wald, quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # Also check replaced counts directly vs original counts
  n_diff_counts <- sum(rowSums(counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE)) > 0)

  # limma-voom comparator
  dge <- DGEList(counts = cts_in)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ genotype, data = meta_in)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "genotypeSNP"]

  # Wilcoxon AUC comparator (on CPM)
  cpm_mat <- cpm(dge)
  idx_snp <- which(meta_in$genotype == "SNP")
  idx_wt  <- which(meta_in$genotype == "WT")
  calc_auc <- function(g) {
    x <- cpm_mat[g, idx_snp]
    y <- cpm_mat[g, idx_wt]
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
  df$sig05_lfc <- df$sig05 & !is.na(df$buggy_lfc) & abs(df$buggy_lfc) > lfc_thresh
  df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$flip_sig05 <- df$sig05 & df$flip

  flips_sig <- df[df$flip_sig05, , drop = FALSE]
  if (nrow(flips_sig) > 0) {
    flips_sig$wilcox_auc <- sapply(flips_sig$gene, calc_auc)
    flips_sig$voom_agree_fixed <- sign(flips_sig$voom_lfc) == sign(flips_sig$fixed_lfc)
    flips_sig$auc_agree_fixed  <- ifelse(flips_sig$fixed_lfc > 0, flips_sig$wilcox_auc > 0.5, flips_sig$wilcox_auc < 0.5)
    flips_sig <- flips_sig[order(-flips_sig$abs_delta), , drop = FALSE]
  }

  # Published 4 DEGs cross-check: MYO16, ZYG11A, RNASET2, HBA2
  pub_genes <- c("MYO16", "ZYG11A", "RNASET2", "HBA2")
  pub_df <- df[df$gene %in% pub_genes, , drop = FALSE]
  if (nrow(pub_df) > 0) {
    pub_df$wilcox_auc <- sapply(pub_df$gene, calc_auc)
  }

  sig_df <- df[df$sig05, , drop = FALSE]
  cat(sprintf("n_tested=%d | n_replaced=%d (diff_cts=%d) | n_sig05=%d | n_sig05_lfc06=%d | flips_all=%d | flips_sig05=%d | shift>=1_sig05=%d | max|d|_sig=%.4f\n",
      nrow(df), sum(df$replaced), n_diff_counts, sum(df$sig05), sum(df$sig05_lfc),
      sum(df$flip), nrow(flips_sig), sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
      if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0))

  cat("Published 4 DEGs (MYO16, ZYG11A, RNASET2, HBA2):\n")
  print(pub_df[, c("gene", "baseMean", "wald_stat", "padj", "buggy_lfc", "fixed_lfc", "abs_delta", "replaced", "voom_lfc", "wilcox_auc")])
  if (nrow(sig_df) > 0) {
    cat("All padj<0.05 genes:\n")
    sig_ord <- sig_df[order(sig_df$padj), ]
    print(head(sig_ord[, c("gene", "baseMean", "wald_lfc", "wald_stat", "padj", "buggy_lfc", "fixed_lfc", "abs_delta", "replaced", "flip", "voom_lfc")], 25))
  }
  if (nrow(flips_sig) > 0) {
    cat("Flipped padj<0.05 genes:\n")
    print(flips_sig[, c("gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "voom_agree_fixed", "wilcox_auc", "auc_agree_fixed")])
  }

  list(
    arm = label,
    filter = filter_desc,
    n_samples = ncol(cts_in),
    cell_sizes = as.list(table(meta_in$genotype)),
    n_replaceable = sum(meta_in$genotype == "WT"),
    n_tested = nrow(df),
    n_replaced = sum(df$replaced),
    n_sig05 = sum(df$sig05),
    n_sig05_lfc06_buggy = sum(df$sig05_lfc),
    n_sig05_lfc06_fixed = sum(df$sig05 & !is.na(df$fixed_lfc) & abs(df$fixed_lfc) > lfc_thresh),
    n_flips_all = sum(df$flip),
    n_flips_sig05 = nrow(flips_sig),
    n_shift1_sig05 = sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig05 = if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
    voom_agree_n = if (nrow(flips_sig) > 0) sum(flips_sig$voom_agree_fixed, na.rm = TRUE) else 0,
    auc_agree_n  = if (nrow(flips_sig) > 0) sum(flips_sig$auc_agree_fixed, na.rm = TRUE) else 0,
    published_4_degs = pub_df,
    flipped_sig05_genes = flips_sig
  )
}

# Primary: unfiltered (or rowSums > 0) and standard rowSums >= 10 sensitivity to check exact match to published 4 DEGs
arm_all <- run_arm(cts[rowSums(cts) > 0, ], meta, "primary_nonzero", "rowSums(cts) > 0")
arm_f10 <- run_arm(cts[rowSums(cts) >= 10, ], meta, "sens_rowSums10", "rowSums(cts) >= 10")
arm_f10_6 <- run_arm(cts[rowSums(cts >= 10) >= 6, ], meta, "sens_10in6", "rowSums(cts >= 10) >= 6")

out <- list(
  pmcid = "PMC13302798",
  accession = "E-MTAB-16818",
  arms = list(primary_nonzero = arm_all, sens_rowSums10 = arm_f10, sens_10in6 = arm_f10_6)
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved:", out_json, "\n")
