#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9719521)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9719521
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC9719521 (DOI: 10.1038/s41467-022-35076-w)
# Journal:  Nature Communications (2022-12-03)
# Title:    Framework for genome-wide nucleosome profiling from cell-free DNA
#           (Griffin)
# Data:     Author GitHub repo github.com/adoebley/Griffin_analyses
#           sites/TCGA_ATAC/ER_differential/all_sites/BRCA_peak_counts_for_DEseq2.txt
#           sites/TCGA_ATAC/ER_differential/all_sites/labels_for_DEseq2.txt
#           Published results: ER_diff_DEseq2_results.txt
# Cohort:   TCGA-BRCA ATAC-seq: 44 ER_pos vs 15 ER_neg breast tumors (N=59)
# Design:   ~ status (exact verbatim runDEseq2.R from author repo)
# Shrink:   DESeq2::lfcShrink(dds, coef=2, type="apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

cat(sprintf("DESeq2=%s apeglm=%s limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9719521"))
site_dir <- if (file.exists(file.path(data_dir, "BRCA_peak_counts_for_DEseq2.txt"))) {
  data_dir
} else {
  file.path(Sys.getenv("REPO_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9719521")),
            "sites/TCGA_ATAC/ER_differential/all_sites")
}
out_dir <- data_dir

# Exact verbatim loading from author's scripts/runDEseq2.R
counts_mat <- as.matrix(read.table(file.path(site_dir, "BRCA_peak_counts_for_DEseq2.txt"),
                                   header = TRUE, row.names = 1))
storage.mode(counts_mat) <- "integer"
status <- factor(read.table(file.path(site_dir, "labels_for_DEseq2.txt"))$V1)
cat("Group sizes:\n")
print(table(status))
cat(sprintf("Peaks: %d, Samples: %d\n", nrow(counts_mat), ncol(counts_mat)))

dds <- DESeqDataSetFromMatrix(counts_mat, DataFrame(status), ~ status)
dds <- DESeq(dds)
res_unshrunk <- results(dds)
coef_name <- resultsNames(dds)[2]
cat("Coef[2]:", coef_name, "\n")

# Buggy default lfcShrink (exact verbatim call from author's runDEseq2.R)
res_buggy <- lfcShrink(dds, coef = 2, type = "apeglm", quiet = TRUE)

# Fixed lfcShrink (using Cook's-replaced counts)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_rep, coef = 2, type = "apeglm", quiet = TRUE)

replaced_flag <- mcols(dds)$replace
replaced_flag[is.na(replaced_flag)] <- FALSE
n_replaced <- sum(replaced_flag)

# Cross-check against published ER_diff_DEseq2_results.txt in author repo
pub <- read.table(file.path(site_dir, "ER_diff_DEseq2_results.txt"), header = TRUE, row.names = 1)
common <- intersect(rownames(pub), rownames(res_buggy))
pub_bug_cor <- cor(pub[common, "log2FoldChange"], res_buggy[common, "log2FoldChange"], use = "complete.obs")
pub_fix_cor <- cor(pub[common, "log2FoldChange"], res_fixed[common, "log2FoldChange"], use = "complete.obs")
pub_bug_maxdiff <- max(abs(pub[common, "log2FoldChange"] - res_buggy[common, "log2FoldChange"]), na.rm = TRUE)
pub_fix_maxdiff <- max(abs(pub[common, "log2FoldChange"] - res_fixed[common, "log2FoldChange"]), na.rm = TRUE)

# Comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
dge <- DGEList(counts = counts_mat)
dge <- calcNormFactors(dge)
mm <- model.matrix(~ status)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_lfc <- fit$coefficients[, 2]

norm_cts <- counts(dds, normalized = TRUE)
idx_pos <- which(status == levels(status)[2])
idx_neg <- which(status == levels(status)[1])
wilcox_auc_sign <- function(g) {
  x <- norm_cts[g, idx_pos]
  y <- norm_cts[g, idx_neg]
  r <- rank(c(x, y))
  u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
  auc <- u / (length(x) * length(y))
  sign(auc - 0.5)
}

padj <- res_unshrunk$padj
lfc_bug <- res_buggy$log2FoldChange
lfc_fix <- res_fixed$log2FoldChange
delta <- lfc_fix - lfc_bug

tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
sig <- tested & (padj < 0.05)
sig_paper <- tested & (padj < 5e-4)
total_flips <- tested & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
sig_flips <- sig & total_flips
sig_delta_ge_1 <- sig & (abs(delta) >= 1)

sig_flip_idx <- which(sig_flips)
voom_fixed <- 0L; voom_total <- 0L
wilcox_fixed <- 0L; wilcox_total <- 0L
top_flips <- list()

if (length(sig_flip_idx) > 0) {
  ord <- sig_flip_idx[order(-abs(delta[sig_flip_idx]))]
  for (i in ord) {
    vs <- sign(voom_lfc[i])
    if (!is.na(vs) && vs != 0) {
      voom_total <- voom_total + 1L
      if (vs == sign(lfc_fix[i])) voom_fixed <- voom_fixed + 1L
    }
    ws <- wilcox_auc_sign(i)
    if (!is.na(ws) && ws != 0) {
      wilcox_total <- wilcox_total + 1L
      if (ws == sign(lfc_fix[i])) wilcox_fixed <- wilcox_fixed + 1L
    }
  }
  for (i in head(ord, 15)) {
    g <- rownames(counts_mat)[i]
    top_flips[[length(top_flips) + 1]] <- list(
      gene = g,
      baseMean = unname(res_unshrunk$baseMean[i]),
      padj = unname(padj[i]),
      unshrunk_lfc = unname(res_unshrunk$log2FoldChange[i]),
      pub_lfc = if (g %in% rownames(pub)) unname(pub[g, "log2FoldChange"]) else NA,
      buggy_lfc = unname(lfc_bug[i]),
      fixed_lfc = unname(lfc_fix[i]),
      delta_lfc = unname(delta[i]),
      voom_lfc = unname(voom_lfc[i]),
      wilcox_sign = wilcox_auc_sign(i)
    )
  }
}

out <- list(
  pmcid = "PMC9719521",
  primary_contrast = sprintf("%s (44 ER_pos vs 15 ER_neg TCGA-BRCA ATAC-seq peaks)", coef_name),
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_input = nrow(counts_mat),
  n_genes_tested = sum(tested),
  n_replaced = n_replaced,
  n_total_flips = sum(total_flips),
  n_sig_flips = sum(sig_flips),
  n_sig_flips_paper_5e4 = sum(sig_paper & total_flips),
  n_sig_delta_ge_1 = sum(sig_delta_ge_1),
  max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
  max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
  voom_fixed = voom_fixed,
  voom_total = voom_total,
  wilcox_fixed = wilcox_fixed,
  wilcox_total = wilcox_total,
  pub_table_check = list(
    n_common = length(common),
    cor_pub_vs_buggy = pub_bug_cor,
    cor_pub_vs_fixed = pub_fix_cor,
    max_abs_diff_pub_vs_buggy = pub_bug_maxdiff,
    max_abs_diff_pub_vs_fixed = pub_fix_maxdiff
  ),
  top_sig_flips = top_flips
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(out_dir, "replay_summary.json"))
