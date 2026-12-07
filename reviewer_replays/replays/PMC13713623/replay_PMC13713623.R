#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13713623)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13713623
# ---------------------------------------------------------------------------
# Standalone replay for PMC13713623 (Front Cell Dev Biol 2026)
# TCGA-THCA single-factor DESeq2 + lfcShrink(type="apeglm") comparing N1 vs N0 primary tumors
# Compares default buggy lfcShrink (unreplaced counts) vs fixed lfcShrink (replaced counts)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
rds_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "THCA_clean.rds")
clin_path <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13713623", "THCA_gdc_clinical.tsv")
out_json <- if (length(args) >= 3) args[3] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13713623", "replay_PMC13713623_out.json")

cat("=== PMC13713623 Replay: TCGA-THCA N1 vs N0 ===\n")
obj <- readRDS(rds_path)
clin <- read.delim(clin_path, stringsAsFactors = FALSE)

meta <- obj$sample_meta
# Keep primary tumors selected in THCA_clean.rds
keep_pt <- meta$stratum == "primary_tumour" & meta$selected
meta <- meta[keep_pt, , drop = FALSE]
counts_mat <- obj$counts[, keep_pt, drop = FALSE]

# Map GDC ajcc_pathologic_n by patient_id
clin_map <- setNames(clin$ajcc_pathologic_n, clin$patient_id)
meta$pathologic_n <- clin_map[meta$patient_id]
meta$nodal_group <- ifelse(meta$pathologic_n == "N0", "N0",
                    ifelse(meta$pathologic_n %in% c("N1", "N1a", "N1b"), "N1", NA))

keep_n <- !is.na(meta$nodal_group)
meta <- meta[keep_n, , drop = FALSE]
counts_mat <- counts_mat[, keep_n, drop = FALSE]
meta$nodal_group <- factor(meta$nodal_group, levels = c("N0", "N1"))

cat("Samples matched:\n")
print(table(meta$nodal_group))

# Standard pre-filter (>= 10 total counts across samples, standard DESeq2 workflow)
keep_genes <- rowSums(counts_mat) >= 10
counts_filt <- counts_mat[keep_genes, , drop = FALSE]
gene_info <- obj$gene_info[keep_genes, , drop = FALSE]
cat("Genes retained (rowSums >= 10):", nrow(counts_filt), "\n")

rownames(meta) <- colnames(counts_filt)
dds <- DESeqDataSetFromMatrix(
  countData = round(counts_filt),
  colData = meta,
  design = ~ nodal_group
)
dds <- DESeq(dds, quiet = TRUE)

res_mle <- results(dds, name = "nodal_group_N1_vs_N0")
coef_name <- "nodal_group_N1_vs_N0"

# Default (buggy): lfcShrink uses original unreplaced counts inside apeglm
res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

# Fixed: pass replaced counts into dds_rep so apeglm sees Cook's-replaced counts
dds_rep <- dds
counts(dds_rep) <- counts(dds, replaced = TRUE)
res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

# Identify Cook's-replaced genes
raw_c <- counts(dds, replaced = FALSE)
rep_c <- counts(dds, replaced = TRUE)
replaced_flag <- rowSums(raw_c != rep_c) > 0
n_replaced_cells <- sum(raw_c != rep_c)
n_replaced <- sum(replaced_flag)
cat("Replaced genes:", n_replaced, "| Replaced matrix cells:", n_replaced_cells, "\n")

df <- data.frame(
  gene_id = rownames(dds),
  gene_name = gene_info$gene_name,
  gene_type = gene_info$gene_type,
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

# Orthogonal verification: limma-voom + Wilcoxon rank-sum AUC on size-factor normalized counts
dge <- DGEList(counts = counts_filt)
dge <- calcNormFactors(dge)
design_mat <- model.matrix(~ nodal_group, data = meta)
v <- voom(dge, design_mat, plot = FALSE)
fit <- eBayes(lmFit(v, design_mat))
voom_lfc <- fit$coefficients[, "nodal_groupN1"]
df$voom_lfc <- voom_lfc[df$gene_id]

norm_c <- counts(dds, normalized = TRUE)
idx_n0 <- which(meta$nodal_group == "N0")
idx_n1 <- which(meta$nodal_group == "N1")

sig_flips <- df[df$is_sig_flip, , drop = FALSE]
if (nrow(sig_flips) > 0) {
  aucs <- sapply(sig_flips$gene_id, function(g) {
    x0 <- norm_c[g, idx_n0]
    x1 <- norm_c[g, idx_n1]
    r <- rank(c(x0, x1))
    u <- sum(r[(length(x0) + 1):length(r)]) - length(x1) * (length(x1) + 1) / 2
    u / (length(x0) * length(x1))
  })
  sig_flips$wilcox_auc <- aucs
  sig_flips$voom_agrees_fixed <- sign(sig_flips$voom_lfc) == sign(sig_flips$lfc_fixed)
  sig_flips$auc_agrees_fixed <- ifelse(sig_flips$lfc_fixed > 0, sig_flips$wilcox_auc > 0.5, sig_flips$wilcox_auc < 0.5)
  sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
}

# Check CRABP1 headline gene
crabp1 <- df[df$gene_name == "CRABP1", , drop = FALSE]
cat("\nHeadline gene CRABP1:\n")
print(crabp1[, c("gene_id", "gene_name", "baseMean", "mle_lfc", "lfc_buggy", "lfc_fixed", "padj", "replaced")])

summary_out <- list(
  pmcid = "PMC13713623",
  contrast = "TCGA-THCA primary tumors: N1 vs N0 (single-factor ~ nodal_group)",
  n_N0 = sum(meta$nodal_group == "N0"),
  n_N1 = sum(meta$nodal_group == "N1"),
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
  crabp1 = if (nrow(crabp1) > 0) as.list(crabp1[1, c("gene_id","gene_name","mle_lfc","lfc_buggy","lfc_fixed","padj","replaced")]) else NULL,
  top_sig_flips = if (nrow(sig_flips) > 0) head(sig_flips[, c("gene_id","gene_name","gene_type","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","auc_agrees_fixed")], 15) else list()
)

cat("\n=== SUMMARY PMC13713623 ===\n")
cat(sprintf("N0=%d, N1=%d | tested=%d | replaced=%d | total_flips=%d | sig05_flips=%d (|LFC|>1: %d) | sig_delta>=1=%d | max|d|_sig=%.4f | voom=%d/%d | AUC=%d/%d\n",
  summary_out$n_N0, summary_out$n_N1, summary_out$n_genes_tested, summary_out$n_replaced,
  summary_out$n_total_flips, summary_out$n_sig_flips, summary_out$n_sig_deg_flips_lfc1,
  summary_out$n_sig_delta_ge_1, summary_out$max_abs_delta_sig,
  summary_out$voom_agree_n, summary_out$n_sig_flips,
  summary_out$wilcox_auc_agree_n, summary_out$n_sig_flips))

if (nrow(sig_flips) > 0) {
  cat("\nTop 10 sig05 flips:\n")
  print(head(sig_flips[, c("gene_name","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc")], 10), row.names = FALSE)
}

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote", out_json, "\n")
