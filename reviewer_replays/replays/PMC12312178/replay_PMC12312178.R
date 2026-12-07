#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12312178)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12312178
# ---------------------------------------------------------------------------
# Standalone replay script for PMC12312178 (bioRxiv 2025, 10.1101/2025.07.11.663903)
# Cohort: Sun et al. 2021 TFE3-tRCC (GSE167573: 63 TFE3-tRCC tumors vs 14 adjacent normals)
# Exact PMC12312178 Methods:
#   - Filter: fewer than 9 zero-count samples (rowSums(counts == 0) < 9) AND mean count >= 10
#   - DESeq2 Wald test (~ condition, tRCC vs Normal), BH FDR < 0.05
#   - lfcShrink(..., type = "apeglm") for downstream gene ranking
# Usage: Rscript replay_PMC12312178.R [data_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12312178")
}

mat_path <- file.path(data_dir, "GSE167573_Processed_normalized_count_matrix.txt.gz")
stopifnot(file.exists(mat_path))

cat("Loading GSE167573 normalized count matrix from:", mat_path, "\n")
df <- read.delim(gzfile(mat_path), check.names = FALSE, stringsAsFactors = FALSE)
genes <- make.unique(as.character(df[[1]]))
M <- as.matrix(df[, -1, drop = FALSE])
storage.mode(M) <- "double"
rownames(M) <- genes
cat(sprintf("Loaded matrix: %d genes x %d samples\n", nrow(M), ncol(M)))

# Exact lossless integer recovery from DESeq2 size-factor-normalized counts (4-decimal output)
counts_int <- matrix(0L, nrow = nrow(M), ncol = ncol(M), dimnames = dimnames(M))
sf_recovered <- numeric(ncol(M))
names(sf_recovered) <- colnames(M)
max_col_err <- numeric(ncol(M))

for (j in seq_len(ncol(M))) {
  col <- M[, j]
  pos <- col[col > 0]
  u <- min(pos)
  for (thresh in c(20, 100, 1000, 10000, 1e9)) {
    sub <- pos[pos < thresh * u]
    if (length(sub) < 5) next
    k <- round(sub / u)
    mask <- (k >= 1) & (abs(sub / u - k) < 0.1)
    if (sum(mask) >= 5) {
      u <- sum(sub[mask] * k[mask]) / sum(k[mask]^2)
    }
  }
  k_all <- round(col / u)
  max_col_err[j] <- max(abs(round(k_all * u, 4) - col))
  counts_int[, j] <- as.integer(k_all)
  sf_recovered[j] <- 1 / u
}

# Cross-verify size factors via DESeq2::estimateSizeFactorsForMatrix
sf_deseq <- estimateSizeFactorsForMatrix(counts_int)
sf_cor <- cor(sf_recovered, sf_deseq)
max_norm_diff <- max(abs(round(sweep(counts_int, 2, sf_deseq, "/"), 4) - M))
cat(sprintf(
  "Lossless recovery check: max_col_err=%.6f (<=0.0005 in %d/%d cols), sf_cor=%.10f, max_deseq_norm_diff=%.6f\n",
  max(max_col_err), sum(max_col_err <= 0.0005), ncol(M), sf_cor, max_norm_diff
))

# Sample groups: TFE3-N-* = Normal (14), TFE3-<num> = tRCC (63)
is_normal <- grepl("^TFE3-N-", colnames(counts_int))
coldata <- data.frame(
  sample = colnames(counts_int),
  condition = factor(ifelse(is_normal, "Normal", "tRCC"), levels = c("Normal", "tRCC")),
  row.names = colnames(counts_int)
)
print(table(coldata$condition))

# Exact PMC12312178 filter: < 9 zero-count samples AND mean count >= 10
keep <- (rowSums(counts_int == 0L) < 9L) & (rowMeans(counts_int) >= 10)
counts_filt <- counts_int[keep, , drop = FALSE]
cat(sprintf("Genes after PMC12312178 filter (<9 zeros & mean>=10): %d / %d\n", nrow(counts_filt), nrow(counts_int)))

dds <- DESeqDataSetFromMatrix(countData = counts_filt, colData = coldata, design = ~ condition)
dds <- DESeq(dds)

coef_name <- "condition_tRCC_vs_Normal"
stopifnot(coef_name %in% resultsNames(dds))

res_mle <- results(dds, name = coef_name)
cat("Running buggy lfcShrink(type='apeglm')...\n")
res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

cat("Running fixed lfcShrink(type='apeglm') with replaced counts...\n")
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

# Replaced gene indices
replaced_flag <- mcols(dds)$replace
if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
replaced_flag[is.na(replaced_flag)] <- FALSE

# Exact cell count of replaced entries if replaceCounts assay exists
n_replaced_entries <- if ("replaceCounts" %in% assayNames(dds)) {
  sum(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE))
} else 0L

# limma-voom independent check
dge <- DGEList(counts = counts_filt)
dge <- calcNormFactors(dge)
design_mat <- model.matrix(~ condition, data = coldata)
v <- voom(dge, design_mat, plot = FALSE)
fit <- eBayes(lmFit(v, design_mat))
tt_voom <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
voom_lfc <- tt_voom[rownames(dds), "logFC"]

# Wilcoxon AUC on DESeq2 normalized counts (replaced=FALSE, standard normalized counts)
norm_counts <- counts(dds, normalized = TRUE)
idx_case <- which(coldata$condition == "tRCC")
idx_ctrl <- which(coldata$condition == "Normal")
calc_auc <- function(x) {
  r <- rank(x)
  u <- sum(r[idx_case]) - length(idx_case) * (length(idx_case) + 1) / 2
  u / (length(idx_case) * length(idx_ctrl))
}

# Build comparison table
b_lfc <- res_buggy$log2FoldChange
f_lfc <- res_fixed$log2FoldChange
m_lfc <- res_mle$log2FoldChange
padj <- res_mle$padj
delta <- f_lfc - b_lfc

valid <- !is.na(b_lfc) & !is.na(f_lfc)
sig <- valid & !is.na(padj) & (padj < 0.05)
total_flips_idx <- which(valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0))
sig_flips_idx <- which(sig & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0))
sig_d1_idx <- which(sig & (abs(delta) >= 1.0))

# Compute Wilcoxon AUC for all sig_flips + top delta genes
eval_idx <- unique(c(sig_flips_idx, sig_d1_idx))
auc_map <- setNames(rep(NA_real_, length(eval_idx)), rownames(dds)[eval_idx])
for (i in eval_idx) {
  auc_map[rownames(dds)[i]] <- calc_auc(norm_counts[i, ])
}

sig_flips_df <- if (length(sig_flips_idx) > 0) {
  ord <- sig_flips_idx[order(-abs(delta[sig_flips_idx]))]
  data.frame(
    gene = rownames(dds)[ord],
    baseMean = round(res_mle$baseMean[ord], 2),
    padj = signif(padj[ord], 4),
    mle_lfc = round(m_lfc[ord], 4),
    buggy_lfc = round(b_lfc[ord], 4),
    fixed_lfc = round(f_lfc[ord], 4),
    delta = round(delta[ord], 4),
    replaced = replaced_flag[ord],
    voom_lfc = round(voom_lfc[ord], 4),
    voom_agrees_fixed = sign(voom_lfc[ord]) == sign(f_lfc[ord]),
    wilcox_auc = round(unname(auc_map[rownames(dds)[ord]]), 4),
    wilcox_agrees_fixed = ((unname(auc_map[rownames(dds)[ord]]) > 0.5) & (f_lfc[ord] > 0)) |
                          ((unname(auc_map[rownames(dds)[ord]]) < 0.5) & (f_lfc[ord] < 0)),
    stringsAsFactors = FALSE
  )
} else data.frame()

top_sig_delta_idx <- which(sig & abs(delta) > 0.01)
top_sig_delta_df <- if (length(top_sig_delta_idx) > 0) {
  ord <- head(top_sig_delta_idx[order(-abs(delta[top_sig_delta_idx]))], 25)
  data.frame(
    gene = rownames(dds)[ord],
    baseMean = round(res_mle$baseMean[ord], 2),
    padj = signif(padj[ord], 4),
    mle_lfc = round(m_lfc[ord], 4),
    buggy_lfc = round(b_lfc[ord], 4),
    fixed_lfc = round(f_lfc[ord], 4),
    delta = round(delta[ord], 4),
    replaced = replaced_flag[ord],
    voom_lfc = round(voom_lfc[ord], 4),
    stringsAsFactors = FALSE
  )
} else data.frame()

# Check key paper genes (CDK4/6, CCND1-3, CDKN2A, TFE3, E2F)
key_genes <- intersect(c("CCND1", "CCND2", "CCND3", "CDK4", "CDK6", "CDKN2A", "TFE3", "E2F1", "E2F2", "MKI67"), rownames(dds))
key_df <- data.frame(
  gene = key_genes,
  padj = signif(padj[match(key_genes, rownames(dds))], 4),
  mle_lfc = round(m_lfc[match(key_genes, rownames(dds))], 4),
  buggy_lfc = round(b_lfc[match(key_genes, rownames(dds))], 4),
  fixed_lfc = round(f_lfc[match(key_genes, rownames(dds))], 4),
  delta = round(delta[match(key_genes, rownames(dds))], 4),
  replaced = replaced_flag[match(key_genes, rownames(dds))],
  stringsAsFactors = FALSE
)

voom_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L
max_abs_delta_sig <- if (any(sig)) max(abs(delta[sig]), na.rm = TRUE) else 0

cat(sprintf(
  "\n=== SUMMARY PMC12312178 (Sun et al. GSE167573: 63 tRCC vs 14 Normal) ===\n"
))
cat(sprintf(
  "n_tested=%d | n_replaced=%d (entries=%d) | n_sig=%d | n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f\n",
  sum(valid), sum(replaced_flag), n_replaced_entries, sum(sig),
  length(total_flips_idx), length(sig_flips_idx), length(sig_d1_idx), max_abs_delta_sig
))
if (nrow(sig_flips_df) > 0) {
  cat(sprintf("voom_agree=%d/%d | wilcox_agree=%d/%d\n",
              voom_agree_n, nrow(sig_flips_df), wilcox_agree_n, nrow(sig_flips_df)))
  print(head(sig_flips_df, 20))
}

out <- list(
  pmcid = "PMC12312178",
  cohort = "Sun et al. 2021 GSE167573 (63 TFE3-tRCC vs 14 adjacent normal)",
  design = "~ condition",
  shrinkage = "apeglm",
  lossless_recovery = list(
    n_samples = ncol(M),
    n_genes_raw = nrow(M),
    max_col_err = max(max_col_err),
    sf_deseq_cor = sf_cor,
    max_deseq_norm_diff = max_norm_diff
  ),
  n_case = length(idx_case),
  n_ctrl = length(idx_ctrl),
  n_genes_tested = sum(valid),
  n_sig = sum(sig),
  n_replaced = sum(replaced_flag),
  n_replaced_entries = n_replaced_entries,
  n_total_flips = length(total_flips_idx),
  n_sig_flips = length(sig_flips_idx),
  n_sig_delta_ge_1 = length(sig_d1_idx),
  max_abs_delta_sig = round(max_abs_delta_sig, 4),
  voom_agree_sig_flips = voom_agree_n,
  wilcox_agree_sig_flips = wilcox_agree_n,
  sig_flips = sig_flips_df,
  top_sig_deltas = top_sig_delta_df,
  key_paper_genes = key_df
)

out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_path, "\n")
