#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8026135)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8026135
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 apeglm Cook's-Replacement Split-Brain Audit Replay
# Paper:   PMC8026135 | DOI: 10.1126/sciadv.abe8978
# Authors: Herrero-Navarro et al. (2021), Science Advances 7(15): eabe8978
# Title:   Astrocytes and neurons share region-specific transcriptional
#          signatures that confer regional identity to neuronal reprogramming
# Data:    GEO GSE135602 (GSE135602_RAW.tar; 17 raw integer gene count files:
#          13 Thalamus astrocytes [5 dLG + 4 MGv + 4 VPM] vs 4 Cortex S1 astrocytes)
# Design:  ~ region  (Thalamus n=13 vs Cortex n=4; ref = Cortex)
# Methods: DESeq2 + lfcShrink(type="apeglm"); published threshold padj < 0.1
#          (also evaluated at standard padj < 0.05); paper reports 1,675 As-Th
#          and 1,287 As-Ctx DEGs (total 2,962 at padj < 0.1, Table S1).
# Fix:     dds_rep <- dds; if ("replaceCounts" %in% assayNames(dds_rep))
#            counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8026135", "gse135602")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8026135", "replay_PMC8026135_results.json")

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | edgeR %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"),
            packageVersion("limma"), packageVersion("edgeR")))

files <- sort(list.files(data_dir, pattern = "\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(files) == 17L)

# Read and assemble integer count matrix
read_one <- function(fp) {
  df <- read.table(gzfile(fp), header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
  if (ncol(df) == 1L) {
    # Header line has only sample name, data lines have gene_id \t count
    con <- gzfile(fp, "rt")
    sname <- trimws(readLines(con, n = 1L))
    close(con)
    df <- read.table(gzfile(fp), skip = 1L, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
    colnames(df) <- c("gene", sname)
  } else {
    colnames(df)[1] <- "gene"
  }
  df
}

dfs <- lapply(files, read_one)
genes <- dfs[[1]]$gene
stopifnot(all(vapply(dfs, function(d) identical(d$gene, genes), logical(1))))

cts <- do.call(cbind, lapply(dfs, function(d) as.integer(d[[2]])))
rownames(cts) <- genes
colnames(cts) <- vapply(dfs, function(d) colnames(d)[2], character(1))

# Exclude HTSeq summary rows if present
keep_rows <- !grepl("^__", rownames(cts))
cts <- cts[keep_rows, , drop = FALSE]

region <- ifelse(grepl("^CX", colnames(cts)), "Cortex", "Thalamus")
subregion <- sub("[a-z]$", "", colnames(cts))
coldata <- data.frame(
  sample = colnames(cts),
  region = relevel(factor(region), ref = "Cortex"),
  subregion = factor(subregion),
  row.names = colnames(cts),
  stringsAsFactors = FALSE
)
cat("Sample counts by region:\n")
print(table(coldata$region))
print(table(coldata$subregion))

dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ region)
dds <- suppressMessages(DESeq(dds))

has_rep <- "replaceCounts" %in% assayNames(dds)
replaced_flag <- if (has_rep) {
  rowSums(counts(dds, normalized = FALSE) != counts(dds, replaced = TRUE)) > 0
} else {
  rep(FALSE, nrow(dds))
}

coef_name <- "region_Thalamus_vs_Cortex"
stopifnot(coef_name %in% resultsNames(dds))

res_unshrunk <- results(dds, name = coef_name)
res_buggy <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

dds_rep <- dds
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

# Comparators: limma-voom and Wilcoxon AUC on counts(dds, normalized = TRUE)
keep_v <- rowSums(cts > 0) > 0
dge <- DGEList(counts = cts[keep_v, , drop = FALSE])
dge <- calcNormFactors(dge)
mm <- model.matrix(~ region, data = coldata)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_lfc <- rep(NA_real_, nrow(cts))
names(voom_lfc) <- rownames(cts)
voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, ncol(mm)]

norm_cts <- counts(dds, normalized = TRUE)
idx1 <- which(coldata$region == "Thalamus")
idx0 <- which(coldata$region == "Cortex")
n1 <- length(idx1); n0 <- length(idx0)
sub_mat <- norm_cts[, c(idx1, idx0), drop = FALSE]
wilcox_auc <- apply(sub_mat, 1, function(x) {
  r <- rank(x)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
})

# Assemble full comparison table
df <- data.frame(
  gene = rownames(cts),
  baseMean = res_unshrunk$baseMean,
  unshrunk_lfc = res_unshrunk$log2FoldChange,
  padj = res_unshrunk$padj,
  buggy_lfc = res_buggy$log2FoldChange,
  buggy_se = res_buggy$lfcSE,
  fixed_lfc = res_fixed$log2FoldChange,
  fixed_se = res_fixed$lfcSE,
  delta_lfc = res_fixed$log2FoldChange - res_buggy$log2FoldChange,
  abs_delta = abs(res_fixed$log2FoldChange - res_buggy$log2FoldChange),
  replaced = replaced_flag,
  voom_lfc = voom_lfc,
  wilcox_auc = wilcox_auc,
  stringsAsFactors = FALSE
)

valid <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sign_flip <- valid & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
df$sig05 <- !is.na(df$padj) & df$padj < 0.05
df$sig10 <- !is.na(df$padj) & df$padj < 0.10

# Cross-check paper's published DEG counts (padj < 0.10, |LFC| > 0)
n_th_pub_buggy <- sum(df$sig10 & df$buggy_lfc > 0, na.rm = TRUE)
n_cx_pub_buggy <- sum(df$sig10 & df$buggy_lfc < 0, na.rm = TRUE)
n_th_pub_unshrunk <- sum(df$sig10 & df$unshrunk_lfc > 0, na.rm = TRUE)
n_cx_pub_unshrunk <- sum(df$sig10 & df$unshrunk_lfc < 0, na.rm = TRUE)
cat(sprintf("Cross-check (padj<0.1): published=1675 Th / 1287 Ctx (2962); replay buggy=%d Th / %d Ctx (%d); unshrunk=%d Th / %d Ctx\n",
            n_th_pub_buggy, n_cx_pub_buggy, n_th_pub_buggy + n_cx_pub_buggy,
            n_th_pub_unshrunk, n_cx_pub_unshrunk))

summarize_flips <- function(mask_sig, label) {
  fl <- df[df$sign_flip & mask_sig, , drop = FALSE]
  fl <- fl[order(-fl$abs_delta), , drop = FALSE]
  voom_ok <- !is.na(fl$voom_lfc) & (fl$voom_lfc != 0)
  voom_fixed <- sum(sign(fl$voom_lfc[voom_ok]) == sign(fl$fixed_lfc[voom_ok]))
  wilc_ok <- !is.na(fl$wilcox_auc) & (fl$wilcox_auc != 0.5)
  wilc_fixed <- sum(sign(fl$wilcox_auc[wilc_ok] - 0.5) == sign(fl$fixed_lfc[wilc_ok]))
  sig_all <- df[mask_sig & valid, , drop = FALSE]
  list(
    threshold = label,
    n_genes_tested = sum(!is.na(df$padj)),
    n_sig = nrow(sig_all),
    n_replaced = sum(df$replaced),
    n_replaced_sig = sum(df$replaced & mask_sig),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = nrow(fl),
    n_sig_delta_ge_1 = sum(sig_all$abs_delta >= 1.0),
    max_abs_delta_sig = if (nrow(sig_all) > 0) max(sig_all$abs_delta) else 0,
    voom_fixed = voom_fixed,
    voom_total = sum(voom_ok),
    wilcox_fixed = wilc_fixed,
    wilcox_total = sum(wilc_ok),
    top_sig_flips = if (nrow(fl) > 0) head(fl, 15) else list()
  )
}

s05 <- summarize_flips(df$sig05, "padj<0.05")
s10 <- summarize_flips(df$sig10, "padj<0.10")

cat(sprintf("\n=== PMC8026135 SUMMARY (Thalamus n=13 vs Cortex n=4) ===\n"))
cat(sprintf("padj<0.05: tested=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
            s05$n_genes_tested, s05$n_replaced, s05$n_replaced_sig, s05$n_total_flips,
            s05$n_sig_flips, s05$n_sig_delta_ge_1, s05$max_abs_delta_sig,
            s05$voom_fixed, s05$voom_total, s05$wilcox_fixed, s05$wilcox_total))
cat(sprintf("padj<0.10: tested=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
            s10$n_genes_tested, s10$n_replaced, s10$n_replaced_sig, s10$n_total_flips,
            s10$n_sig_flips, s10$n_sig_delta_ge_1, s10$max_abs_delta_sig,
            s10$voom_fixed, s10$voom_total, s10$wilcox_fixed, s10$wilcox_total))

if (s05$n_sig_flips > 0) {
  cat("\nTop sig05 flips:\n")
  print(s05$top_sig_flips[, c("gene", "padj", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "voom_lfc", "wilcox_auc", "replaced")])
}
if (s10$n_sig_flips > s05$n_sig_flips) {
  cat("\nTop sig10 flips:\n")
  print(s10$top_sig_flips[, c("gene", "padj", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "voom_lfc", "wilcox_auc", "replaced")])
}

# Also print top replaced significant genes even if shift-only
rep_sig <- df[df$replaced & df$sig05, , drop = FALSE]
rep_sig <- rep_sig[order(-rep_sig$abs_delta), , drop = FALSE]
if (nrow(rep_sig) > 0) {
  cat("\nTop replaced sig05 genes by |delta_lfc|:\n")
  print(head(rep_sig[, c("gene", "padj", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "voom_lfc", "wilcox_auc")], 10))
}

out <- list(
  pmcid = "PMC8026135",
  doi = "10.1126/sciadv.abe8978",
  accession = "GSE135602",
  design = "~ region",
  primary_contrast = "Thalamus_vs_Cortex (n=13 vs n=4)",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  published_crosscheck = list(
    paper_reported_padj10_Th = 1675L,
    paper_reported_padj10_Ctx = 1287L,
    replay_padj10_Th_buggy = n_th_pub_buggy,
    replay_padj10_Ctx_buggy = n_cx_pub_buggy,
    replay_padj10_Th_unshrunk = n_th_pub_unshrunk,
    replay_padj10_Ctx_unshrunk = n_cx_pub_unshrunk
  ),
  sig05_summary = s05,
  sig10_summary = s10,
  top_replaced_sig05 = if (nrow(rep_sig) > 0) head(rep_sig, 15) else list()
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("Wrote %s\n", out_json))
