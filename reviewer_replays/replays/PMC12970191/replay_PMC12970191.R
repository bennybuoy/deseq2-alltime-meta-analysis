#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12970191)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12970191
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12970191")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_result.json")

# NCBI GEO precomputed raw integer counts for GSE183464 (GEO RAW.tar contains only FPKM floats)
cnt_path <- file.path(data_dir, "GSE183464_raw_counts_GRCh38.p13_NCBI.tsv.gz")
raw <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(raw[[1]])
cts <- as.matrix(raw[, -1, drop = FALSE])
rownames(cts) <- gene_ids
storage.mode(cts) <- "integer"

# Verify sample order from GSE183464_series_matrix.txt.gz:
# GSM5557972..GSM5557978 = AAA1..AAA7 (n=7)
# GSM5557979..GSM5557985 = control1..control7 (n=7)
aaa_gsms <- paste0("GSM", 5557972:5557978)
ctrl_gsms <- paste0("GSM", 5557979:5557985)
stopifnot(all(c(aaa_gsms, ctrl_gsms) %in% colnames(cts)))
cts <- cts[, c(ctrl_gsms, aaa_gsms)]

coldata <- data.frame(
  sample = c(ctrl_gsms, aaa_gsms),
  condition = factor(c(rep("control", 7), rep("AAA", 7)), levels = c("control", "AAA")),
  row.names = c(ctrl_gsms, aaa_gsms)
)

# Methods: "Low-count genes were filtered, normalization and dispersion estimation were carried out with DESeq2, and log2 fold changes were shrunk with apeglm. Significance was defined as FDR less than 0.05 and absolute log2 fold change greater than one."
# Standard filter: rowSums >= 10
keep <- rowSums(cts) >= 10
cts_use <- cts[keep, , drop = FALSE]

dds <- DESeqDataSetFromMatrix(countData = cts_use, colData = coldata, design = ~ condition)
dds <- DESeq(dds)

res_unshrunk <- results(dds, name = "condition_AAA_vs_control", alpha = 0.05)
res_buggy <- lfcShrink(dds, coef = "condition_AAA_vs_control", type = "apeglm", quiet = TRUE)

dds_rep <- dds
counts(dds_rep) <- counts(dds, replaced = TRUE)
res_fixed <- lfcShrink(dds_rep, coef = "condition_AAA_vs_control", type = "apeglm", quiet = TRUE)

replaced_flag <- mcols(dds)$replace
if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
replaced_flag[is.na(replaced_flag)] <- FALSE

df <- data.frame(
  gene_id = rownames(dds),
  baseMean = res_buggy$baseMean,
  unshrunk_lfc = res_unshrunk$log2FoldChange,
  wald_stat = res_unshrunk$stat,
  buggy_lfc = res_buggy$log2FoldChange,
  fixed_lfc = res_fixed$log2FoldChange,
  pvalue = res_buggy$pvalue,
  padj = res_buggy$padj,
  replaced = replaced_flag,
  stringsAsFactors = FALSE
)
df$delta <- df$fixed_lfc - df$buggy_lfc
df$abs_delta <- abs(df$delta)
df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) * sign(df$fixed_lfc) < 0)
df$sig05 <- !is.na(df$padj) & df$padj < 0.05

# limma-voom + Wilcoxon AUC
dge <- DGEList(counts = cts_use)
dge <- calcNormFactors(dge)
design <- model.matrix(~ condition, data = coldata)
v <- voom(dge, design, plot = FALSE)
fit <- eBayes(lmFit(v, design))
df$voom_lfc <- fit$coefficients[df$gene_id, "conditionAAA"]

norm_cts <- counts(dds, normalized = TRUE)
idx_ctrl <- which(coldata$condition == "control")
idx_aaa <- which(coldata$condition == "AAA")
calc_auc <- function(x) {
  r <- rank(x)
  n1 <- length(idx_aaa); n0 <- length(idx_ctrl)
  (sum(r[idx_aaa]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
df$wilcox_auc <- apply(norm_cts, 1, calc_auc)

sig_flips <- df[df$sig05 & df$sign_flip, ]
sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
voom_agree <- if (nrow(sig_flips) > 0) sum(sign(sig_flips$voom_lfc) == sign(sig_flips$fixed_lfc)) else 0L
auc_agree <- if (nrow(sig_flips) > 0) sum(sign(sig_flips$wilcox_auc - 0.5) == sign(sig_flips$fixed_lfc)) else 0L

# Check paper focus genes: NFS1 (Entrez 9054), IDH2 (Entrez 3418), SP2 (Entrez 6668)
focus <- df[df$gene_id %in% c("9054", "3418", "6668"), ]

cat("\n=== PMC12970191 (GSE183464) REPLAY SUMMARY ===\n")
cat("n_genes_tested:", nrow(df), "\n")
cat("n_replaced:", sum(df$replaced), "\n")
cat("n_total_flips:", sum(df$sign_flip), "\n")
cat("n_sig05_flips:", nrow(sig_flips), "\n")
cat("n_sig05_delta_ge_1:", sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE), "\n")
cat("max_abs_delta_sig05:", if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0, "\n")
cat("voom_agree:", voom_agree, "/", nrow(sig_flips), "\n")
cat("auc_agree:", auc_agree, "/", nrow(sig_flips), "\n")
cat("DEGs (padj<0.05 & |LFC|>1): buggy=", sum(df$sig05 & abs(df$buggy_lfc) > 1, na.rm = TRUE),
    "fixed=", sum(df$sig05 & abs(df$fixed_lfc) > 1, na.rm = TRUE), "\n")
cat("Focus genes (9054=NFS1, 3418=IDH2, 6668=SP2):\n")
print(focus[, c("gene_id", "baseMean", "buggy_lfc", "fixed_lfc", "padj", "replaced")])
if (nrow(sig_flips) > 0) {
  cat("\nTop sig05 flips:\n")
  print(head(sig_flips[, c("gene_id", "baseMean", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "wilcox_auc")], 20))
}

out <- list(
  pmcid = "PMC12970191",
  accession = "GSE183464 (NCBI GEO raw counts GSE183464_raw_counts_GRCh38.p13_NCBI.tsv.gz; GEO RAW.tar is FPKM only)",
  design = "~ condition (AAA vs control, n=7 vs 7)",
  n_genes_tested = nrow(df),
  n_replaced = sum(df$replaced),
  n_total_flips = sum(df$sign_flip),
  n_sig_flips = nrow(sig_flips),
  n_sig_delta_ge_1 = sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
  max_abs_delta_sig = if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
  voom_agree = voom_agree,
  auc_agree = auc_agree,
  sig_flips_lfc_gt_1_buggy = sum(sig_flips$abs_delta > 0 & abs(sig_flips$buggy_lfc) > 1),
  sig_flips_lfc_gt_1_fixed = sum(sig_flips$abs_delta > 0 & abs(sig_flips$fixed_lfc) > 1),
  focus_genes = focus,
  sig_flip_genes = head(sig_flips, 50)
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 10)
