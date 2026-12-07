#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13674598)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13674598
# ---------------------------------------------------------------------------
# Replay audit of PMC13674598 (bioRxiv 2025, 10.1101/2025.11.22.689869; KrienenLab/MSCA)
# Exact Fig. S5H microglia DEG pipeline (RunDESeq2apeglm_bulked_h5ad.R + FigS5H_microglia_DEG.sh)
# 14 raw-count cluster metacells: BST-localized (n=4: cluster_854,855,857,858) vs Other (n=10)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
in_tsv   <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13674598", "microglia_counts.tsv")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13674598", "replay_PMC13674598_out.json")

df_in <- read.delim(in_tsv, check.names = FALSE, stringsAsFactors = FALSE)
genes <- df_in[[1]]
mat <- as.matrix(df_in[, -1])
rownames(mat) <- genes
storage.mode(mat) <- "integer"

numer_groups <- c("cluster_854", "cluster_855", "cluster_857", "cluster_858")
denom_groups <- c("cluster_846", "cluster_847", "cluster_848", "cluster_849", "cluster_850",
                  "cluster_851", "cluster_852", "cluster_853", "cluster_856", "cluster_859")
stopifnot(all(c(numer_groups, denom_groups) %in% colnames(mat)))

coldat <- data.frame(
  sample_name = colnames(mat),
  contrast_group = factor(ifelse(colnames(mat) %in% numer_groups, "numer", "denom"),
                          levels = c("denom", "numer")),
  row.names = colnames(mat),
  stringsAsFactors = FALSE
)
stopifnot(sum(coldat$contrast_group == "numer") == 4, sum(coldat$contrast_group == "denom") == 10)

dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldat, design = ~ contrast_group)
dds <- DESeq(dds, quiet = TRUE)

coef_name <- "contrast_group_numer_vs_denom"
res_unshrunk <- results(dds, name = coef_name)
res_buggy <- lfcShrink(dds, coef = coef_name, res = res_unshrunk, type = "apeglm", quiet = TRUE)

dds_rep <- dds
counts(dds_rep) <- counts(dds, replaced = TRUE)
res_fixed <- lfcShrink(dds_rep, coef = coef_name, res = res_unshrunk, type = "apeglm", quiet = TRUE)

raw_c <- counts(dds, normalized = FALSE)
rep_c <- counts(dds, replaced = TRUE)
replaced_flag <- rowSums(raw_c != rep_c) > 0

# Independent direction checks: limma-voom & Wilcoxon AUC
keep_voom <- rowSums(mat) > 0
dge <- DGEList(counts = mat[keep_voom, ])
dge <- calcNormFactors(dge)
des <- model.matrix(~ contrast_group, data = coldat)
v <- voom(dge, des, plot = FALSE)
fit <- eBayes(lmFit(v, des))
tt <- topTable(fit, coef = "contrast_groupnumer", number = Inf, sort.by = "none")
voom_lfc <- rep(NA_real_, nrow(mat))
names(voom_lfc) <- rownames(mat)
voom_lfc[rownames(tt)] <- tt$logFC

calc_auc <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}
norm_c <- counts(dds, normalized = TRUE)
idx1 <- which(coldat$contrast_group == "numer")
idx0 <- which(coldat$contrast_group == "denom")

df <- data.frame(
  gene = rownames(mat),
  baseMean = res_unshrunk$baseMean,
  unshrunk_lfc = res_unshrunk$log2FoldChange,
  stat = res_unshrunk$stat,
  pvalue = res_unshrunk$pvalue,
  padj = res_unshrunk$padj,
  buggy_lfc = res_buggy$log2FoldChange,
  buggy_se = res_buggy$lfcSE,
  fixed_lfc = res_fixed$log2FoldChange,
  fixed_se = res_fixed$lfcSE,
  replaced = replaced_flag,
  voom_lfc = as.numeric(voom_lfc),
  stringsAsFactors = FALSE
)
df$delta <- df$buggy_lfc - df$fixed_lfc
df$abs_delta <- abs(df$delta)

tested <- !is.na(df$padj)
sig05 <- tested & df$padj < 0.05
sign_flip_all <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
sign_flip_sig <- sig05 & sign_flip_all
stat_flip_sig <- sig05 & !is.na(df$buggy_lfc) & !is.na(df$stat) & (sign(df$buggy_lfc) != sign(df$stat)) & (df$buggy_lfc != 0)

check_idx <- which(df$replaced | sign_flip_sig | df$abs_delta >= 0.5)
df$wilcox_auc <- NA_real_
for (k in check_idx) {
  df$wilcox_auc[k] <- calc_auc(norm_c[k, idx1], norm_c[k, idx0])
}

flips_df <- df[sign_flip_sig, , drop = FALSE]
flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]
shifts_df <- df[sig05 & df$abs_delta >= 0.5, , drop = FALSE]
shifts_df <- shifts_df[order(-shifts_df$abs_delta), , drop = FALSE]

voom_agree <- if (nrow(flips_df) > 0) sum(sign(flips_df$voom_lfc) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L
auc_agree  <- if (nrow(flips_df) > 0) sum(sign(flips_df$wilcox_auc - 0.5) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L

# Published Fig S5H BST marker genes
pub_markers <- c("TREM2", "CX3CR1", "CD83", "HIF1A", "ITGAX", "SPP1",
                 "PCSK2", "JAZF1", "HCRTR2", "KCNQ3", "TEAD1", "VCL", "CNRIP1", "PNPLA7", "ST6GALNAC3", "NCKAP5")
mk_tbl <- df[match(intersect(pub_markers, df$gene), df$gene),
             c("gene", "baseMean", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "padj", "replaced", "delta")]

out <- list(
  pmcid = "PMC13674598",
  contrast = "BST_microglia (n=4) vs Other_microglia (n=10)",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  n_numer = 4,
  n_denom = 10,
  n_genes_input = nrow(mat),
  n_genes_tested = sum(tested),
  n_sig05 = sum(sig05),
  n_replaced_total = sum(df$replaced),
  n_replaced_sig05 = sum(sig05 & df$replaced),
  n_flips_all = sum(sign_flip_all),
  n_flips_sig05 = sum(sign_flip_sig),
  n_stat_vs_buggy_flips_sig05 = sum(stat_flip_sig),
  n_sig05_delta_ge_1 = sum(sig05 & df$abs_delta >= 1.0, na.rm = TRUE),
  n_sig05_delta_ge_05 = sum(sig05 & df$abs_delta >= 0.5, na.rm = TRUE),
  max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
  max_abs_delta_sig05 = if (any(sig05)) max(df$abs_delta[sig05], na.rm = TRUE) else 0,
  voom_agree_fixed_on_sig_flips = voom_agree,
  auc_agree_fixed_on_sig_flips = auc_agree,
  top_sig_flips = head(flips_df, 25),
  top_sig_shifts = head(shifts_df, 20),
  published_figS5H_markers = mk_tbl
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)

cat(sprintf(
  "PMC13674598 FigS5H (4v10): tested=%d sig05=%d replaced=%d(sig=%d) sig05_flips=%d(voom=%d,auc=%d) sig05_d>=1=%d max|d|_sig=%.4f\n",
  out$n_genes_tested, out$n_sig05, out$n_replaced_total, out$n_replaced_sig05,
  out$n_flips_sig05, voom_agree, auc_agree, out$n_sig05_delta_ge_1, out$max_abs_delta_sig05
))
if (nrow(flips_df) > 0) {
  print(head(flips_df[, c("gene", "baseMean", "stat", "buggy_lfc", "fixed_lfc", "voom_lfc", "wilcox_auc", "padj", "delta")], 10))
}
cat("\nPublished Fig S5H BST markers check:\n")
print(mk_tbl)
