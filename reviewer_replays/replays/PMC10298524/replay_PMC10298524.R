#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10298524)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10298524
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC10298524 (DOI: 10.3390/ijms24129909)
# Journal:  International Journal of Molecular Sciences (2023-06-08)
# Title:    Glucosylceramide Synthase Inhibitors Induce Ceramide Accumulation and
#           Sensitize H3K27 Mutant Diffuse Midline Glioma to Irradiation
# Data:     NCBI GEO GSE89446 (GSE89446_mctp_rnaseq_counts.csv.gz)
# Cohort:   15 posterior fossa ependymoma samples (11 H3K27me3-low vs 4 high);
#           outlier PF17_H3K27me3+ve removed per Methods -> 11 hypo vs 3 hyper (N=14)
# Design:   ~ status (hypo vs hyper; rowSums(counts) >= 10 per Methods)
# Shrink:   DESeq2::lfcShrink(..., coef="status_hypo_vs_hyper", type="apeglm")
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

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10298524"))
cnt_file <- file.path(data_dir, "GSE89446_mctp_rnaseq_counts.csv.gz")

df <- read.csv(gzfile(cnt_file), row.names = 1, check.names = FALSE)
# Remove outlier PF17_H3K27me3+ve per Methods ("After visual inspection, sample PF17_H3K27me3 + ve was removed as an outlier")
df <- df[, colnames(df) != "PF17_H3K27me3+ve", drop = FALSE]

status <- ifelse(grepl("-ve$", colnames(df)), "hypo", "hyper")
coldata <- data.frame(
  sample = colnames(df),
  status = factor(status, levels = c("hyper", "hypo")),
  row.names = colnames(df)
)
cat("Group sizes:\n")
print(table(coldata$status))

cts <- as.matrix(df)
storage.mode(cts) <- "integer"
# Methods: "Transcripts of the count matrix with less than 10 counts in the sum of all samples were excluded."
keep <- rowSums(cts) >= 10
cts <- cts[keep, , drop = FALSE]
cat(sprintf("Genes after rowSums>=10 filter: %d\n", nrow(cts)))

dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ status)
dds <- DESeq(dds)
coef_name <- "status_hypo_vs_hyper"
res_unshrunk <- results(dds, name = coef_name)

# Buggy default lfcShrink (reads unreplaced counts)
res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

# Fixed lfcShrink (reads Cook's-replaced counts)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

replaced_flag <- mcols(dds)$replace
replaced_flag[is.na(replaced_flag)] <- FALSE
n_replaced <- sum(replaced_flag)

# Comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
dge <- DGEList(counts = cts)
dge <- calcNormFactors(dge)
mm <- model.matrix(~ status, data = coldata)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_lfc <- fit$coefficients[, "statushypo"]

norm_cts <- counts(dds, normalized = TRUE)
idx_hi <- which(coldata$status == "hypo")
idx_lo <- which(coldata$status == "hyper")
wilcox_auc_sign <- function(g) {
  x <- norm_cts[g, idx_hi]
  y <- norm_cts[g, idx_lo]
  # Mann-Whitney U -> AUC - 0.5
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
    top_flips[[length(top_flips) + 1]] <- list(
      gene = rownames(cts)[i],
      baseMean = unname(res_unshrunk$baseMean[i]),
      padj = unname(padj[i]),
      unshrunk_lfc = unname(res_unshrunk$log2FoldChange[i]),
      buggy_lfc = unname(lfc_bug[i]),
      fixed_lfc = unname(lfc_fix[i]),
      delta_lfc = unname(delta[i]),
      voom_lfc = unname(voom_lfc[i]),
      wilcox_sign = wilcox_auc_sign(i)
    )
  }
}

out <- list(
  pmcid = "PMC10298524",
  primary_contrast = "status_hypo_vs_hyper (11 H3K27me3-low vs 3 H3K27me3-high, PF17 outlier removed)",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_input = nrow(cts),
  n_genes_tested = sum(tested),
  n_replaced = n_replaced,
  n_total_flips = sum(total_flips),
  n_sig_flips = sum(sig_flips),
  n_sig_flips_padj01 = sum(tested & padj < 0.1 & total_flips),
  n_sig_delta_ge_1 = sum(sig_delta_ge_1),
  max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
  max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
  voom_fixed = voom_fixed,
  voom_total = voom_total,
  wilcox_fixed = wilcox_fixed,
  wilcox_total = wilcox_total,
  top_sig_flips = top_flips
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(data_dir, "replay_summary.json"))
