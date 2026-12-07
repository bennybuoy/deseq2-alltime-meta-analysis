#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9604512)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9604512
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC9604512 (DOI: 10.1158/2767-9764.CRC-21-0120)
# Journal:  Cancer Research Communications (2022-05-04)
# Title:    Peripheral Blood Gene Expression Predicts Outcomes in Breast Cancer
#           Patients Treated with Neoadjuvant Chemotherapy
# Data:     NCBI GEO GSE201085 (GSE201085_featurecounts.csv.gz,
#           GSE201085_metadata_4571MA.csv.gz)
# Code:     github.com/MLAxelrod/BC_Blood_Monocytes/DEgenes_GSEA_scores_clean.R
# Cohort:   N=53 breast cancer whole-blood RNA-seq (23 RD, 9 pCR, 21 No.NAC)
# Design:   ~ Response (relevel ref="RD"); exact RBC 25-gene filter + row.cv>0.05
# Shrink:   DESeq2::lfcShrink(dds, coef="Response_pCR_vs_RD", type="apeglm")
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

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9604512"))

# Exact RBC filter from author's DEgenes_GSEA_scores_clean.R
rbc_filter <- c(
  "RN7SL1", "RN7SL2", "HBA1", "HBA2", "HBB", "HBQ1",
  "HBZ", "HBD", "HBG2", "HBE1", "HBG1", "HBM",
  "MIR3648-1", "MIR3648-2", "AC104389.6", "AC010507.1",
  "SLC25A37", "SLC4A1", "NRGN", "SNCA", "BNIP3L", "EPB42", "ALAS2", "BPGM", "OSBP2"
)

metadata <- read.csv(gzfile(file.path(data_dir, "GSE201085_metadata_4571MA.csv.gz")), row.names = 1)
feat <- read.csv(gzfile(file.path(data_dir, "GSE201085_featurecounts.csv.gz")),
                 row.names = 1, check.names = FALSE)
# Ensure exact column order match
feat <- feat[, rownames(metadata), drop = FALSE]
stopifnot(all(rownames(metadata) == colnames(feat)))

feat <- feat[!rownames(feat) %in% rbc_filter, , drop = FALSE]

# Exact variable-gene filter from author's DEgenes_GSEA_scores_clean.R
row.sd <- apply(feat, 1, sd)
row.mean <- apply(feat, 1, mean)
row.cv <- row.sd / (row.mean + 1e-6)
feat.filt <- as.matrix(feat[row.cv > 0.05, , drop = FALSE])
storage.mode(feat.filt) <- "integer"
cat(sprintf("Genes after RBC + CV>0.05 filter: %d, Samples: %d\n", nrow(feat.filt), ncol(feat.filt)))

metadata$Response <- factor(metadata$Response)
metadata$Response <- relevel(metadata$Response, ref = "RD")
cat("Response group sizes:\n")
print(table(metadata$Response))

dds <- DESeqDataSetFromMatrix(countData = feat.filt, colData = metadata, design = ~ Response)
dds <- DESeq(dds)
coef_name <- "Response_pCR_vs_RD"
res_unshrunk <- results(dds, name = coef_name)

# Buggy default lfcShrink (verbatim author call)
res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

# Fixed lfcShrink (using Cook's-replaced counts)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

replaced_flag <- mcols(dds)$replace
replaced_flag[is.na(replaced_flag)] <- FALSE
n_replaced <- sum(replaced_flag)

# Comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
dge <- DGEList(counts = feat.filt)
dge <- calcNormFactors(dge)
mm <- model.matrix(~ Response, data = metadata)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_lfc <- fit$coefficients[, "ResponsepCR"]

norm_cts <- counts(dds, normalized = TRUE)
idx_hi <- which(metadata$Response == "pCR")
idx_lo <- which(metadata$Response == "RD")
wilcox_auc_sign <- function(g) {
  x <- norm_cts[g, idx_hi]; y <- norm_cts[g, idx_lo]
  r <- rank(c(x, y))
  u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
  sign(u / (length(x) * length(y)) - 0.5)
}

padj <- res_unshrunk$padj
lfc_bug <- res_buggy$log2FoldChange
lfc_fix <- res_fixed$log2FoldChange
delta <- lfc_fix - lfc_bug

tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
sig <- tested & (padj < 0.05)
sig01 <- tested & (padj < 0.1)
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
      gene = rownames(feat.filt)[i],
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
  pmcid = "PMC9604512",
  primary_contrast = "Response_pCR_vs_RD (9 pCR vs 23 RD in N=53 design ~ Response)",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_input = nrow(feat.filt),
  n_genes_tested = sum(tested),
  n_sig_padj01_paper_check = sum(sig01),
  n_replaced = n_replaced,
  n_total_flips = sum(total_flips),
  n_sig_flips = sum(sig_flips),
  n_sig_flips_padj01 = sum(sig01 & total_flips),
  n_sig_delta_ge_1 = sum(sig_delta_ge_1),
  max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
  max_abs_delta_sig01 = if (any(sig01)) max(abs(delta[sig01])) else 0,
  max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
  voom_fixed = voom_fixed,
  voom_total = voom_total,
  wilcox_fixed = wilcox_fixed,
  wilcox_total = wilcox_total,
  top_sig_flips = top_flips
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(data_dir, "replay_summary.json"))
