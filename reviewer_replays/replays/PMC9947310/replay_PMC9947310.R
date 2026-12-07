#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9947310)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9947310
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC9947310
# Paper: Clasen et al. (2023), iScience 26(2):106040 (DOI: 10.1016/j.isci.2023.106040)
# Title: "Systematic diet composition swap in a mouse genome-scale metabolic model reveals determinants of obesogenic diet metabolism in liver cancer"
# Data/Code: GEO GSE199899 + Zenodo 10.5281/zenodo.7520583 (FrederickClasen/MMRN-publish.zip -> 1_MAIN.R, data/RSEMCountTable.tab, data/DGE.csv)
# Design: ~ group across all 25 mouse liver/tumor samples (DEN_AdjLiver_WD n=8 >= 7, DEN_Tumour_WD n=6, DEN_Liver_CD n=4, nonDEN_Liver_WD n=4, nonDEN_Liver_CD n=3)
# Author exact code (1_MAIN.R L106-114): relevel(group, ref) -> DESeq(dds) -> lfcShrink(dds, coef=paste('group',comp,sep='_'), type='apeglm')
# Environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9947310", "zenodo/FrederickClasen-MMRN-23fd333")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9947310", "replay_PMC9947310_out.json")

cat("=== PMC9947310 Replay: GSE199899 / Zenodo 7520583 (n=25, DEN_AdjLiver_WD n=8) ===\n")
cts_df <- read.csv(file.path(base_dir, "data", "RSEMCountTable.tab"), sep = "\t", header = TRUE, stringsAsFactors = FALSE)
cts_df <- unique(cts_df)
rownames(cts_df) <- cts_df$Gene
cts_df$Gene <- NULL
cts_df$X <- NULL
cts <- as.matrix(cts_df)
storage.mode(cts) <- "integer"

sample_names <- colnames(cts)
parts <- strsplit(sample_names, "_")
coldata <- data.frame(
  sample = sample_names,
  experiment = sapply(parts, `[[`, 1),
  tissue = sapply(parts, `[[`, 2),
  diet = sapply(parts, `[[`, 3),
  stringsAsFactors = FALSE
)
coldata$group <- factor(paste(coldata$experiment, coldata$tissue, coldata$diet, sep = "_"))
rownames(coldata) <- coldata$sample
cat("Matrix:", nrow(cts), "genes x", ncol(cts), "samples\n")
print(table(coldata$group))

# Load published Zenodo DGE.csv for cross-check
pub_dge <- read.csv(file.path(base_dir, "data", "DGE.csv"), stringsAsFactors = FALSE, check.names = FALSE)
rownames(pub_dge) <- pub_dge$genes

comps <- c(
  "nonDEN_Liver_WD_vs_nonDEN_Liver_CD",
  "DEN_Liver_CD_vs_nonDEN_Liver_CD",
  "DEN_AdjLiver_WD_vs_nonDEN_Liver_CD",
  "DEN_Tumour_WD_vs_nonDEN_Liver_CD",
  "DEN_AdjLiver_WD_vs_nonDEN_Liver_WD",
  "DEN_Liver_CD_vs_nonDEN_Liver_WD",
  "DEN_Tumour_WD_vs_nonDEN_Liver_WD",
  "DEN_AdjLiver_WD_vs_DEN_Liver_CD",
  "DEN_Tumour_WD_vs_DEN_AdjLiver_WD",
  "DEN_Tumour_WD_vs_DEN_Liver_CD"
)

calc_wilcox_auc <- function(vals, idx_case, idx_ctrl) {
  x <- vals[idx_case]; y <- vals[idx_ctrl]
  r <- rank(c(x, y))
  n1 <- length(x); n0 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Pre-fit limma-voom once with cell-means design
dge <- calcNormFactors(DGEList(counts = cts))
mm_0 <- model.matrix(~ 0 + group, data = coldata)
colnames(mm_0) <- sub("^group", "", colnames(mm_0))
v <- voom(dge, mm_0, plot = FALSE)
fit0 <- lmFit(v, mm_0)

# Cache DESeq() object per unique reference level (mathematically identical to 1_MAIN.R loop, avoids redundant fits)
dds_cache <- list()
dds_rep_cache <- list()
contrast_results <- list()
for (i in seq_along(comps)) {
  comp <- comps[i]
  sp <- strsplit(comp, "_vs_")[[1]]
  case_lvl <- sp[1]
  ref_lvl <- sp[2]

  if (is.null(dds_cache[[ref_lvl]])) {
    dds0 <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = ~ group)
    dds0$group <- relevel(dds0$group, ref = ref_lvl)
    dds0 <- DESeq(dds0, quiet = TRUE)
    dds_cache[[ref_lvl]] <- dds0
    dds_r <- dds0
    if ("replaceCounts" %in% assayNames(dds_r)) {
      counts(dds_r) <- counts(dds0, replaced = TRUE)
    }
    dds_rep_cache[[ref_lvl]] <- dds_r
  }
  dds <- dds_cache[[ref_lvl]]
  dds_rep <- dds_rep_cache[[ref_lvl]]

  coef_name <- paste0("group_", comp)
  res_mle <- results(dds, name = coef_name)
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  rep_flag <- rowSums(raw_c != rep_c) > 0
  n_rep <- sum(rep_flag)

  # limma-voom contrast
  cm <- makeContrasts(contrasts = paste0(case_lvl, " - ", ref_lvl), levels = mm_0)
  fit_c <- eBayes(contrasts.fit(fit0, cm))
  voom_lfc <- fit_c$coefficients[rownames(dds), 1]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_c <- counts(dds, normalized = TRUE)
  idx_case <- which(coldata$group == case_lvl)
  idx_ctrl <- which(coldata$group == ref_lvl)

  padj <- res_bug$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_mle <- res_mle$log2FoldChange
  delta <- lfc_fix - lfc_bug
  abs_delta <- abs(delta)

  tested <- !is.na(padj)
  sig05 <- tested & (padj < 0.05)
  flips_all <- tested & !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & !is.na(abs_delta) & (abs_delta >= 1)

  # Cross-check vs published DGE.csv
  pub_lfc_col <- paste0("contrast_", i, "_logFC_", comp)
  pub_padj_col <- paste0("contrast_", i, "_padj_", comp)
  common_g <- intersect(rownames(dds), rownames(pub_dge))
  pub_cor_bug <- NA_real_; pub_cor_fix <- NA_real_; pub_max_diff_bug <- NA_real_; pub_max_diff_fix <- NA_real_
  if (pub_lfc_col %in% colnames(pub_dge)) {
    p_lfc <- pub_dge[common_g, pub_lfc_col]
    b_lfc <- lfc_bug[match(common_g, rownames(dds))]
    f_lfc <- lfc_fix[match(common_g, rownames(dds))]
    ok <- !is.na(p_lfc) & !is.na(b_lfc) & !is.na(f_lfc)
    pub_cor_bug <- cor(p_lfc[ok], b_lfc[ok])
    pub_cor_fix <- cor(p_lfc[ok], f_lfc[ok])
    pub_max_diff_bug <- max(abs(p_lfc[ok] - b_lfc[ok]))
    pub_max_diff_fix <- max(abs(p_lfc[ok] - f_lfc[ok]))
  }

  sig_flip_idx <- which(flips_sig)
  voom_fix <- 0L; wilcox_fix <- 0L; wilcox_tie <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (k in seq_along(ord)) {
      j <- ord[k]
      g <- rownames(dds)[j]
      vl <- unname(voom_lfc[g])
      auc <- calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl)
      if (!is.na(vl) && sign(vl) == sign(lfc_fix[j])) voom_fix <- voom_fix + 1L
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (ws == sign(lfc_fix[j])) wilcox_fix <- wilcox_fix + 1L else if (ws == 0) wilcox_tie <- wilcox_tie + 1L
      if (k <= 15) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          baseMean = unname(res_mle$baseMean[j]),
          padj = unname(padj[j]),
          mle_lfc = unname(lfc_mle[j]),
          lfc_buggy = unname(lfc_bug[j]),
          lfc_fixed = unname(lfc_fix[j]),
          abs_delta = unname(abs_delta[j]),
          voom_lfc = vl,
          wilcox_auc = auc,
          pub_lfc = if (pub_lfc_col %in% colnames(pub_dge) && g %in% rownames(pub_dge)) unname(pub_dge[g, pub_lfc_col]) else NA_real_
        )
      }
    }
  }

  # Also capture top sig shifts
  sig_idx <- which(sig05)
  max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0
  top_shifts <- list()
  if (length(sig_idx) > 0) {
    ord_s <- head(sig_idx[order(abs_delta[sig_idx], decreasing = TRUE)], 5)
    for (j in ord_s) {
      g <- rownames(dds)[j]
      if (abs_delta[j] > 1e-6) {
        top_shifts[[length(top_shifts) + 1]] <- list(
          gene = g, padj = unname(padj[j]), lfc_buggy = unname(lfc_bug[j]),
          lfc_fixed = unname(lfc_fix[j]), abs_delta = unname(abs_delta[j]),
          voom_lfc = unname(voom_lfc[g]),
          wilcox_auc = calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl),
          pub_lfc = if (pub_lfc_col %in% colnames(pub_dge) && g %in% rownames(pub_dge)) unname(pub_dge[g, pub_lfc_col]) else NA_real_
        )
      }
    }
  }

  cat(sprintf("[%02d] %-36s | tested=%d sig05=%d repl=%d flips=%d sig_flips=%d sig_d1=%d maxD_sig=%.4f | voom=%d/%d auc=%d/%d | pub_cor_bug=%.6f pub_maxdiff_bug=%.4g\n",
              i, comp, sum(tested), sum(sig05), n_rep, sum(flips_all), length(sig_flip_idx), sum(sig_d1),
              max_d_sig, voom_fix, length(sig_flip_idx), wilcox_fix, length(sig_flip_idx),
              pub_cor_bug, pub_max_diff_bug))

  contrast_results[[comp]] <- list(
    contrast = comp,
    case_n = length(idx_case),
    ctrl_n = length(idx_ctrl),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced = n_rep,
    n_total_flips = sum(flips_all),
    n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_all = max_d_all,
    max_abs_delta_sig = max_d_sig,
    voom_fixed = voom_fix,
    voom_total = length(sig_flip_idx),
    wilcox_fixed = wilcox_fix,
    wilcox_total = length(sig_flip_idx),
    pub_cor_bug = pub_cor_bug,
    pub_cor_fix = pub_cor_fix,
    pub_max_diff_bug = pub_max_diff_bug,
    pub_max_diff_fix = pub_max_diff_fix,
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts
  )
}

out <- list(
  pmcid = "PMC9947310",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_raw = nrow(cts),
  n_samples = ncol(cts),
  group_sizes = as.list(table(coldata$group)),
  contrasts = contrast_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Wrote:", out_json, "\n")
