#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10443211)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10443211
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-Replacement Replay Script
# Paper:   PMC10443211 (The Journal of Experimental Medicine, 2023-08-22)
# DOI:     10.1084/jem.20230180
# Title:   Network analysis identifies strain-dependent response to tau and tau
#          seeding-associated genes
# Data:    GEO GSE223840 (4 strain featureCounts matrices: B6, CAST, PWK, WSB)
# Design:  Per genetic background separately, ~ injection (ref = "eGFP"),
#          8 AAV-hTauP301L vs 8 AAV-eGFP per strain (16/16 replaceable each!)
# Filter:  Raw read count >= 10 (cross-checked vs published post-filter gene
#          counts: B6=17,963, CAST=22,426, PWK=22,100, WSB=22,399)
# Shrink:  lfcShrink(dds, coef = "injection_hTauP301L_vs_eGFP", type = "apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10443211")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10443211_out.json")

# 1. Parse GSE223840 metadata
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE223840_sm.txt.gz")))
parse_char <- function(key) {
  line <- sm_lines[grep(paste0('^!Sample_characteristics_ch1\t"', key, ':'), sm_lines)[1]]
  gsub(paste0('^"', key, ': |"$'), "", strsplit(line, "\t")[[1]][-1])
}
gsms <- gsub('^"|"$', "", strsplit(sm_lines[grep("^!Sample_geo_accession\t", sm_lines)[1]], "\t")[[1]][-1])
meta_all <- data.frame(
  GSM = gsms,
  injection = parse_char("injection"),
  inventory = parse_char("inventory"),
  strain = parse_char("genetic background"),
  Sex = parse_char("Sex"),
  ID = parse_char("ID"),
  stringsAsFactors = FALSE
)
meta_all$sample_col <- paste(meta_all$inventory, meta_all$strain, meta_all$Sex, meta_all$ID, sep = "_")

pub_postfilter <- c(B6 = 17963L, CAST = 22426L, PWK = 22100L, WSB = 22399L)
strains <- c("B6", "CAST", "PWK", "WSB")

strain_results <- list()

for (st in strains) {
  fpath <- file.path(data_dir, sprintf("GSE223840_%s_ILMN_1462_Kim_mRNAseq64_Aug2022_STAR_featureCounts_raw-counts.txt.gz", st))
  df <- read.delim(gzfile(fpath), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  cmat <- as.matrix(df[, 7:ncol(df), drop = FALSE])
  storage.mode(cmat) <- "integer"
  rownames(cmat) <- df[["Geneid"]]

  m <- meta_all[match(colnames(cmat), meta_all$sample_col), , drop = FALSE]
  stopifnot(!any(is.na(m$injection)))
  rownames(m) <- m$sample_col
  m$injection <- relevel(factor(m$injection), ref = "eGFP")
  m$Sex <- factor(m$Sex)

  # Verify which >=10 filter matches published gene counts (rowSums >= 10 vs rowSums > 10)
  n_ge10 <- sum(rowSums(cmat) >= 10)
  n_gt10 <- sum(rowSums(cmat) > 10)
  n_max10 <- sum(apply(cmat, 1, max) >= 10)
  cat(sprintf("Strain %s: raw=%d | rowSums>=10: %d | rowSums>10: %d | max>=10: %d | published=%d\n",
              st, nrow(cmat), n_ge10, n_gt10, n_max10, pub_postfilter[[st]]))

  keep <- rowSums(cmat) >= 10
  dds <- DESeqDataSetFromMatrix(countData = cmat[keep, , drop = FALSE], colData = m, design = ~ injection)
  dds <- DESeq(dds)

  coef_name <- resultsNames(dds)[2]
  res_unsh <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replaced <- sum(replaced_flag)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_unsh <- res_unsh$log2FoldChange
  padj_v <- res_unsh$padj
  bmean_v <- res_unsh$baseMean
  gnames <- rownames(dds)

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- !is.na(padj_v) & padj_v < 0.05
  is_flip <- valid & (lfc_bug * lfc_fix < 0)
  sig_flip_idx <- which(is_flip & sig05)
  delta <- abs(lfc_fix - lfc_bug)

  # limma-voom comparator
  design_mat <- model.matrix(~ injection, data = m)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  voom_lfc <- fit$coefficients[, 2]

  # Wilcoxon AUC comparator
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_treat <- which(m$injection == "hTauP301L")
  idx_ref <- which(m$injection == "eGFP")
  calc_auc <- function(g) {
    x <- norm_cnt[g, idx_treat]
    y <- norm_cnt[g, idx_ref]
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    u / (length(x) * length(y))
  }

  top_flips <- list()
  voom_fixed <- 0L
  voom_total <- 0L
  wilcox_fixed <- 0L
  wilcox_total <- 0L

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(delta[sig_flip_idx], decreasing = TRUE)]
    for (i in ord) {
      g <- gnames[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(g)
      ag_voom <- !is.na(vl) && (sign(vl) == sign(lfc_fix[i]))
      ag_wilcox <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[i]))
      voom_total <- voom_total + 1L
      if (ag_voom) voom_fixed <- voom_fixed + 1L
      if (auc != 0.5) {
        wilcox_total <- wilcox_total + 1L
        if (ag_wilcox) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (length(top_flips) < 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          baseMean = round(bmean_v[i], 2),
          padj = signif(padj_v[i], 4),
          lfc_unshrunk = round(lfc_unsh[i], 4),
          lfc_buggy = round(lfc_bug[i], 4),
          lfc_fixed = round(lfc_fix[i], 4),
          delta_lfc = round(delta[i], 4),
          voom_lfc = round(vl, 4),
          wilcox_auc = round(auc, 4),
          agrees_voom = ag_voom,
          agrees_wilcox = ag_wilcox,
          replaced = isTRUE(replaced_flag[i])
        )
      }
    }
  }

  # Published DEG threshold: padj < 0.05 & |apeglm LFC| >= log2(1.5)
  fc15 <- log2(1.5)
  n_deg_fc15_bug <- sum(sig05 & valid & abs(lfc_bug) >= fc15)
  n_deg_fc15_fix <- sum(sig05 & valid & abs(lfc_fix) >= fc15)
  n_sig_flips_fc15 <- sum(is_flip & sig05 & (abs(lfc_bug) >= fc15 | abs(lfc_fix) >= fc15))

  strain_results[[st]] <- list(
    strain = st,
    contrast = paste0(st, ": ", coef_name),
    design = "~ injection",
    n_hTauP301L = length(idx_treat),
    n_eGFP = length(idx_ref),
    published_postfilter_genes = pub_postfilter[[st]],
    n_genes_rowsum_ge10 = n_ge10,
    n_genes_rowsum_gt10 = n_gt10,
    n_genes_max_ge10 = n_max10,
    n_genes_tested = sum(valid),
    n_replaced = n_replaced,
    n_deg_padj05 = sum(sig05),
    n_deg_padj05_fc15_buggy = n_deg_fc15_bug,
    n_deg_padj05_fc15_fixed = n_deg_fc15_fix,
    n_total_flips = sum(is_flip),
    n_sig_flips = length(sig_flip_idx),
    n_sig_flips_fc15 = n_sig_flips_fc15,
    n_sig_delta_ge_1 = sum(sig05 & valid & delta >= 1.0),
    max_abs_delta_sig = round(max(c(0, delta[sig05 & valid])), 4),
    max_abs_delta_all = round(max(c(0, delta[valid])), 4),
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips
  )

  cat(sprintf("  %s DONE: tested=%d replaced=%d deg05=%d deg05_fc15(bug/fix)=%d/%d flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
              st, sum(valid), n_replaced, sum(sig05), n_deg_fc15_bug, n_deg_fc15_fix,
              sum(is_flip), length(sig_flip_idx), sum(sig05 & valid & delta >= 1.0),
              max(c(0, delta[sig05 & valid])), voom_fixed, voom_total, wilcox_fixed, wilcox_total))
}

out <- list(
  pmcid = "PMC10443211",
  doi = "10.1084/jem.20230180",
  accession = "GSE223840",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  strains = strain_results
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("PMC10443211 DONE.\n")
