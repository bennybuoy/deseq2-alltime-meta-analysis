#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10725186)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10725186
# ---------------------------------------------------------------------------
# Standalone Replay Script: PMC10725186
# Paper: Sanmarco et al., Nature (2023), DOI: 10.1038/s41586-023-06409-6
# Title: Lactate limits CNS autoimmunity by stabilizing HIF-1alpha in dendritic cells
# Data: GEO GSE188504 (Smart-Seq2 mouse EAE DCs; RSEM isoforms.results.gz aggregated to gene expected_count and rounded)
# Contrasts (plate UNK XBP1cKO experiment, Fig. 4l-m & Extended Data Fig. 7f-g):
#   1. XBP1cKO_vs_WT_CNS:    10 Itgax^Cre Xbp1^fl (XBP1cKO) vs 9 WT CNS DCs (both n >= 9 >= 7)
#   2. XBP1cKO_vs_WT_Spleen: 10 Itgax^Cre Xbp1^fl (XBP1cKO) vs 10 WT Spleen DCs (both n = 10 >= 7)
# Design: ~ genotype (WT reference)
# Audit: DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain bug (buggy default vs replaced-counts fix)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10725186")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10725186", "replay_PMC10725186.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | R %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            R.version.string))

# Load gene count matrix & metadata
cnt_df <- read.delim(gzfile(file.path(data_dir, "GSE188504_gene_counts.tsv.gz")),
                     check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(cnt_df$gene_id)
mat_all <- as.matrix(cnt_df[, -1, drop = FALSE])
storage.mode(mat_all) <- "integer"
rownames(mat_all) <- gene_ids

meta <- read.delim(file.path(data_dir, "GSE188504_metadata.tsv"),
                   stringsAsFactors = FALSE, check.names = FALSE)
rownames(meta) <- meta$gsm
meta <- meta[colnames(mat_all), , drop = FALSE]

cat(sprintf("Loaded GSE188504 gene counts: %d genes x %d samples\n", nrow(mat_all), ncol(mat_all)))

run_contrast_audit <- function(keep_mask, label) {
  cd <- meta[keep_mask, , drop = FALSE]
  mat_sub <- mat_all[, rownames(cd), drop = FALSE]
  # Keep expressed genes (rowSums >= 10)
  mat_sub <- mat_sub[rowSums(mat_sub) >= 10, , drop = FALSE]

  cd$geno_clean <- ifelse(cd$genotype == "WT", "WT", "XBP1cKO")
  cd$geno_clean <- relevel(factor(cd$geno_clean), ref = "WT")

  dds <- DESeqDataSetFromMatrix(countData = mat_sub, colData = cd, design = ~ geno_clean)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)

  coef_name <- "geno_clean_XBP1cKO_vs_WT"
  res_un  <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  norm_counts <- counts(dds, normalized = TRUE)

  # limma-voom
  dge <- DGEList(counts = mat_sub)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ geno_clean, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))
  voom_lfc <- fit_v$coefficients[, "geno_cleanXBP1cKO"]

  idx_trt <- which(cd$geno_clean == "XBP1cKO")
  idx_ref <- which(cd$geno_clean == "WT")

  padj_v  <- res_un$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_un  <- res_un$log2FoldChange
  bmean   <- res_un$baseMean

  tested <- !is.na(padj_v) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj_v < 0.05)

  flip_all <- tested & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  flip_sig <- sig & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  abs_delta <- abs(lfc_fix - lfc_bug)
  sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0.0

  sig_flip_idx <- which(flip_sig)
  voom_fixed <- 0L
  voom_total <- 0L
  wilcox_fixed <- 0L
  wilcox_total <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (gi in ord) {
      gid <- rownames(dds)[gi]
      vlfc <- unname(voom_lfc[gi])
      v_agree <- !is.na(vlfc) && vlfc != 0 && (sign(vlfc) == sign(lfc_fix[gi]))
      if (!is.na(vlfc) && vlfc != 0) {
        voom_total <- voom_total + 1L
        if (v_agree) voom_fixed <- voom_fixed + 1L
      }
      x_trt <- as.numeric(norm_counts[gi, idx_trt])
      x_ref <- as.numeric(norm_counts[gi, idx_ref])
      wt <- suppressWarnings(wilcox.test(x_trt, x_ref, exact = FALSE))
      r_all <- rank(c(x_trt, x_ref))
      u_stat <- sum(r_all[seq_along(x_trt)]) - length(x_trt) * (length(x_trt) + 1) / 2
      auc_val <- u_stat / (length(x_trt) * length(x_ref))
      w_dir <- if (auc_val > 0.5) 1 else if (auc_val < 0.5) -1 else 0
      w_agree <- (w_dir != 0) && (w_dir == sign(lfc_fix[gi]))
      if (w_dir != 0) {
        wilcox_total <- wilcox_total + 1L
        if (w_agree) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (length(top_flips) < 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gid,
          baseMean = unname(bmean[gi]),
          unshrunk_lfc = unname(lfc_un[gi]),
          buggy_lfc = unname(lfc_bug[gi]),
          fixed_lfc = unname(lfc_fix[gi]),
          abs_delta = unname(abs_delta[gi]),
          padj = unname(padj_v[gi]),
          replaced = unname(replaced_flag[gi]),
          voom_lfc = vlfc,
          voom_agrees_fixed = v_agree,
          wilcox_auc = auc_val,
          wilcox_p = wt$p.value,
          wilcox_agrees_fixed = w_agree
        )
      }
    }
  }

  # Also check Xbp1 (ENSMUSG00000020484) sanity check
  xbp1_idx <- grep("^ENSMUSG00000020484\\.", rownames(dds))
  xbp1_info <- if (length(xbp1_idx) == 1) {
    list(gene = rownames(dds)[xbp1_idx],
         buggy_lfc = unname(lfc_bug[xbp1_idx]),
         fixed_lfc = unname(lfc_fix[xbp1_idx]),
         padj = unname(padj_v[xbp1_idx]))
  } else NULL

  cat(sprintf("[%s] (n=%d vs %d): tested=%d | replaced=%d | sig=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
              label, length(idx_trt), length(idx_ref),
              sum(tested), n_replaced_total, sum(sig),
              sum(flip_all), sum(flip_sig), sum(sig_delta_ge_1), max_abs_delta_sig,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    contrast = label,
    coef = coef_name,
    n_trt = length(idx_trt),
    n_ref = length(idx_ref),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(n_replaced_total),
    n_sig_genes = as.integer(sum(sig)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_flips,
    xbp1_sanity_check = xbp1_info
  )
}

res_cns <- run_contrast_audit(
  meta$plate == "UNK" & meta$tissue == "CNS" & meta$genotype %in% c("WT", "XBP1cKO"),
  "XBP1cKO_vs_WT_CNS"
)

res_spleen <- run_contrast_audit(
  meta$plate == "UNK" & meta$tissue == "Spleen" & meta$genotype %in% c("WT", "XBP1cKO"),
  "XBP1cKO_vs_WT_Spleen"
)

# Also audit plate 4KMQ CNS (8 HIF1acKO D-LA EcN vs 8 WT Parental EcN; Kallisto est_counts aggregated to gene level)
cnt_4k_df <- read.delim(gzfile(file.path(data_dir, "GSE188504_4KMQ_CNS_gene_counts.tsv.gz")),
                        check.names = FALSE, stringsAsFactors = FALSE)
mat_4k <- as.matrix(cnt_4k_df[, -1, drop = FALSE])
storage.mode(mat_4k) <- "integer"
rownames(mat_4k) <- as.character(cnt_4k_df$gene_id)
mat_4k <- mat_4k[rowSums(mat_4k) >= 10, , drop = FALSE]

meta_4k <- read.delim(file.path(data_dir, "GSE188504_4KMQ_CNS_meta.tsv"),
                      stringsAsFactors = FALSE, check.names = FALSE)
rownames(meta_4k) <- meta_4k$gsm
meta_4k <- meta_4k[colnames(mat_4k), , drop = FALSE]
meta_4k$geno_clean <- relevel(factor(meta_4k$group), ref = "WT_EcN")

run_4k_audit <- function(mat_sub, cd, label) {
  dds <- DESeqDataSetFromMatrix(countData = mat_sub, colData = cd, design = ~ geno_clean)
  dds <- DESeq(dds, quiet = TRUE)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)

  coef_name <- "geno_clean_HIF1acKO_DLA_vs_WT_EcN"
  res_un  <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  norm_counts <- counts(dds, normalized = TRUE)

  dge <- DGEList(counts = mat_sub)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ geno_clean, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))
  voom_lfc <- fit_v$coefficients[, "geno_cleanHIF1acKO_DLA"]

  idx_trt <- which(cd$geno_clean == "HIF1acKO_DLA")
  idx_ref <- which(cd$geno_clean == "WT_EcN")

  padj_v  <- res_un$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_un  <- res_un$log2FoldChange
  bmean   <- res_un$baseMean

  tested <- !is.na(padj_v) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj_v < 0.05)
  flip_all <- tested & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  flip_sig <- sig & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  abs_delta <- abs(lfc_fix - lfc_bug)
  sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0.0

  sig_flip_idx <- which(flip_sig)
  voom_fixed <- 0L; voom_total <- 0L; wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (gi in ord) {
      gid <- rownames(dds)[gi]
      vlfc <- unname(voom_lfc[gi])
      v_agree <- !is.na(vlfc) && vlfc != 0 && (sign(vlfc) == sign(lfc_fix[gi]))
      if (!is.na(vlfc) && vlfc != 0) {
        voom_total <- voom_total + 1L
        if (v_agree) voom_fixed <- voom_fixed + 1L
      }
      x_trt <- as.numeric(norm_counts[gi, idx_trt])
      x_ref <- as.numeric(norm_counts[gi, idx_ref])
      wt <- suppressWarnings(wilcox.test(x_trt, x_ref, exact = FALSE))
      r_all <- rank(c(x_trt, x_ref))
      u_stat <- sum(r_all[seq_along(x_trt)]) - length(x_trt) * (length(x_trt) + 1) / 2
      auc_val <- u_stat / (length(x_trt) * length(x_ref))
      w_dir <- if (auc_val > 0.5) 1 else if (auc_val < 0.5) -1 else 0
      w_agree <- (w_dir != 0) && (w_dir == sign(lfc_fix[gi]))
      if (w_dir != 0) {
        wilcox_total <- wilcox_total + 1L
        if (w_agree) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (length(top_flips) < 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gid, baseMean = unname(bmean[gi]), unshrunk_lfc = unname(lfc_un[gi]),
          buggy_lfc = unname(lfc_bug[gi]), fixed_lfc = unname(lfc_fix[gi]),
          abs_delta = unname(abs_delta[gi]), padj = unname(padj_v[gi]),
          replaced = unname(replaced_flag[gi]), voom_lfc = vlfc, voom_agrees_fixed = v_agree,
          wilcox_auc = auc_val, wilcox_p = wt$p.value, wilcox_agrees_fixed = w_agree
        )
      }
    }
  }
  cat(sprintf("[%s] (n=%d vs %d): tested=%d | replaced=%d | sig=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
              label, length(idx_trt), length(idx_ref), sum(tested), n_replaced_total, sum(sig),
              sum(flip_all), sum(flip_sig), sum(sig_delta_ge_1), max_abs_delta_sig,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  list(
    contrast = label, coef = coef_name, n_trt = length(idx_trt), n_ref = length(idx_ref),
    n_genes_tested = as.integer(sum(tested)), n_replaced = as.integer(n_replaced_total),
    n_sig_genes = as.integer(sum(sig)), n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)), n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
    max_abs_delta_sig = max_abs_delta_sig, voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total), wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total), top_sig_flips = top_flips
  )
}

res_4k <- run_4k_audit(mat_4k, meta_4k, "EcN_4KMQ_CNS_HIF1acKO_DLA_vs_WT")

out_obj <- list(
  pmcid = "PMC10725186",
  doi = "10.1038/s41586-023-06409-6",
  journal = "Nature",
  year = 2023,
  accession = "GSE188504",
  design = "~ genotype",
  shrinkage = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    XBP1cKO_vs_WT_CNS = res_cns,
    XBP1cKO_vs_WT_Spleen = res_spleen,
    EcN_4KMQ_CNS_HIF1acKO_DLA_vs_WT = res_4k
  )
)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON to:", out_json, "\n")
