#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10229128)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10229128
# ---------------------------------------------------------------------------
# Standalone Replay Script: PMC10229128
# Paper: Horton et al., eLife (2023), DOI: 10.7554/eLife.82617
# Title: Mouse B2 SINE elements function as IFN-inducible enhancers
# Data: GEO SuperSeries GSE202574 -> RNA-seq SubSeries GSE202573 (exact featureCounts v1.6.2 raw integer matrices, 54,146 GENCODE vM18 genes)
# Author code: github.com/coke6162/B2_SINE_enhancers/RNAseq_J774/deseq2.R (rowSums > 1, DESeq(), results(), lfcShrink(type="apeglm"))
# Contrasts (all n >= 7):
#   1. WT_IFNG_vs_UT (9 vs 9): GSE202573_J774_all_WT_IFNG_4h_vs_UT.txt.gz (Fig 3C Chr12 distance plot uses apeglm!)
#   2. IFNG_KO_vs_WT (6 vs 9): GSE202573_J774_all_WT_IFNG_4h_vs_all_KO_IFNG_4h.txt.gz (Supplementary file 8 / Author Response 3,567 DEGs)
#   3. UT_KO_vs_WT   (6 vs 9): GSE202573_J774_all_WT_UT_vs_all_KO_UT.txt.gz
#   4. ALL_IFNG_vs_UT (15 vs 15): GSE202573_J774_all_samples_IFNG_4h_vs_UT.txt.gz
# Audit: DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain bug (buggy default vs replaced-counts fix)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10229128")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10229128", "replay_PMC10229128.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | R %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            R.version.string))

run_fc_contrast <- function(fname, label, group_fn, ref_level, trt_level) {
  df <- read.delim(gzfile(file.path(data_dir, fname)), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
  gene_ids <- as.character(df$Geneid)
  chr_vec  <- sub(";.*$", "", as.character(df$Chr))
  names(chr_vec) <- gene_ids
  mat <- as.matrix(df[, -(1:6), drop = FALSE])
  storage.mode(mat) <- "integer"
  rownames(mat) <- gene_ids
  colnames(mat) <- basename(colnames(mat))

  grp <- group_fn(colnames(mat))
  cd <- data.frame(treatment = relevel(factor(grp), ref = ref_level), row.names = colnames(mat))

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ treatment)
  # Verbatim filter from RNAseq_J774/deseq2.R L96: dds <- dds[rowSums(counts(dds)) > 1,]
  dds <- dds[rowSums(counts(dds)) > 1, ]
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)

  coef_name <- paste0("treatment_", trt_level, "_vs_", ref_level)
  res_un  <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  norm_counts <- counts(dds, normalized = TRUE)

  # limma-voom on filtered count matrix
  mat_f <- counts(dds)
  dge <- DGEList(counts = mat_f)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ treatment, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))
  voom_col <- paste0("treatment", trt_level)
  voom_lfc <- fit_v$coefficients[, voom_col]

  idx_trt <- which(cd$treatment == trt_level)
  idx_ref <- which(cd$treatment == ref_level)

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

  # Chr12 specific check (Fig 3C distance plot)
  is_chr12 <- unname(chr_vec[rownames(dds)] == "chr12")
  n_sig_flips_chr12 <- sum(flip_sig & is_chr12, na.rm = TRUE)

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
          gene = gid,
          chr = unname(chr_vec[gid]),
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

  # Dicer1 (ENSMUSG00000041415) exact published parity check
  dic_idx <- grep("^ENSMUSG00000041415\\.", rownames(dds))
  dic_info <- if (length(dic_idx) == 1) {
    list(gene = rownames(dds)[dic_idx],
         unshrunk_lfc = unname(lfc_un[dic_idx]),
         buggy_lfc = unname(lfc_bug[dic_idx]),
         fixed_lfc = unname(lfc_fix[dic_idx]),
         padj = unname(padj_v[dic_idx]))
  } else NULL

  cat(sprintf("[%-18s] (n=%2d vs %2d): tested=%d | replaced=%d | sig=%d | flips=%d | sig_flips=%d (chr12=%d) | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d | Dicer1_lfc=%.3f (padj=%.2e)\n",
              label, length(idx_trt), length(idx_ref), sum(tested), n_replaced_total, sum(sig),
              sum(flip_all), sum(flip_sig), n_sig_flips_chr12, sum(sig_delta_ge_1), max_abs_delta_sig,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total,
              if (!is.null(dic_info)) dic_info$unshrunk_lfc else NA_real_,
              if (!is.null(dic_info)) dic_info$padj else NA_real_))

  list(
    contrast = label,
    file = fname,
    coef = coef_name,
    n_trt = length(idx_trt),
    n_ref = length(idx_ref),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(n_replaced_total),
    n_sig_genes = as.integer(sum(sig)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_flips_chr12 = as.integer(n_sig_flips_chr12),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_flips,
    dicer1_check = dic_info
  )
}

res_wt_ifng <- run_fc_contrast(
  "GSE202573_J774_all_WT_IFNG_4h_vs_UT.txt.gz",
  "WT_IFNG_4h_vs_UT",
  function(cn) ifelse(grepl("_4h_", cn), "IFNG_4h", "UT"),
  ref_level = "UT", trt_level = "IFNG_4h"
)

res_ifng_ko <- run_fc_contrast(
  "GSE202573_J774_all_WT_IFNG_4h_vs_all_KO_IFNG_4h.txt.gz",
  "IFNG_KO_vs_WT",
  function(cn) ifelse(grepl("KO", cn, ignore.case = TRUE), "KO", "WT"),
  ref_level = "WT", trt_level = "KO"
)

res_ut_ko <- run_fc_contrast(
  "GSE202573_J774_all_WT_UT_vs_all_KO_UT.txt.gz",
  "UT_KO_vs_WT",
  function(cn) ifelse(grepl("KO", cn, ignore.case = TRUE), "KO", "WT"),
  ref_level = "WT", trt_level = "KO"
)

res_all_ifng <- run_fc_contrast(
  "GSE202573_J774_all_samples_IFNG_4h_vs_UT.txt.gz",
  "ALL_IFNG_4h_vs_UT",
  function(cn) ifelse(grepl("_4h_", cn), "IFNG_4h", "UT"),
  ref_level = "UT", trt_level = "IFNG_4h"
)

out_obj <- list(
  pmcid = "PMC10229128",
  doi = "10.7554/eLife.82617",
  journal = "eLife",
  year = 2023,
  accession = "GSE202574 (RNA-seq SubSeries GSE202573)",
  design = "~ treatment (rowSums > 1)",
  shrinkage = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    WT_IFNG_4h_vs_UT = res_wt_ifng,
    IFNG_KO_vs_WT = res_ifng_ko,
    UT_KO_vs_WT = res_ut_ko,
    ALL_IFNG_4h_vs_UT = res_all_ifng
  )
)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON to:", out_json, "\n")
