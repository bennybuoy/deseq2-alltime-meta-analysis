#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11157763)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11157763
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type="normal") Cook's-replacement replay for PMC11157763
# Soelter et al. (2024) Cell Communication and Signaling
# Author repo: github.com/lasseignelab/230313_TS_CCCinHumanAD
# Dataset: Sadick et al. (GSE167490, 10 AD vs 7 CTRL, design = ~ group_id, lfcShrink type = "normal")

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11157763")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC11157763_results.json")

obj <- readRDS(file.path(data_dir, "sadick_pseudobulk.rds"))
counts_ls <- obj$counts_ls
meta_all <- obj$metadata
rownames(meta_all) <- meta_all$sample_id

calc_auc <- function(norm_mat, idx1, idx0) {
  n1 <- length(idx1)
  n0 <- length(idx0)
  sub <- norm_mat[, c(idx1, idx0), drop = FALSE]
  apply(sub, 1, function(x) {
    r <- rank(x)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

results_list <- list()
idx_out <- 0L

for (ct in names(counts_ls)) {
  cts <- counts_ls[[ct]]
  cd <- meta_all[colnames(cts), , drop = FALSE]
  cd$group_id <- relevel(factor(cd$group_id), ref = "CTRL")

  # Match author gene set from published CSV if available (30,824 genes expressed in >=10 cells)
  pub_csv <- file.path(data_dir, "published_de", paste0(ct, "_group_id_AD_vs_CTRL_all_genes_final.csv"))
  pub <- if (file.exists(pub_csv)) read.csv(pub_csv, stringsAsFactors = FALSE) else NULL
  if (!is.null(pub)) {
    keep_g <- intersect(pub$gene, rownames(cts))
    cts <- cts[keep_g, , drop = FALSE]
  } else {
    cts <- cts[rowSums(cts) > 0, , drop = FALSE]
  }

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = ~ group_id)
  dds <- suppressMessages(DESeq(dds))
  has_rep <- "replaceCounts" %in% assayNames(dds)
  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  # Exact author call from functions_CCCinAD_tms.R (deseq2_dea):
  contrast <- "group_id_AD_vs_CTRL"
  res_raw <- results(dds, name = contrast, alpha = 0.05)
  res_bug <- suppressMessages(lfcShrink(dds, coef = contrast, res = res_raw, type = "normal"))
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = contrast, res = res_raw, type = "normal"))

  replaced_flag <- if (has_rep) {
    rowSums(counts(dds, normalized = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_raw$padj
  stat <- res_raw$stat
  valid <- !is.na(lfc_bug) & !is.na(lfc_fix) & !is.na(padj)
  sig <- valid & (padj < 0.05)

  sign_flip_all <- valid & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  sign_flip_sig <- sig & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  abs_delta <- abs(lfc_bug - lfc_fix)
  sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(valid)) max(abs_delta[valid], na.rm = TRUE) else 0

  # Orthogonal validation: limma-voom + Wilcoxon AUC
  dge <- DGEList(counts = cts)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ group_id, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "group_idAD"]
  norm_cts <- counts(dds, normalized = TRUE)
  idx_ad <- which(cd$group_id == "AD")
  idx_ct <- which(cd$group_id == "CTRL")

  n_sig_flips_val <- sum(sign_flip_sig)
  voom_agree_n <- 0L
  auc_agree_n <- 0L
  if (n_sig_flips_val > 0) {
    sf_idx <- which(sign_flip_sig)
    auc_sf <- calc_auc(norm_cts[sf_idx, , drop = FALSE], idx_ad, idx_ct)
    voom_agree_n <- sum(sign(voom_lfc[sf_idx]) == sign(lfc_fix[sf_idx]))
    auc_agree_n <- sum((auc_sf > 0.5 & lfc_fix[sf_idx] > 0) | (auc_sf < 0.5 & lfc_fix[sf_idx] < 0))
  }

  # Published CSV comparison (baseMean & LFC correlation)
  pub_check <- list(available = !is.null(pub))
  if (!is.null(pub)) {
    rownames(pub) <- pub$gene
    common <- intersect(rownames(res_bug), rownames(pub))
    ok_bm <- !is.na(pub[common, "baseMean"]) & !is.na(res_raw[common, "baseMean"])
    pub_check$cor_baseMean_pearson <- cor(pub[common[ok_bm], "baseMean"], res_raw[common[ok_bm], "baseMean"])
    pub_check$cor_baseMean_spearman <- cor(pub[common[ok_bm], "baseMean"], res_raw[common[ok_bm], "baseMean"], method = "spearman")
    ok_l <- !is.na(pub[common, "log2FoldChange"]) & !is.na(res_bug[common, "log2FoldChange"]) & !is.na(res_fix[common, "log2FoldChange"])
    pub_check$cor_lfc_buggy <- cor(pub[common[ok_l], "log2FoldChange"], res_bug[common[ok_l], "log2FoldChange"])
    pub_check$cor_lfc_fixed <- cor(pub[common[ok_l], "log2FoldChange"], res_fix[common[ok_l], "log2FoldChange"])
  }

  # Top genes: sig flips, sig delta >= 0.5, or top non-sig flips
  interest_idx <- which(sign_flip_sig | (sig & abs_delta >= 0.3))
  if (length(interest_idx) == 0 && any(sign_flip_all)) {
    ord_ns <- order(-abs_delta * as.numeric(sign_flip_all))
    interest_idx <- head(ord_ns[sign_flip_all[ord_ns]], 10)
  }
  top_genes <- list()
  if (length(interest_idx) > 0) {
    ord <- interest_idx[order(-as.numeric(sign_flip_sig[interest_idx]), -abs_delta[interest_idx])]
    ord <- head(ord, 20)
    auc_ord <- calc_auc(norm_cts[ord, , drop = FALSE], idx_ad, idx_ct)
    for (k in seq_along(ord)) {
      i <- ord[k]
      gid <- rownames(res_bug)[i]
      top_genes[[k]] <- list(
        gene = gid,
        baseMean = res_raw$baseMean[i],
        stat = stat[i],
        padj = padj[i],
        lfc_unshrunk = res_raw$log2FoldChange[i],
        lfc_buggy = lfc_bug[i],
        lfc_fixed = lfc_fix[i],
        abs_delta = abs_delta[i],
        sign_flip = sign_flip_all[i],
        replaced = replaced_flag[i],
        voom_lfc = unname(voom_lfc[i]),
        wilcoxon_auc = unname(auc_ord[k]),
        pub_lfc = if (!is.null(pub) && gid %in% rownames(pub)) pub[gid, "log2FoldChange"] else NA,
        pub_stat = if (!is.null(pub) && gid %in% rownames(pub)) pub[gid, "stat"] else NA,
        pub_padj = if (!is.null(pub) && gid %in% rownames(pub)) pub[gid, "padj"] else NA
      )
    }
  }

  cat(sprintf("%-20s (n=%d AD vs %d CTRL): tested=%5d sig=%3d repl=%3d flips_all=%3d flips_sig=%2d sig_d>=1=%2d max_d_sig=%.4f max_d_all=%.4f | pub_bm_r=%.4f (rho=%.4f)\n",
              ct, length(idx_ad), length(idx_ct), sum(valid), sum(sig), sum(replaced_flag),
              sum(sign_flip_all), n_sig_flips_val, sum(sig_delta_ge_1), max_abs_delta_sig, max_abs_delta_all,
              ifelse(is.null(pub_check$cor_baseMean_pearson), NA, pub_check$cor_baseMean_pearson),
              ifelse(is.null(pub_check$cor_baseMean_spearman), NA, pub_check$cor_baseMean_spearman)))
  flush.console()

  idx_out <- idx_out + 1L
  results_list[[idx_out]] <- list(
    cell_type = ct,
    n_ad = length(idx_ad),
    n_ctrl = length(idx_ct),
    n_genes_input = nrow(cts),
    n_genes_tested = sum(valid),
    n_sig_padj05 = sum(sig),
    n_replaced = sum(replaced_flag),
    n_total_flips = sum(sign_flip_all),
    n_sig_flips = n_sig_flips_val,
    n_sig_delta_ge_1 = sum(sig_delta_ge_1),
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_n = voom_agree_n,
    auc_agree_n = auc_agree_n,
    published_check = pub_check,
    top_genes = top_genes
  )
}

out <- list(
  pmcid = "PMC11157763",
  dataset = "Sadick_GSE167490",
  design = "~ group_id",
  shrinkage_type = "normal",
  contrasts = results_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved", out_json, "\n")
