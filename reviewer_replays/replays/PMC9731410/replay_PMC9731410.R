#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9731410)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9731410
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9731410
# Title:   Whole blood transcriptomics in cystic fibrosis patients who progress
#          to nontuberculous mycobacterial pulmonary disease (NTM-PD)
# Authors: Caverly et al., PLOS ONE (2022)
# DOI:     10.1371/journal.pone.0278357 | PMCID: PMC9731410
# Accessions: GSE205161 (GSE205161_deseq_counts.csv.gz: ComBat-seq batch-adjusted
#             integer counts, n=41 [12 ntm_disease vs 29 not_ntm_disease, excluding
#             outlier CFB2006]; sensitivity on GSE205161_raw_counts.csv.gz, n=42)
# Design:  ~ outcome (ref = "not_ntm_disease")
# Shrinkage: lfcShrink(..., coef = "outcome_ntm_disease_vs_not_ntm_disease", type = "apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("=== Replay PMC9731410 (GSE205161 CF Whole-Blood NTM-PD) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "| apeglm:", as.character(packageVersion("apeglm")),
    "| limma:", as.character(packageVersion("limma")), "\n")

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9731410")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9731410", "replay_PMC9731410.json")

meta_all <- read.csv(file.path(data_dir, "metadata_GSE205161.csv"), stringsAsFactors = FALSE)
rownames(meta_all) <- meta_all$sample_id

run_one <- function(cts_file, label) {
  cat(sprintf("\n--- Running %s (%s) ---\n", label, basename(cts_file)))
  df <- read.csv(gzfile(cts_file), check.names = FALSE, stringsAsFactors = FALSE)
  gids <- df[[1]]
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- gids
  storage.mode(mat) <- "integer"

  sids <- intersect(colnames(mat), rownames(meta_all))
  mat <- mat[, sids, drop = FALSE]
  md  <- meta_all[sids, , drop = FALSE]
  md$outcome <- relevel(factor(md$outcome), ref = "not_ntm_disease")

  cat("Sample counts by outcome:\n")
  print(table(md$outcome))
  cat("Matrix dim:", nrow(mat), "x", ncol(mat), "\n")

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = md, design = ~ outcome)
  dds <- DESeq(dds)

  coef_name <- "outcome_ntm_disease_vs_not_ntm_disease"
  stopifnot(coef_name %in% resultsNames(dds))

  res_uns <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm")

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm")

  rep_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  rep_flag[is.na(rep_flag)] <- FALSE

  tested <- !is.na(res_bug$padj)
  sig05  <- tested & (res_bug$padj < 0.05)
  sig30  <- tested & (res_bug$padj < 0.30)

  lb <- res_bug$log2FoldChange
  lf <- res_fix$log2FoldChange
  lu <- res_uns$log2FoldChange
  dl <- lb - lf

  flip_all <- !is.na(lb) & !is.na(lf) & (sign(lb) * sign(lf) < 0)
  flip_sig <- sig05 & flip_all
  flip_sig30 <- sig30 & flip_all
  d_ge1_sig <- sig05 & !is.na(dl) & (abs(dl) >= 1.0)
  max_d_sig <- if (any(sig05 & !is.na(dl))) max(abs(dl[sig05]), na.rm = TRUE) else 0.0
  max_d_sig30 <- if (any(sig30 & !is.na(dl))) max(abs(dl[sig30]), na.rm = TRUE) else 0.0

  cat(sprintf("[%s] tested=%d | replaced=%d | total_flips=%d | sig05=%d | sig05_flips=%d | sig30=%d | sig30_flips=%d | sig05_d>=1=%d | max_d_sig05=%.6f\n",
              label, sum(tested), sum(rep_flag), sum(flip_all), sum(sig05), sum(flip_sig), sum(sig30), sum(flip_sig30), sum(d_ge1_sig), max_d_sig))

  # Orthogonal limma-voom & Wilcoxon AUC
  norm_cts <- counts(dds, normalized = TRUE)
  design_m <- model.matrix(~ outcome, data = md)
  keep_v   <- rowSums(mat > 0) > 0
  v <- limma::voom(mat[keep_v, , drop = FALSE], design_m, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design_m))
  voom_lfc <- setNames(rep(NA_real_, nrow(mat)), rownames(mat))
  voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, 2]

  i_case <- which(md$outcome == "ntm_disease")
  i_ctrl <- which(md$outcome == "not_ntm_disease")

  eval_flips <- function(idx_vec) {
    vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
    top_list <- list()
    if (length(idx_vec) > 0) {
      ord <- idx_vec[order(abs(dl[idx_vec]), decreasing = TRUE)]
      for (k in seq_along(ord)) {
        g <- ord[k]
        gid <- rownames(dds)[g]
        x1 <- as.numeric(norm_cts[g, i_case])
        x0 <- as.numeric(norm_cts[g, i_ctrl])
        auc <- as.numeric(suppressWarnings(wilcox.test(x1, x0))$statistic) / (length(x1) * length(x0))
        ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
        vv <- unname(voom_lfc[gid])
        vs <- if (!is.na(vv) && vv != 0) sign(vv) else 0
        fs <- sign(lf[g])
        if (vs != 0) { vt <- vt + 1L; if (vs == fs) vf <- vf + 1L }
        if (ws != 0) { wt <- wt + 1L; if (ws == fs) wf <- wf + 1L }
        if (k <= 20) {
          top_list[[length(top_list) + 1]] <- list(
            gene = gid,
            lfc_buggy = lb[g],
            lfc_fixed = lf[g],
            lfc_unshrunk = lu[g],
            delta = dl[g],
            abs_delta = abs(dl[g]),
            padj = res_bug$padj[g],
            baseMean = res_bug$baseMean[g],
            voom_lfc = vv,
            wilcox_auc = auc
          )
        }
      }
    }
    list(voom_fixed = vf, voom_total = vt, wilcox_fixed = wf, wilcox_total = wt, top = top_list)
  }

  f05 <- eval_flips(which(flip_sig))
  f30 <- eval_flips(which(flip_sig30))

  # Top shifted genes among padj<0.05 (even if 0 flips)
  top_shifts <- list()
  sig_rep_idx <- which(sig05 & rep_flag & !is.na(dl))
  if (length(sig_rep_idx) > 0) {
    ord_s <- sig_rep_idx[order(abs(dl[sig_rep_idx]), decreasing = TRUE)]
    for (g in head(ord_s, 10)) {
      top_shifts[[length(top_shifts) + 1]] <- list(
        gene = rownames(dds)[g],
        lfc_buggy = lb[g],
        lfc_fixed = lf[g],
        lfc_unshrunk = lu[g],
        delta = dl[g],
        abs_delta = abs(dl[g]),
        padj = res_bug$padj[g],
        baseMean = res_bug$baseMean[g]
      )
    }
  }

  list(
    label = label,
    sample_sizes = as.list(table(md$outcome)),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(sum(rep_flag)),
    n_sig_padj05 = as.integer(sum(sig05)),
    n_sig_padj30 = as.integer(sum(sig30)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_flips_padj30 = as.integer(sum(flip_sig30)),
    n_sig_delta_ge_1 = as.integer(sum(d_ge1_sig)),
    max_abs_delta_sig = max_d_sig,
    max_abs_delta_sig30 = max_d_sig30,
    voom_fixed = f05$voom_fixed,
    voom_total = f05$voom_total,
    wilcox_fixed = f05$wilcox_fixed,
    wilcox_total = f05$wilcox_total,
    top_sig_flips = f05$top,
    top_sig_flips_padj30 = f30$top,
    top_sig_shifts = top_shifts
  )
}

res_primary <- run_one(file.path(data_dir, "GSE205161_deseq_counts.csv.gz"), "author_combatseq_deseq_counts_n41")
res_raw     <- run_one(file.path(data_dir, "GSE205161_raw_counts.csv.gz"),   "raw_counts_n42_sensitivity")

out <- list(
  pmcid = "PMC9731410",
  primary_contrast = "ntm_disease_vs_not_ntm_disease_GSE205161_deseq_counts",
  design = "~ outcome",
  shrinkage_type = "apeglm",
  primary = res_primary,
  sensitivity_raw_n42 = res_raw
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
