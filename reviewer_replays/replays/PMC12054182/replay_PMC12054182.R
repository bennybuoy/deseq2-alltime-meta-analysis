#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12054182)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12054182
# ---------------------------------------------------------------------------
# Standalone replay script for PMC12054182
# (Guerin et al., Microbiology Spectrum 2025, doi:10.1128/spectrum.02654-24)
# Replays exact author GitHub code (Figure1/README.md lines 139-195) on Zenodo 6983365
# Pelago_GeneExpression_TaraOceans_raw_count.tab + Environmental_metadata.tab:
#   design = ~ nitrate_quantity (69 low-nitrate [<2 uM] vs 43 high-nitrate [>2 uM], N = 112)
#   lfcShrink(dds, coef = "nitrate_quantity_low_vs_high", type = "normal")
# Compares default buggy lfcShrink (❌) vs replacement-consistent fixed lfcShrink (✅),
# extracts cutoff-discordant genes (padj < 0.01 & LFC > 2 / > 1 / < -1),
# and computes limma-voom & Wilcoxon AUC agreement.

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

# Auto-detect local vs compute-host data directory
local_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12054182")
remote_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12054182")
data_dir <- if (file.exists(file.path(local_dir, "Pelago_GeneExpression_TaraOceans_raw_count.tab"))) local_dir else remote_dir
meta_path <- if (file.exists(file.path(data_dir, "Environmental_metadata.tab"))) {
  file.path(data_dir, "Environmental_metadata.tab")
} else {
  file.path(data_dir, "github_repo/Figure1/Environmental_metadata.tab")
}

cat("Using data_dir:", data_dir, "\n")

raw_df <- read.table(file.path(data_dir, "Pelago_GeneExpression_TaraOceans_raw_count.tab"),
                     header = TRUE, row.names = 1, check.names = FALSE, sep = "\t")
meta <- read.table(meta_path, row.names = 1, header = TRUE)

# Exact author metadata filter (Figure1/README.md lines 146-159)
meta$nitrate_quantity <- ifelse(is.na(meta$Nitrate_median), NA_character_,
                         ifelse(meta$Nitrate_median < 2, "low",
                         ifelse(meta$Nitrate_median > 2, "high", NA_character_)))
sampleInfo <- meta[!is.na(meta$nitrate_quantity), , drop = FALSE]
sampleInfo <- sampleInfo[order(rownames(sampleInfo)), , drop = FALSE]
sampleInfo$nitrate_quantity <- factor(sampleInfo$nitrate_quantity, levels = c("high", "low"))

common_samples <- intersect(rownames(sampleInfo), colnames(raw_df))
sampleInfo <- sampleInfo[common_samples, , drop = FALSE]
counts_all <- as.matrix(raw_df[, common_samples, drop = FALSE])
storage.mode(counts_all) <- "integer"

cat(sprintf("Samples matched: N=%d (low=%d, high=%d); total rows=%d\n",
            ncol(counts_all),
            sum(sampleInfo$nitrate_quantity == "low"),
            sum(sampleInfo$nitrate_quantity == "high"),
            nrow(counts_all)))

calc_wilcox_auc <- function(norm_vec, idx_num, idx_den) {
  x <- norm_vec[idx_num]; y <- norm_vec[idx_den]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_audit <- function(count_mat, col_df, shrink_type, label) {
  dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = col_df, design = ~ nitrate_quantity)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2] # nitrate_quantity_low_vs_high

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = shrink_type, quiet = TRUE)

  dds_rep <- dds
  n_replaced <- 0L
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    n_replaced <- sum(rowSums(counts(dds) != counts(dds, replaced = TRUE)) > 0)
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = shrink_type, quiet = TRUE)

  padj_v <- res_mle$padj
  b_lfc <- res_bug$log2FoldChange
  f_lfc <- res_fix$log2FoldChange
  valid <- !is.na(padj_v) & !is.na(b_lfc) & !is.na(f_lfc)

  n_tested  <- sum(!is.na(padj_v))
  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- flips_all & (padj_v < 0.05)
  flips_p01 <- flips_all & (padj_v < 0.01)
  sig_d1    <- valid & (padj_v < 0.05) & (abs(b_lfc - f_lfc) >= 1)
  max_d_sig <- if (any(valid & padj_v < 0.05)) max(abs(b_lfc[valid & padj_v < 0.05] - f_lfc[valid & padj_v < 0.05])) else 0
  max_d_all <- if (any(valid)) max(abs(b_lfc[valid] - f_lfc[valid])) else 0

  # Paper cutoffs (padj < 0.01 & LFC > 2 [pub 6], LFC > 1 [pub 375], LFC < -1 [pub 20])
  up2_b <- valid & padj_v < 0.01 & b_lfc > 2
  up2_f <- valid & padj_v < 0.01 & f_lfc > 2
  up1_b <- valid & padj_v < 0.01 & b_lfc > 1
  up1_f <- valid & padj_v < 0.01 & f_lfc > 1
  dn1_b <- valid & padj_v < 0.01 & b_lfc < -1
  dn1_f <- valid & padj_v < 0.01 & f_lfc < -1

  # limma-voom & Wilcoxon AUC
  mm <- model.matrix(~ nitrate_quantity, data = col_df)
  keep_v <- rowSums(counts(dds) > 0) >= 2
  v <- voom(counts(dds)[keep_v, ], design = mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  v_lfc <- fit$coefficients[, "nitrate_quantitylow"]
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_low  <- which(col_df$nitrate_quantity == "low")
  idx_high <- which(col_df$nitrate_quantity == "high")

  # Agreement on ALL sign flips (including non-sig)
  voom_all_ok <- 0L; auc_all_ok <- 0L
  if (sum(flips_all) > 0) {
    for (i in which(flips_all)) {
      g <- rownames(res_mle)[i]
      vl <- if (g %in% names(v_lfc)) unname(v_lfc[g]) else NA_real_
      auc <- calc_wilcox_auc(norm_cnt[g, ], idx_low, idx_high)
      if (!is.na(vl) && sign(vl) == sign(f_lfc[i])) voom_all_ok <- voom_all_ok + 1L
      if (sign(auc - 0.5) == sign(f_lfc[i])) auc_all_ok <- auc_all_ok + 1L
    }
  }

  # Extract cutoff-discordant genes and top shifted sig05 genes
  make_row <- function(i, tag = "") {
    g <- rownames(res_mle)[i]
    vl <- if (g %in% names(v_lfc)) unname(v_lfc[g]) else NA_real_
    auc <- calc_wilcox_auc(norm_cnt[g, ], idx_low, idx_high)
    list(
      gene = g,
      tag = tag,
      baseMean = unname(res_mle$baseMean[i]),
      padj = unname(padj_v[i]),
      mle_lfc = unname(res_mle$log2FoldChange[i]),
      buggy_lfc = unname(b_lfc[i]),
      fixed_lfc = unname(f_lfc[i]),
      abs_delta = abs(unname(b_lfc[i] - f_lfc[i])),
      voom_lfc = vl,
      wilcoxon_auc = auc,
      voom_agrees_fixed = (!is.na(vl) && sign(vl) == sign(f_lfc[i])),
      auc_agrees_fixed = (sign(auc - 0.5) == sign(f_lfc[i]))
    )
  }

  disc_list <- list()
  for (i in which(up2_b != up2_f)) disc_list[[length(disc_list) + 1]] <- make_row(i, if (up2_b[i]) "lost_up_LFC>2" else "gained_up_LFC>2")
  for (i in which(up1_b != up1_f)) disc_list[[length(disc_list) + 1]] <- make_row(i, if (up1_b[i]) "lost_up_LFC>1" else "gained_up_LFC>1")
  for (i in which(dn1_b != dn1_f)) disc_list[[length(disc_list) + 1]] <- make_row(i, if (dn1_b[i]) "lost_dn_LFC<-1" else "gained_dn_LFC<-1")

  sig_idx <- which(valid & padj_v < 0.05)
  ord_sig <- sig_idx[order(-abs(b_lfc[sig_idx] - f_lfc[sig_idx]))]
  top_sig_shifts <- lapply(head(ord_sig, 10), function(i) make_row(i, "top_sig05_shift"))

  cat(sprintf("\n=== %s (%s, N=%d, genes=%d) ===\n", label, shrink_type, ncol(count_mat), nrow(count_mat)))
  cat(sprintf("n_tested=%d, n_replaced=%d, total_flips=%d, sig05_flips=%d (padj<0.01: %d), sig_d>=1=%d, max|d|_sig=%.4f, max|d|_all=%.4f\n",
              n_tested, n_replaced, sum(flips_all), sum(flips_sig), sum(flips_p01), sum(sig_d1), max_d_sig, max_d_all))
  cat(sprintf("Consensus on ALL %d flips (non-sig): limma-voom=%d/%d, Wilcoxon AUC=%d/%d\n",
              sum(flips_all), voom_all_ok, sum(flips_all), auc_all_ok, sum(flips_all)))
  cat(sprintf("Paper check (padj<0.01): up(LFC>2)=%d->%d [pub 6], up(LFC>1)=%d->%d [pub 375], dn(LFC<-1)=%d->%d [pub 20]\n",
              sum(up2_b), sum(up2_f), sum(up1_b), sum(up1_f), sum(dn1_b), sum(dn1_f)))
  if (length(disc_list) > 0) {
    cat("Cutoff-discordant significant genes (buggy ❌ -> fixed ✅):\n")
    for (r in disc_list) {
      cat(sprintf("  [%-15s] %-14s baseMean=%.1f padj=%.2e | MLE=%+.4f | bug=%+.4f ❌ | fix=%+.4f ✅ | |d|=%.4f | voom=%+.4f | AUC=%.3f\n",
                  r$tag, r$gene, r$baseMean, r$padj, r$mle_lfc, r$buggy_lfc, r$fixed_lfc, r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }
  cat("Top 5 shifted padj<0.05 genes:\n")
  for (r in head(top_sig_shifts, 5)) {
    cat(sprintf("  %-14s baseMean=%.1f padj=%.2e | MLE=%+.4f | bug=%+.4f ❌ | fix=%+.4f ✅ | |d|=%.4f | voom=%+.4f | AUC=%.3f\n",
                r$gene, r$baseMean, r$padj, r$mle_lfc, r$buggy_lfc, r$fixed_lfc, r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
  }

  list(
    label = label,
    shrink_type = shrink_type,
    n_genes_input = nrow(count_mat),
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_p01_flips = sum(flips_p01),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = max_d_sig,
    max_abs_delta_all = max_d_all,
    voom_agree_fixed_all_flips = sprintf("%d/%d", voom_all_ok, sum(flips_all)),
    wilcox_auc_agree_fixed_all_flips = sprintf("%d/%d", auc_all_ok, sum(flips_all)),
    paper_deg_counts = list(
      up_p01_lfc2_buggy = sum(up2_b),
      up_p01_lfc2_fixed = sum(up2_f),
      up_p01_lfc1_buggy = sum(up1_b),
      up_p01_lfc1_fixed = sum(up1_f),
      dn_p01_lfc1_buggy = sum(dn1_b),
      dn_p01_lfc1_fixed = sum(dn1_f)
    ),
    cutoff_discordant_genes = disc_list,
    top_sig05_shifts = top_sig_shifts
  )
}

# Primary: exact author GitHub code (all 15,679 rows in raw_count.tab, type = "normal")
res_primary <- run_audit(counts_all, sampleInfo, "normal", "Primary_GitHub_Exact_normal")

# Sensitivity: >=10 reads in >=10 samples (15,378 genes, type = "normal")
keep_10 <- rowSums(counts_all >= 10) >= 10
res_filt <- run_audit(counts_all[keep_10, ], sampleInfo, "normal", "Sensitivity_Filter10in10_normal")

out_list <- list(
  primary_normal = res_primary,
  sensitivity_filtered_normal = res_filt
)
out_json <- file.path(data_dir, "replay_PMC12054182_summary.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_list, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nSaved summary to:", out_json, "\n")
