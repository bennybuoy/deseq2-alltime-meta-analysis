#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12027099)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12027099
# ---------------------------------------------------------------------------
# Standalone replay & shrinkage-verification script for PMC12027099
# Li et al., Int J Mol Sci (2025-04-08), DOI: 10.3390/ijms26083483
# "Pre-Existing Allergic Inflammation Alters Both Innate and Adaptive Immune
#  Responses in Mice Co-Infected with Influenza Virus"
#
# Data: GEO GSE293097 (GSE293097_Melgert_et_al_raw_counts.csv.gz,
#                      GSE293097_series_matrix.txt.gz)
# 36 mice: 9 Saline/Saline (Control.Control), 9 HDM/Saline (HDM.Control),
#          9 Saline/Influenza (Control.Viral), 9 HDM/Influenza (HDM.Viral)
# Design: ~ HDM * Influenza (2x2 factorial interaction design, n = 9 per cell)
#
# Purpose:
#   1. Empirically verify against Figure S5A/B volcano plots (Epas1, Gm44148,
#      Oas1h, Il27, Phf11, Chrm2, Olfr526, Olfr527, Tnc, Blk, etc.) whether
#      PMC12027099 (which cites Love 2014 [63] + Zhu 2019 [64]) actually used
#      apeglm shrinkage or unshrunk MLE.
#   2. Compare buggy default lfcShrink(type="apeglm") (X) vs fixed replaced-counts
#      lfcShrink(type="apeglm") (OK) across all 3 contrasts:
#      - HDM_HDM_vs_Control
#      - Influenza_Viral_vs_Control
#      - HDMHDM.InfluenzaViral (interaction)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12027099")
out_json <- file.path(base_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Parse GSE293097_series_matrix.txt.gz
sm_lines <- readLines(gzfile(file.path(base_dir, "GSE293097_series_matrix.txt.gz")))
parse_sm_row <- function(prefix) {
  ln <- sm_lines[startsWith(sm_lines, paste0(prefix, "\t"))][1]
  vals <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}

titles <- parse_sm_row("!Sample_title")
gsms   <- parse_sm_row("!Sample_geo_accession")
descs  <- parse_sm_row("!Sample_description")
lib_ids <- sub("^Library name:\\s*", "", descs)

coldata <- data.frame(
  gsm = gsms,
  sample_id = lib_ids,
  title = titles,
  HDM = factor(ifelse(grepl("HDM", titles), "HDM", "Control"), levels = c("Control", "HDM")),
  Influenza = factor(ifelse(grepl("Influenza", titles), "Viral", "Control"), levels = c("Control", "Viral")),
  stringsAsFactors = FALSE
)
rownames(coldata) <- coldata$sample_id
cat("Sample counts (HDM x Influenza):\n")
print(table(coldata$HDM, coldata$Influenza))

# 2. Load raw integer count matrix (strip UTF-8 BOM if present)
cnt_df <- read.csv(
  gzfile(file.path(base_dir, "GSE293097_Melgert_et_al_raw_counts.csv.gz")),
  row.names = 1, check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(all(coldata$sample_id %in% colnames(cnt_df)))
cnt_mat <- as.matrix(cnt_df[, coldata$sample_id, drop = FALSE])
storage.mode(cnt_mat) <- "integer"
cat("Loaded count matrix:", nrow(cnt_mat), "genes x", ncol(cnt_mat), "samples\n")

# Filter out all-zero rows (and check standard prefilter rowSums >= 10)
keep <- rowSums(cnt_mat) >= 10
cnt_filt <- cnt_mat[keep, , drop = FALSE]
cat("After rowSums >= 10 filter:", nrow(cnt_filt), "genes\n")

# 3. Fit DESeq2 with ~ HDM * Influenza
dds <- DESeqDataSetFromMatrix(
  countData = cnt_filt,
  colData   = coldata,
  design    = ~ HDM * Influenza
)
dds <- DESeq(dds)
cat("sum(dds$replaceable):", sum(dds$replaceable),
    "| replaceCounts present:", "replaceCounts" %in% assayNames(dds), "\n")
replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
cat("Total genes with Cook's replacement:", sum(replaced_flag), "/", nrow(dds), "\n")

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

mm <- model.matrix(~ HDM * Influenza, data = coldata)
v <- voom(counts(dds), mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))

norm_counts <- counts(dds, normalized = TRUE)

# Empirical check of volcano LFC ranges (MLE vs apeglm) for Figure S5A/B!
# Figure S5A: HDM_HDM_vs_Control (X-axis -5 to +5; top gene Epas1 ENSMUSG00000024140, Olfr526, Olfr527, Tnc, Blk)
# Figure S5B: Influenza_Viral_vs_Control (X-axis -6 to +6; top gene Gm44148, Oas1h, Il27, Phf11, Chrm2)
coef_names <- resultsNames(dds)[-1]
cat("resultsNames(dds)[-1]:", paste(coef_names, collapse = ", "), "\n")

contrast_results <- list()

for (coef_name in coef_names) {
  cat("\n============================================================\n")
  cat("Contrast:", coef_name, "\n")

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Map coef_name to limma mm column
  voom_coef <- switch(coef_name,
    "HDM_HDM_vs_Control" = "HDMHDM",
    "Influenza_Viral_vs_Control" = "InfluenzaViral",
    "HDMHDM.InfluenzaViral" = "HDMHDM:InfluenzaViral"
  )
  voom_tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")

  df <- data.frame(
    gene_id     = rownames(dds),
    baseMean    = res_mle$baseMean,
    mle_lfc     = res_mle$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    fixed_lfc   = res_fix$log2FoldChange,
    pvalue      = res_mle$pvalue,
    padj        = res_mle$padj,
    is_replaced = replaced_flag,
    voom_lfc    = voom_tt[rownames(dds), "logFC"],
    voom_padj   = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05     <- !is.na(df$padj) & df$padj < 0.05

  # Compare MLE vs apeglm LFC ranges (empirical test against Fig S5A [-5,5] & S5B [-6,6] & Fig 7A!)
  non_sig <- !is.na(df$padj) & df$padj >= 0.05
  cat(sprintf("Empirical volcano range check:\n"))
  cat(sprintf("  MLE LFC range (all tested):    [%.2f, %.2f] | (non-sig padj>=0.05): [%.2f, %.2f] | max |MLE| among padj<0.05: %.2f\n",
              min(df$mle_lfc, na.rm=TRUE), max(df$mle_lfc, na.rm=TRUE),
              min(df$mle_lfc[non_sig], na.rm=TRUE), max(df$mle_lfc[non_sig], na.rm=TRUE),
              max(abs(df$mle_lfc[df$sig05]), na.rm=TRUE)))
  cat(sprintf("  apeglm LFC range (all tested): [%.2f, %.2f] | (non-sig padj>=0.05): [%.2f, %.2f] | max |apeglm| among padj<0.05: %.2f\n",
              min(df$buggy_lfc, na.rm=TRUE), max(df$buggy_lfc, na.rm=TRUE),
              min(df$buggy_lfc[non_sig], na.rm=TRUE), max(df$buggy_lfc[non_sig], na.rm=TRUE),
              max(abs(df$buggy_lfc[df$sig05]), na.rm=TRUE)))

  # Print top 5 genes by p-value to compare directly against Fig S5A/B labels!
  top_p <- df[order(df$pvalue), , drop = FALSE]
  cat("Top 5 by p-value (for Figure S5A/B check):\n")
  print(head(top_p[, c("gene_id", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "pvalue", "padj")], 5))

  sig_flips_df <- df[df$sig05 & df$sign_flip, , drop = FALSE]
  if (nrow(sig_flips_df) > 0) {
    # For main effects, Wilcoxon AUC between corresponding 2 groups; for interaction, DiD rank check
    if (coef_name == "HDM_HDM_vs_Control") {
      c_mask <- coldata$HDM == "HDM" & coldata$Influenza == "Control"
      r_mask <- coldata$HDM == "Control" & coldata$Influenza == "Control"
      sig_flips_df$wilcox_auc <- vapply(sig_flips_df$gene_id, function(g) {
        calc_wilcox_auc(norm_counts[g, c_mask], norm_counts[g, r_mask])
      }, numeric(1))
    } else if (coef_name == "Influenza_Viral_vs_Control") {
      c_mask <- coldata$HDM == "Control" & coldata$Influenza == "Viral"
      r_mask <- coldata$HDM == "Control" & coldata$Influenza == "Control"
      sig_flips_df$wilcox_auc <- vapply(sig_flips_df$gene_id, function(g) {
        calc_wilcox_auc(norm_counts[g, c_mask], norm_counts[g, r_mask])
      }, numeric(1))
    } else {
      sig_flips_df$wilcox_auc <- NA_real_
    }
    sig_flips_df$voom_agrees_with <- ifelse(
      sign(sig_flips_df$voom_lfc) == sign(sig_flips_df$fixed_lfc), "fixed",
      ifelse(sign(sig_flips_df$voom_lfc) == sign(sig_flips_df$buggy_lfc), "buggy", "tie")
    )
    sig_flips_df$wilcox_agrees_with <- ifelse(
      is.na(sig_flips_df$wilcox_auc), "na_interaction",
      ifelse((sig_flips_df$wilcox_auc > 0.5 & sig_flips_df$fixed_lfc > 0) |
             (sig_flips_df$wilcox_auc < 0.5 & sig_flips_df$fixed_lfc < 0), "fixed",
             ifelse((sig_flips_df$wilcox_auc > 0.5 & sig_flips_df$buggy_lfc > 0) |
                    (sig_flips_df$wilcox_auc < 0.5 & sig_flips_df$buggy_lfc < 0), "buggy", "tie"))
    )
    sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
  }

  n_tested      <- sum(!is.na(df$pvalue))
  n_padj_non_na <- sum(!is.na(df$padj))
  n_rep         <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips   <- nrow(sig_flips_df)
  n_sig_d1      <- sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE)
  sig_df        <- df[df$sig05, , drop = FALSE]
  max_abs_d_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("Summary: n_tested=%d | n_replaced=%d | n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f\n",
              n_tested, n_rep, n_total_flips, n_sig_flips, n_sig_d1, max_abs_d_sig))
  if (nrow(sig_flips_df) > 0) {
    print(head(sig_flips_df[, c("gene_id", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "voom_agrees_with", "wilcox_agrees_with")], 15))
  }

  contrast_results[[coef_name]] <- list(
    coef = coef_name,
    n_genes_tested = n_tested,
    n_padj_non_na = n_padj_non_na,
    n_replaced = n_rep,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_d1,
    max_abs_delta_sig = round(max_abs_d_sig, 6),
    mle_range_all = c(round(min(df$mle_lfc, na.rm=TRUE), 3), round(max(df$mle_lfc, na.rm=TRUE), 3)),
    mle_range_nonsig = c(round(min(df$mle_lfc[non_sig], na.rm=TRUE), 3), round(max(df$mle_lfc[non_sig], na.rm=TRUE), 3)),
    apeglm_range_all = c(round(min(df$buggy_lfc, na.rm=TRUE), 3), round(max(df$buggy_lfc, na.rm=TRUE), 3)),
    apeglm_range_nonsig = c(round(min(df$buggy_lfc[non_sig], na.rm=TRUE), 3), round(max(df$buggy_lfc[non_sig], na.rm=TRUE), 3)),
    limma_voom_agreement = list(
      fixed = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_with == "fixed") else 0,
      buggy = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_with == "buggy") else 0,
      total_sig_flips = n_sig_flips
    ),
    wilcoxon_auc_agreement = list(
      fixed = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_with == "fixed") else 0,
      buggy = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_with == "buggy") else 0,
      tie = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_with == "tie") else 0,
      na_interaction = if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_with == "na_interaction") else 0,
      total_sig_flips = n_sig_flips
    ),
    sig_flip_genes = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 30) else list()
  )
}

out_obj <- list(
  pmcid = "PMC12027099",
  doi = "10.3390/ijms26083483",
  design = "~ HDM * Influenza",
  sample_counts = list(Control_Control = 9, HDM_Control = 9, Control_Viral = 9, HDM_Viral = 9),
  n_genes_filtered = nrow(dds),
  n_replaced_global = sum(replaced_flag),
  contrasts = contrast_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay output to:", out_json, "\n")
