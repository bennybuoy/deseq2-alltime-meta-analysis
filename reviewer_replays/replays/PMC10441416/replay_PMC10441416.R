#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10441416)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10441416
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10441416
# Paper: Boles et al., bioRxiv 2023 (DOI: 10.1101/2023.08.10.552488; later BBI 2024 10.1016/j.bbi.2024.02.007)
# Title: "A leaky gut dysregulates gene networks in the brain associated with immune activation,
#         oxidative stress, and myelination in a mouse model of colitis"
# Accession / Repo: GSE239820; GitHub https://github.com/jakesboles/Boles_et-al_DSS_time-series
# Exact author pipeline (brain_RNAseq/scripts/01_counts_cleaning.R, 02_differential_expression.R, 04_gene_ranking_for_GSPA.R):
#   - 265 mouse brain RNA-seq samples (JB1..JB265) across 4 regions (cortex, midbrain, hippocampus, striatum)
#   - Filter: edgeR::cpm(counts) > 0.5 in >= 8 samples (~21,603 genes)
#   - Outlier sample removal: average-linkage hclust on blind VST per region at cutHeights = c(150, 140, 100, 140),
#     keeping largest cluster + zero-variance gene check across all 4 regions
#   - Per-region DESeq2: design = ~ group (7 levels: Untreated n~16 vs 6 DSS timepoints n~8-10; ALL cells >= 7!)
#   - 24 apeglm contrasts (4 brain regions x 6 DSS timepoints vs Untreated) used for GSPA gene ranking!

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
counts_csv <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10441416", "GSE239820_raw_counts.csv.gz")
}
meta_csv <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10441416", "repos/Boles_DSS/brain_RNAseq/RNAseq_brain_metadata.csv")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10441416", "replay_PMC10441416_out.json")
}

cat("=== PMC10441416 Replay (Boles et al., bioRxiv 2023, GSE239820) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load raw counts & metadata (matching 01_counts_cleaning.R)
raw_df <- read.csv(counts_csv, check.names = FALSE)
rownames(raw_df) <- raw_df[[1]]
raw_df[[1]] <- NULL

jb_cols <- paste0("JB", 1:265)
stopifnot(all(jb_cols %in% colnames(raw_df)))
counts_mat <- as.matrix(raw_df[, jb_cols])
storage.mode(counts_mat) <- "integer"

brain_key <- read.csv(meta_csv, stringsAsFactors = FALSE)
stopifnot(all(jb_cols %in% brain_key$FileID))
brain_key <- brain_key[match(jb_cols, brain_key$FileID), ]
rownames(brain_key) <- brain_key$FileID
brain_key$tissue <- factor(brain_key$tissue)
group_levels <- c("Untreated", "5d_DSS", "7d_DSS", "7d_DSS_2d_H2O",
                  "7d_DSS_5d_H2O", "7d_DSS_7d_H2O", "7d_DSS_14d_H2O")
brain_key$group <- factor(brain_key$group, levels = group_levels)

# edgeR CPM > 0.5 in >= 8 samples (01_counts_cleaning.R L31-35)
cpm_mat <- edgeR::cpm(counts_mat)
keep_cpm <- rowSums(cpm_mat > 0.5) >= 8
counts_mat <- counts_mat[keep_cpm, , drop = FALSE]
cat("After CPM > 0.5 in >= 8 samples:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")

# 2. Replicate 01_counts_cleaning.R blind VST + WGCNA goodSamplesGenesMS + cutreeStatic outlier removal
dds_init <- DESeqDataSetFromMatrix(countData = counts_mat, colData = brain_key, design = ~ tissue + group)
dds_init <- estimateSizeFactors(dds_init)
vsd <- assay(varianceStabilizingTransformation(dds_init, blind = TRUE))

regions <- c("cortex", "midbrain", "hippocampus", "striatum")
cutHeights <- c(cortex = 150, midbrain = 140, hippocampus = 100, striatum = 140)

# Step 2a: goodGenes check (finite & non-zero variance in each region)
good_genes <- rep(TRUE, nrow(vsd))
for (reg in regions) {
  cols <- brain_key$FileID[brain_key$tissue == reg]
  sub <- vsd[, cols, drop = FALSE]
  v <- apply(sub, 1, var)
  good_genes <- good_genes & is.finite(v) & (v > 0)
}
cat("Initial goodGenes removed:", sum(!good_genes), "\n")
vsd <- vsd[good_genes, , drop = FALSE]
counts_mat <- counts_mat[good_genes, , drop = FALSE]

# Step 2b: Hierarchical clustering outlier removal (cutreeStatic equivalent: keep largest cluster)
kept_samples <- character(0)
removed_samples <- character(0)
for (reg in regions) {
  cols <- brain_key$FileID[brain_key$tissue == reg]
  sub_t <- t(vsd[, cols, drop = FALSE])
  hc <- hclust(dist(sub_t), method = "average")
  cl <- cutree(hc, h = cutHeights[reg])
  tab_cl <- table(cl)
  main_cl <- as.integer(names(tab_cl)[which.max(tab_cl)])
  keep_reg <- names(cl)[cl == main_cl]
  rem_reg <- setdiff(cols, keep_reg)
  cat(sprintf("  [%s] n=%d -> kept=%d, removed=%d (%s)\n",
              reg, length(cols), length(keep_reg), length(rem_reg),
              paste(rem_reg, collapse = ",")))
  kept_samples <- c(kept_samples, keep_reg)
  removed_samples <- c(removed_samples, rem_reg)
}

counts_mat <- counts_mat[, kept_samples, drop = FALSE]
brain_key <- brain_key[kept_samples, , drop = FALSE]

# Step 2c: Re-check zero-variance genes after sample removal (01_counts_cleaning.R L172-226)
dds_re <- estimateSizeFactors(DESeqDataSetFromMatrix(counts_mat, brain_key, ~ tissue + group))
vsd_re <- assay(varianceStabilizingTransformation(dds_re, blind = TRUE))
good_genes2 <- rep(TRUE, nrow(vsd_re))
for (reg in regions) {
  cols <- brain_key$FileID[brain_key$tissue == reg]
  sub <- vsd_re[, cols, drop = FALSE]
  v <- apply(sub, 1, var)
  good_genes2 <- good_genes2 & is.finite(v) & (v > 0)
}
cat("Second-pass goodGenes removed:", sum(!good_genes2), "\n")
counts_mat <- counts_mat[good_genes2, , drop = FALSE]
cat("Final cleaned matrix:", nrow(counts_mat), "genes x", ncol(counts_mat), "samples\n")
print(table(brain_key$tissue, brain_key$group))

# Helper: Wilcoxon AUC
calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# 3. Run per-region DESeq2 (~ group) and evaluate all 24 apeglm contrasts (6 DSS timepoints vs Untreated x 4 regions)
dss_groups <- group_levels[-1]
all_contrasts <- list()
region_summaries <- list()

for (reg in regions) {
  cat(sprintf("\n================ Region: %s ================\n", reg))
  cols <- brain_key$FileID[brain_key$tissue == reg]
  sub_counts <- counts_mat[, cols, drop = FALSE]
  sub_meta <- droplevels(brain_key[cols, , drop = FALSE])
  sub_meta$group <- factor(sub_meta$group, levels = group_levels)
  cell_tab <- table(sub_meta$group)
  print(cell_tab)

  dds <- DESeqDataSetFromMatrix(countData = sub_counts, colData = sub_meta, design = ~ group)
  dds <- suppressMessages(DESeq(dds))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    rf <- mcols(dds)$replace
    !is.na(rf) & rf
  } else rep(FALSE, nrow(dds))
  n_rep_reg <- sum(replaced)
  cat(sprintf("  [%s] replaceable samples=%d/%d, n_replaced_genes=%d\n",
              reg, sum(colData(dds)$replaceable), ncol(dds), n_rep_reg))

  # limma-voom fit once per region
  dge <- calcNormFactors(DGEList(counts = sub_counts))
  des <- model.matrix(~ group, data = sub_meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  norm_mat <- counts(dds, normalized = TRUE)
  idx_ctrl <- which(sub_meta$group == "Untreated")

  region_summaries[[reg]] <- list(
    n_samples = ncol(dds),
    n_replaceable_samples = as.integer(sum(colData(dds)$replaceable)),
    cell_counts = as.list(as.integer(cell_tab)),
    cell_names = names(cell_tab),
    n_replaced = as.integer(n_rep_reg)
  )

  for (grp in dss_groups) {
    coef_name <- paste0("group_", grp, "_vs_Untreated")
    voom_coef <- paste0("group", grp)
    label <- paste0(reg, ":", coef_name)

    res_raw <- results(dds, name = coef_name)
    res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))
    res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

    tested <- !is.na(res_raw$padj)
    sig05 <- tested & (res_raw$padj < 0.05)
    bug <- res_bug$log2FoldChange
    fix <- res_fix$log2FoldChange
    valid <- !is.na(bug) & !is.na(fix)
    abs_delta <- abs(bug - fix)
    flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
    flips_sig <- sig05 & flips_all
    sig_d1 <- sig05 & valid & (abs_delta >= 1.0)

    tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
    voom_lfc <- setNames(tt$logFC, rownames(tt))
    idx_trt <- which(sub_meta$group == grp)

    sf_idx <- which(flips_sig)
    sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
    top_flips <- list()

    for (k in seq_along(sf_idx)) {
      gi <- sf_idx[k]
      gid <- rownames(dds)[gi]
      vl <- unname(voom_lfc[gid])
      au <- calc_auc(norm_mat[gid, ], idx_trt, idx_ctrl)
      if (!is.na(vl) && vl != 0) {
        voom_total <- voom_total + 1L
        if (sign(vl) == sign(fix[gi])) voom_fixed <- voom_fixed + 1L
      }
      if (!is.na(au) && au != 0.5) {
        wilcox_total <- wilcox_total + 1L
        if (sign(au - 0.5) == sign(fix[gi])) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (k <= 15) {
        top_flips[[length(top_flips) + 1L]] <- list(
          gene = gid,
          baseMean = round(res_raw$baseMean[gi], 4),
          wald_stat = round(res_raw$stat[gi], 4),
          padj = res_raw$padj[gi],
          unshrunk_lfc = round(res_raw$log2FoldChange[gi], 4),
          buggy_lfc = round(bug[gi], 6),
          fixed_lfc = round(fix[gi], 6),
          abs_delta = round(abs_delta[gi], 4),
          voom_lfc = round(vl, 4),
          wilcox_auc = round(au, 4)
        )
      }
    }

    max_d_sig <- if (any(sig05 & valid)) max(abs_delta[sig05 & valid]) else 0
    cat(sprintf("  [%s] tested=%d, sig05=%d, total_flips=%d, sig_flips=%d, sig_d>=1=%d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
                label, sum(tested), sum(sig05), sum(flips_all), sum(flips_sig), sum(sig_d1),
                max_d_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))

    all_contrasts[[label]] <- list(
      region = reg,
      primary_contrast = label,
      coef = coef_name,
      n_genes_tested = as.integer(sum(tested)),
      n_sig05 = as.integer(sum(sig05)),
      n_replaced = as.integer(n_rep_reg),
      n_total_flips = as.integer(sum(flips_all)),
      n_sig_flips = as.integer(sum(flips_sig)),
      n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
      max_abs_delta_sig = round(max_d_sig, 4),
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      top_sig_flips = top_flips
    )
  }
}

# Aggregate across all 24 contrasts
tot_sig_flips <- sum(vapply(all_contrasts, function(x) x$n_sig_flips, integer(1)))
tot_sig_d1 <- sum(vapply(all_contrasts, function(x) x$n_sig_delta_ge_1, integer(1)))
tot_voom_fix <- sum(vapply(all_contrasts, function(x) x$voom_fixed, integer(1)))
tot_voom_tot <- sum(vapply(all_contrasts, function(x) x$voom_total, integer(1)))
tot_wilc_fix <- sum(vapply(all_contrasts, function(x) x$wilcox_fixed, integer(1)))
tot_wilc_tot <- sum(vapply(all_contrasts, function(x) x$wilcox_total, integer(1)))

# Identify flagship contrast (highest n_sig_flips, tie-broken by max_abs_delta_sig)
ord <- order(
  vapply(all_contrasts, function(x) x$n_sig_flips, integer(1)),
  vapply(all_contrasts, function(x) x$max_abs_delta_sig, numeric(1)),
  decreasing = TRUE
)
flagship_name <- names(all_contrasts)[ord[1]]

cat(sprintf("\n=== PMC10441416 TOTALS across 24 contrasts: sig_flips=%d, sig_d>=1=%d, voom=%d/%d, wilcox=%d/%d; flagship=%s ===\n",
            tot_sig_flips, tot_sig_d1, tot_voom_fix, tot_voom_tot, tot_wilc_fix, tot_wilc_tot, flagship_name))

out <- list(
  pmcid = "PMC10441416",
  accession = "GSE239820",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  removed_outlier_samples = removed_samples,
  n_cleaned_genes = nrow(counts_mat),
  n_cleaned_samples = ncol(counts_mat),
  regions = region_summaries,
  aggregate_24_contrasts = list(
    n_contrasts = length(all_contrasts),
    n_contrasts_with_sig_flips = sum(vapply(all_contrasts, function(x) x$n_sig_flips > 0, logical(1))),
    total_sig_flips = as.integer(tot_sig_flips),
    total_sig_delta_ge_1 = as.integer(tot_sig_d1),
    max_abs_delta_sig = max(vapply(all_contrasts, function(x) x$max_abs_delta_sig, numeric(1))),
    voom_fixed = as.integer(tot_voom_fix),
    voom_total = as.integer(tot_voom_tot),
    wilcox_fixed = as.integer(tot_wilc_fix),
    wilcox_total = as.integer(tot_wilc_tot)
  ),
  flagship_contrast = all_contrasts[[flagship_name]],
  all_contrasts = all_contrasts
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote JSON:", out_json, "\n")
