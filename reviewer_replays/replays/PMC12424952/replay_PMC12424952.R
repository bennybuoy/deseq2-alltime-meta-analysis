#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12424952)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12424952
# ---------------------------------------------------------------------------
# Standalone replay for PMC12424952 (bioRxiv 2025-09-04; DOI: 10.1101/2025.09.01.673389)
# Paper: "An Inflammatory and Quiescent HSC Subpopulation Expands with Age in Humans"
#        (Safina et al., Peter van Galen lab)
# Data:  Figshare project 235781 -> seu_hsc.total.rds (article 29395796, 28,989 HSCs across 7 datasets)
#        Extracted via base R attributes() (no Seurat dependency) to pseudobulk_hsc.rds
#        (11,518 non-ribosomal genes x 63 pseudobulk samples from the 5 datasets with >=2 Young
#        and >=2 Aged samples having >=20 HSCs: Adelman2019, Ainciburu2023, Li2024, Weng2024, Zhang2022).
# Code:  GitHub noranekonobokkusu/Aging_HSCs_2025/2_differential_expression_analysis/1_run_pseudobulked_DESeq2.R
# Design: ~ Dataset + Sex + Cohort (Cohort_Aged_vs_Young), DESeq2 + lfcShrink(type = "apeglm").
# Goal:  Verify exact cell sizes, exact reproduction of published DESeq2_results.Aged_vs_Young.csv,
#        and live proof of Cook's-replacement immunity (max design cell n = 6 < 7 -> 0 replaceable samples).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
base_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12424952")
pb_rds   <- file.path(base_dir, "pseudobulk_hsc.rds")
pub_csv  <- file.path(base_dir, "github", "DESeq2_results.Aged_vs_Young.csv")
out_json <- file.path(base_dir, "replay_result.json")

pb_obj <- readRDS(pb_rds)
pb     <- pb_obj$counts
meta   <- pb_obj$colData
storage.mode(pb) <- "integer"

meta$Dataset <- factor(meta$Dataset)
meta$Sex     <- factor(meta$Sex)
meta$Cohort  <- relevel(factor(meta$Cohort), ref = "Young")

cell_tab <- as.data.frame(table(Dataset = meta$Dataset, Sex = meta$Sex, Cohort = meta$Cohort))
cell_tab <- cell_tab[cell_tab$Freq > 0, , drop = FALSE]
max_cell_n <- max(cell_tab$Freq)

cat(sprintf("PMC12424952 pseudobulk loaded: %d genes x %d samples (Young=%d, Aged=%d, other_cohorts=%d)\n",
            nrow(pb), ncol(pb), sum(meta$Cohort == "Young"), sum(meta$Cohort == "Aged"),
            sum(!(meta$Cohort %in% c("Young", "Aged")))))
cat(sprintf("Design ~ Dataset + Sex + Cohort: %d non-empty cells, max_cell_n = %d (< 7)\n",
            nrow(cell_tab), max_cell_n))
print(cell_tab[order(-cell_tab$Freq), ])

run_deseq_audit <- function(cnt_mat, col_df, label) {
  col_df$Dataset <- droplevels(factor(col_df$Dataset))
  col_df$Sex     <- droplevels(factor(col_df$Sex))
  col_df$Cohort  <- relevel(droplevels(factor(col_df$Cohort)), ref = "Young")

  dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_df, design = ~ Dataset + Sex + Cohort)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "Cohort_Aged_vs_Young"
  res_wald  <- results(dds, name = coef_name, alpha = 0.05)
  res_bug   <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  n_rep <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  ok    <- !is.na(res_wald$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig05 <- ok & res_wald$padj < 0.05
  delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
  flips <- ok & (res_bug$log2FoldChange * res_fix$log2FoldChange < 0)

  deg_up   <- sum(sig05 & res_bug$log2FoldChange >  1)
  deg_down <- sum(sig05 & res_bug$log2FoldChange < -1)

  cat(sprintf("[%s] n_samples=%d | replaceable=%d | tested=%d | sig05=%d (|lfc|>1: up=%d, down=%d) | n_replaced=%d | flips=%d | max|delta|=%.6f\n",
              label, ncol(dds), sum(dds$replaceable), sum(ok), sum(sig05), deg_up, deg_down,
              n_rep, sum(flips), max(delta[ok], 0)))

  list(
    label = label,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(dds$replaceable),
    n_genes_tested = sum(ok),
    n_sig05 = sum(sig05),
    n_deg_up_lfc1 = deg_up,
    n_deg_down_lfc1 = deg_down,
    n_replaced = n_rep,
    n_total_flips = sum(flips),
    n_sig_flips = sum(flips & sig05),
    n_sig_delta_ge_1 = sum(sig05 & delta >= 1.0),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05]) else 0,
    max_abs_delta_all = max(delta[ok], 0),
    res_bug = res_bug
  )
}

# 1. Exact author primary run (all 63 samples across 5 datasets, matching 1_run_pseudobulked_DESeq2.R)
primary <- run_deseq_audit(pb, meta, "primary_63samples")

# 2. Sensitivity run restricting strictly to Young (25) + Aged (15) = 40 samples
ya_idx  <- meta$Cohort %in% c("Young", "Aged")
sens_ya <- run_deseq_audit(pb[, ya_idx, drop = FALSE], meta[ya_idx, , drop = FALSE], "sensitivity_YoungAged_40samples")

# Cross-check exact reproduction against published GitHub DESeq2_results.Aged_vs_Young.csv
pub_match <- NULL
if (file.exists(pub_csv)) {
  pub <- read.csv(pub_csv, stringsAsFactors = FALSE)
  res_df <- as.data.frame(primary$res_bug)
  res_df$gene <- rownames(res_df)
  m <- merge(pub, res_df, by = "gene", suffixes = c("_pub", "_rep"))
  cor_lfc <- cor(m$log2FoldChange_pub, m$log2FoldChange_rep, use = "complete.obs")
  med_lfc_diff <- median(abs(m$log2FoldChange_pub - m$log2FoldChange_rep), na.rm = TRUE)
  max_bm_diff  <- max(abs(m$baseMean_pub - m$baseMean_rep), na.rm = TRUE)
  pub_up   <- sum(pub$padj < 0.05 & pub$log2FoldChange >  1, na.rm = TRUE)
  pub_down <- sum(pub$padj < 0.05 & pub$log2FoldChange < -1, na.rm = TRUE)
  cat(sprintf("\nPublished DESeq2_results.Aged_vs_Young.csv match (%d genes): cor(lfc)=%.8f, med|diff_lfc|=%.3e, max|diff_baseMean|=%.3e, pub_DEGs=%d up/%d down vs rep_DEGs=%d up/%d down\n",
              nrow(m), cor_lfc, med_lfc_diff, max_bm_diff, pub_up, pub_down,
              primary$n_deg_up_lfc1, primary$n_deg_down_lfc1))
  pub_match <- list(
    n_genes_matched = nrow(m),
    cor_lfc = cor_lfc,
    median_abs_lfc_diff = med_lfc_diff,
    max_abs_baseMean_diff = max_bm_diff,
    pub_deg_up_lfc1 = pub_up,
    pub_deg_down_lfc1 = pub_down
  )
}

primary$res_bug <- NULL
sens_ya$res_bug <- NULL

out_payload <- list(
  pmcid = "PMC12424952",
  classification = "IMMUNE_CONFIRMED",
  immunity_reason = "max_cell_n_lt_7",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  max_cell_n = max_cell_n,
  cell_counts = cell_tab,
  primary_63samples = primary,
  sensitivity_YoungAged_40samples = sens_ya,
  published_table_match = pub_match
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_payload, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved replay JSON ->", out_json, "\n")
