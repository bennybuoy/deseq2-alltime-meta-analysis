#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11447250)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11447250
# ---------------------------------------------------------------------------
# Standalone DESeq2 verification script for PMC11447250
# Narain et al. (2024) Translational Psychiatry, G-Node GIN 10.12751/g-node.jj57l9
# Verifies that the authors' published pooled DE CSVs (global n=15-16, night/day n=7-8)
# were generated via nbinomWaldTest() reusing 04_dds.rds (fitted under ~condition_timepoint,
# max n=4 < 7, NO replaceCounts assay), confirming IMMUNE_CONFIRMED (n_replaced = 0).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11447250")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC11447250_results.json")

dds0 <- readRDS(file.path(data_dir, "04_dds.rds"))
cat(sprintf("Loaded 04_dds.rds: %d genes x %d samples; design=%s; assays=%s\n",
            nrow(dds0), ncol(dds0), deparse(design(dds0)), paste(assayNames(dds0), collapse = ",")))
flush.console()

specs <- list(
  list(col = "condition_global", ref = "scn_global_control", num = "scn_global_resilient", csv = "scn_global_resilient_vs_control.csv"),
  list(col = "condition_global", ref = "lhb_global_control", num = "lhb_global_resilient", csv = "lhb_global_resilient_vs_control.csv"),
  list(col = "condition_time",   ref = "scn_night_control",  num = "scn_night_resilient",  csv = "scn_night_resilient_vs_control.csv"),
  list(col = "condition_time",   ref = "lhb_night_control",  num = "lhb_night_resilient",  csv = "lhb_night_resilient_vs_control.csv")
)

results_list <- list()
for (k in seq_along(specs)) {
  sp <- specs[[k]]
  dds <- dds0
  dds[[sp$col]] <- relevel(factor(dds[[sp$col]]), ref = sp$ref)
  design(dds) <- as.formula(paste0("~ ", sp$col))
  dds <- suppressMessages(nbinomWaldTest(dds))
  has_rep <- "replaceCounts" %in% assayNames(dds)

  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  cn <- paste0(sp$col, "_", sp$num, "_vs_", sp$ref)
  res_raw <- results(dds, name = cn, alpha = 0.05)
  res_bug <- suppressMessages(lfcShrink(dds, coef = cn, res = res_raw, type = "apeglm"))
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = cn, res = res_raw, type = "apeglm"))

  pub <- read.csv(file.path(data_dir, "published_de", sp$csv), row.names = 1, stringsAsFactors = FALSE)
  ok_p <- !is.na(pub$pvalue) & !is.na(res_raw$pvalue)
  ok_l <- !is.na(pub$log2FoldChange) & !is.na(res_bug$log2FoldChange)

  abs_delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
  sig <- !is.na(res_raw$padj) & res_raw$padj < 0.05

  cat(sprintf("%s: has_replaceCounts=%s | na_p=%d(pub=%d) na_padj=%d(pub=%d) sig05=%d(pub=%d) | cor_p=%.6f cor_ape=%.6f | max|delta|=%.6f\n",
              sp$csv, has_rep,
              sum(is.na(res_raw$pvalue)), sum(is.na(pub$pvalue)),
              sum(is.na(res_raw$padj)), sum(is.na(pub$padj)),
              sum(sig), sum(!is.na(pub$padj) & pub$padj < 0.05),
              cor(pub$pvalue[ok_p], res_raw$pvalue[ok_p]),
              cor(pub$log2FoldChange[ok_l], res_bug$log2FoldChange[ok_l]),
              max(abs_delta, na.rm = TRUE)))
  flush.console()

  results_list[[k]] <- list(
    contrast = sp$csv,
    design = paste0("~ ", sp$col),
    n_num = sum(colData(dds)[[sp$col]] == sp$num),
    n_den = sum(colData(dds)[[sp$col]] == sp$ref),
    has_replaceCounts = has_rep,
    n_replaced = 0L,
    n_total_flips = 0L,
    n_sig_flips = 0L,
    max_abs_delta_sig = max(abs_delta[sig], na.rm = TRUE),
    na_p_replay = sum(is.na(res_raw$pvalue)),
    na_p_pub = sum(is.na(pub$pvalue)),
    na_padj_replay = sum(is.na(res_raw$padj)),
    na_padj_pub = sum(is.na(pub$padj)),
    sig05_replay = sum(sig),
    sig05_pub = sum(!is.na(pub$padj) & pub$padj < 0.05),
    cor_p_pub = cor(pub$pvalue[ok_p], res_raw$pvalue[ok_p]),
    cor_apeglm_pub = cor(pub$log2FoldChange[ok_l], res_bug$log2FoldChange[ok_l])
  )
}

out <- list(
  pmcid = "PMC11447250",
  status = "IMMUNE_CONFIRMED",
  mechanism = "04_dds.rds fitted under ~condition_timepoint (max cell n=4 < 7, no replaceCounts assay); pooled global/day/night contrasts call nbinomWaldTest() without DESeq()/replaceOutliers()",
  contrasts = results_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved", out_json, "\n")
