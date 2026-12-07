#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10542481)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10542481
# ---------------------------------------------------------------------------
# Standalone replay script for PMC10542481 (bioRxiv 2023, DOI: 10.1101/2023.09.22.559075)
# Title: Alcohol induces concentration-dependent transcriptomic changes in oligodendrocytes
# Accession: GEO GSE239691 (GSE239691_counts_matrix.txt.gz, 24 samples across 2 batches)
# Design per XML Methods:
#   - Filter: rowSums(counts) >= 10
#   - DESeq2 (v1.34.0) + lfcShrink(..., type = "apeglm")
#   - Batch-matched comparisons: "for 30 mM v 0 mM and 10 mM v 0 mM comparisons, alcohol exposed
#     groups were compared only to 0 mM controls in their batch and sequencing run."
#   - Batch 1 (JA21277): 30 mM (n=6) vs 0 mM (n=6) -> max_cell_n = 6 < 7
#   - Batch 2 (JA21423): 10 mM (n=6) vs 0 mM (n=6) -> max_cell_n = 6 < 7
# Purpose: Live verification of IMMUNE_CONFIRMED (max_cell_n = 6 < 7, n_replaced = 0, max|Δ| = 0).
# Usage: Rscript replay_PMC10542481.R [data_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10542481")
}

cat(sprintf("PMC10542481 live immunity check | DESeq2 %s | apeglm %s | limma %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"), packageVersion("limma")))

df <- read.delim(gzfile(file.path(data_dir, "GSE239691_counts_matrix.txt.gz")),
                 check.names = FALSE, stringsAsFactors = FALSE)
cts <- as.matrix(df[, -1, drop = FALSE])
rownames(cts) <- as.character(df[[1]])
storage.mode(cts) <- "integer"
cat(sprintf("Loaded counts: %d genes x %d samples\n", nrow(cts), ncol(cts)))

snames <- colnames(cts)
meta <- data.frame(
  sample = snames,
  batch = ifelse(grepl("^JA21277", snames), "Batch1_JA21277", "Batch2_JA21423"),
  dose = ifelse(grepl("^JA21277-Alc", snames), "30mM",
                ifelse(grepl("^JA21423-Alc", snames), "10mM", "0mM")),
  row.names = snames,
  stringsAsFactors = FALSE
)
print(table(meta$batch, meta$dose))

run_batch_contrast <- function(batch_id, alc_label) {
  sel <- meta$batch == batch_id
  sub_cts <- cts[, sel, drop = FALSE]
  sub_meta <- meta[sel, , drop = FALSE]
  sub_meta$dose <- factor(sub_meta$dose, levels = c("0mM", alc_label))
  keep <- rowSums(sub_cts) >= 10L
  sub_cts <- sub_cts[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = sub_meta, design = ~ dose)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2]
  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, res = res_mle, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_mle, type = "apeglm", quiet = TRUE)

  n_rep <- if (has_rep && !is.null(mcols(dds)$replace)) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
  sig <- !is.na(res_mle$padj) & res_mle$padj < 0.05
  flips <- !is.na(delta) & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)

  cat(sprintf("  %s (%s vs 0mM, %dv%d): tested=%d | has_replaceCounts=%s | n_replaced=%d | sig05=%d | flips=%d | max|d|=%.6f\n",
              batch_id, alc_label, sum(sub_meta$dose == alc_label), sum(sub_meta$dose == "0mM"),
              sum(!is.na(res_mle$padj)), has_rep, n_rep, sum(sig), sum(flips),
              max(abs(delta), na.rm = TRUE)))

  list(
    batch = batch_id,
    contrast = paste0(alc_label, "_vs_0mM"),
    n_case = sum(sub_meta$dose == alc_label),
    n_ctrl = sum(sub_meta$dose == "0mM"),
    n_genes_input = nrow(sub_cts),
    n_genes_tested = sum(!is.na(res_mle$padj)),
    n_sig05 = sum(sig),
    has_replaceCounts = has_rep,
    n_replaced = n_rep,
    n_total_flips = sum(flips),
    n_sig_flips = sum(flips & sig),
    max_abs_delta_sig = if (any(sig)) max(abs(delta[sig]), na.rm = TRUE) else 0,
    max_abs_delta_all = max(abs(delta), na.rm = TRUE)
  )
}

out <- list(
  pmcid = "PMC10542481",
  accession = "GSE239691",
  design = "~ dose (batch-matched per XML Methods)",
  shrinkage = "apeglm",
  max_cell_n = 6L,
  contrasts = list(
    batch1_30mM_vs_0mM = run_batch_contrast("Batch1_JA21277", "30mM"),
    batch2_10mM_vs_0mM = run_batch_contrast("Batch2_JA21423", "10mM")
  )
)

out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_path, "\n")
