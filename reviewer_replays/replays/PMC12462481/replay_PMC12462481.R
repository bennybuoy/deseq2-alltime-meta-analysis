#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12462481)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12462481
# ---------------------------------------------------------------------------
# Standalone live immunity verification script for PMC12462481 (Nature Communications, 2025; doi:10.1038/s41467-025-63070-5)
# Dataset: GEO GSE255325 (52 primary human keratinocyte QuantSeq samples across 9 donor batches Batch_201..501, 7 TF siRNAs + safe control, Prog & Day4).
# Paper Methods explicitly specify: "DESeq2 (v.1.38.3) was performed regressing out batch effects, and lfcShrink was type = 'normal'."
# Confirms max (batch x condition) cell size <= 2 < 7 (minReplicatesForReplace = 7), so Cook's replacement never triggers.

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12462481")
out_json <- file.path(data_dir, "replay_PMC12462481_summary.json")

sm <- readLines(gzfile(file.path(data_dir, "GSE255325_series_matrix.txt.gz")))
titles <- gsub("\"", "", strsplit(sm[grep("^!Sample_title", sm)[1]], "\t")[[1]][-1])
chars <- sm[grep("^!Sample_characteristics_ch1", sm)]
batch <- gsub("\"|genotype: ", "", strsplit(chars[grep("Batch_", chars)[1]], "\t")[[1]][-1])

fc <- read.table(gzfile(file.path(data_dir, "GSE255325_featurecounts.counts.txt.gz")),
                 header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
# Drop annotation cols (Chr..Length) and trailing gene_symbol column if non-numeric
num_cols <- sapply(fc, is.numeric)
num_cols[names(num_cols) == "Length"] <- FALSE
cts_all <- as.matrix(fc[, num_cols, drop = FALSE])
mode(cts_all) <- "integer"

# Map each column name (e.g. safe_Day4_41, CXXC1_Prog_47, Day4_control_rs63) to series_matrix batch by trailing sample ID
col_id <- sapply(strsplit(colnames(cts_all), "_"), function(x) tail(x, 1))
title_id <- sapply(strsplit(titles, " "), function(x) tail(x, 1))
m_idx <- match(col_id, title_id)
stopifnot(!any(is.na(m_idx)))

# Parse true condition (siRNA) and state (Day4 vs Prog) from column names / titles
meta <- data.frame(
  sample = colnames(cts_all),
  title = titles[m_idx],
  batch = batch[m_idx],
  state = ifelse(grepl("Day4", colnames(cts_all)), "Day4", "Prog"),
  sirna = sapply(strsplit(colnames(cts_all), "_"), function(x) {
    if (x[1] %in% c("Day4", "Prog")) x[2] else x[1]
  }),
  row.names = colnames(cts_all),
  stringsAsFactors = FALSE
)
# Standardize safe/control
meta$sirna[meta$sirna == "control"] <- "safe"

run_state <- function(st) {
  sub <- subset(meta, state == st)
  sub$batch <- factor(sub$batch)
  sub$sirna <- factor(sub$sirna)
  sub$sirna <- relevel(sub$sirna, ref = "safe")
  tab <- table(sub$batch, sub$sirna)
  max_n <- max(tab)
  cat(sprintf("\n=== GSE255325 %s (n=%d, max batch x sirna cell n = %d) ===\n", st, nrow(sub), max_n))
  print(tab)

  cts <- cts_all[, sub$sample, drop = FALSE]
  cts <- cts[rowSums(cts) > 0, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = sub, design = ~ batch + sirna)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))
  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- sum(mcols(dds)$replace, na.rm = TRUE)

  coef_test <- resultsNames(dds)[grep("^sirna_", resultsNames(dds))][1]
  rb <- suppressMessages(lfcShrink(dds, coef = coef_test, type = "normal", quiet = TRUE))
  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)
  rf <- suppressMessages(lfcShrink(dds_rep, coef = coef_test, type = "normal", quiet = TRUE))
  max_d <- max(abs(rb$log2FoldChange - rf$log2FoldChange), na.rm = TRUE)

  cat(sprintf("%s: tested=%d | replaceCounts=%s | n_replaced=%d | max_delta=%.6f (coef=%s)\n",
              st, sum(!is.na(rb$padj)), has_rep, n_rep, max_d, coef_test))
  list(
    state = st,
    design = "~ batch + sirna",
    shrinkage_type = "normal",
    n_samples = nrow(sub),
    n_batches = nlevels(sub$batch),
    max_cell_n = as.integer(max_n),
    n_genes_expressed = nrow(dds),
    n_genes_tested = sum(!is.na(rb$padj)),
    replaceCounts_present = has_rep,
    n_replaced = as.integer(n_rep),
    max_abs_delta = max_d
  )
}

res <- list(
  Prog = run_state("Prog"),
  Day4 = run_state("Day4")
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved summary to:", out_json, "\n")
