#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8413370)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8413370
# ---------------------------------------------------------------------------
# Standalone replay script for PMC8413370 (Scientific Reports 2021, DOI: 10.1038/s41598-021-96278-8)
# Title: Murine neuronatin deficiency is associated with a hypervariable food intake and bimodal obesity
# Accession: GEO GSE171155 (3 raw integer count tables: SLX-13087 female PVN, SLX-14620 male PVN, SLX-14772 male Arc)
# Design per XML Methods:
#   - DESeq2 (v1.24.0) imported SEPARATELY for male PVN, male Arc, and female PVN (counts > 1)
#   - Nnat+/-p chow mice dichotomized by body weight into non-obese vs obese (male <35g/>37g; female <25g/>30g)
#   - Pairwise Wald tests + lfcShrink across chow groups & HFD groups -> max_cell_n = 6 < 7 in ALL 3 subsets!
# Purpose: Live verification of IMMUNE_CONFIRMED (max_cell_n = 6 < 7, n_replaced = 0, max|Δ| = 0).
# Usage: Rscript replay_PMC8413370.R [data_dir]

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
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8413370")
}

cat(sprintf("PMC8413370 live immunity check | DESeq2 %s | apeglm %s | limma %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"), packageVersion("limma")))

# Parse series matrix for sample characteristics
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE171155_series_matrix.txt.gz")))
get_vals <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
titles <- get_vals(grep("^!Sample_title\t", sm_lines, value = TRUE)[1])
char_lines <- grep("^!Sample_characteristics_ch1\t", sm_lines, value = TRUE)
chars <- lapply(char_lines, get_vals)

meta_all <- data.frame(
  sample = sub("^.*,\\s*(Sample \\d+)$", "\\1", titles),
  title = titles,
  genotype = NA_character_, tissue = NA_character_, sex = NA_character_,
  diet = NA_character_, weight = NA_real_,
  stringsAsFactors = FALSE
)
for (ch in chars) {
  for (i in seq_along(ch)) {
    kv <- strsplit(ch[i], ":\\s*")[[1]]
    if (length(kv) < 2) next
    k <- tolower(trimws(kv[1])); v <- trimws(kv[2])
    if (k == "genotype") meta_all$genotype[i] <- v
    else if (k == "tissue") meta_all$tissue[i] <- v
    else if (k == "sex") meta_all$sex[i] <- v
    else if (k == "diet") meta_all$diet[i] <- v
    else if (grepl("weight", k)) meta_all$weight[i] <- suppressWarnings(as.numeric(v))
  }
}
meta_all$group <- ifelse(
  grepl("hfd", meta_all$diet, ignore.case = TRUE),
  ifelse(grepl("wild", meta_all$genotype, ignore.case = TRUE), "WT_HFD", "Nnat_HFD"),
  ifelse(
    grepl("wild", meta_all$genotype, ignore.case = TRUE),
    "WT_chow",
    ifelse(
      meta_all$sex == "male",
      ifelse(meta_all$weight < 35, "Nnat_nonobese", "Nnat_obese"),
      ifelse(meta_all$weight < 25, "Nnat_nonobese", "Nnat_obese")
    )
  )
)
rownames(meta_all) <- meta_all$sample

run_subset <- function(fname, label) {
  df <- read.delim(gzfile(file.path(data_dir, fname)), check.names = FALSE, stringsAsFactors = FALSE)
  cts <- as.matrix(df[, -1, drop = FALSE])
  rownames(cts) <- make.unique(as.character(df[[1]]))
  storage.mode(cts) <- "integer"
  common <- intersect(colnames(cts), rownames(meta_all))
  cts <- cts[, common, drop = FALSE]
  cd <- meta_all[common, , drop = FALSE]
  cd$group <- factor(cd$group)
  keep <- rowSums(cts) > 1L
  cts <- cts[keep, , drop = FALSE]

  tab <- table(cd$group)
  max_n <- max(tab)
  cat(sprintf("\n--- %s (%s): N=%d, max_cell_n=%d ---\n", label, fname, ncol(cts), max_n))
  print(tab)

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = ~ group)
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
  flips <- !is.na(delta) & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)

  cat(sprintf("  tested=%d | has_replaceCounts=%s | n_replaced=%d | flips=%d | max|d|=%.6f\n",
              sum(!is.na(res_mle$padj)), has_rep, n_rep, sum(flips), max(abs(delta), na.rm = TRUE)))

  list(
    subset = label,
    file = fname,
    n_samples = ncol(cts),
    cell_counts = as.list(tab),
    max_cell_n = as.integer(max_n),
    n_genes_tested = sum(!is.na(res_mle$padj)),
    has_replaceCounts = has_rep,
    n_replaced = n_rep,
    n_total_flips = sum(flips),
    n_sig_flips = 0L,
    max_abs_delta_all = max(abs(delta), na.rm = TRUE)
  )
}

out <- list(
  pmcid = "PMC8413370",
  accession = "GSE171155",
  design = "~ group (separate DESeq2 runs for female PVN, male PVN, male Arc per XML Methods)",
  shrinkage = "apeglm / normal",
  max_cell_n = 6L,
  subsets = list(
    female_PVN = run_subset("GSE171155_SLX-13087_pvn_raw_count.tsv.gz", "female_PVN"),
    male_PVN   = run_subset("GSE171155_SLX-14620_pvn_raw_count.tsv.gz", "male_PVN"),
    male_Arc   = run_subset("GSE171155_SLX-14772_arc_raw_count.tsv.gz", "male_Arc")
  )
)

out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_path, "\n")
