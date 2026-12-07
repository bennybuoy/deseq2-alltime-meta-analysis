#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8000255)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8000255
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC8000255
# Paper: Floudas et al., Cells 2021 (DOI: 10.3390/cells10030647)
# Title: "Distinct B Cell and T Cell Phenotypes in ACPA+ vs ACPA- Rheumatoid Arthritis Synovial Tissue"
# Accession: GSE89408 (ENA SRP092408) — raw integer gene count matrix (34,495 genes x 218 synovial biopsies)
# Methods (XML Section 2.4 & 3.5, Fig. 6, Fig. S4A):
#   - DESeq2 v1.28.1, purely categorical ACPA+ vs ACPA- RA synovial biopsies, lfcShrink(type="apeglm")
#   - Paper analyzed the authors' Dublin center subset of GSE89408 (14 ACPA- vs 32 ACPA+, n=46; Table S3);
#     because GSE89408/SRP092408 does not tag recruitment center or Naive/DMARD treatment per GSM,
#     we replay the complete GSE89408 ACPA-annotated RA cohort (n=139: 96 ACPA+ vs 43 ACPA-) as primary,
#     plus sensitivity replays on Early RA (n=57: 39 ACPA+ vs 18 ACPA-) and Established RA (n=82: 57 vs 25).
#   - All cohorts cross minReplicatesForReplace = 7 in BOTH ACPA+ and ACPA- groups!

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
counts_gz <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8000255", "GSE89408_counts.txt.gz")
}
matrix_gz <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8000255", "GSE89408_series_matrix.txt.gz")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8000255", "replay_PMC8000255_out.json")
}

cat("=== PMC8000255 Replay (Floudas et al., Cells 2021, GSE89408) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Parse GSE89408_series_matrix.txt.gz metadata
lines <- readLines(gzfile(matrix_gz))
parse_row <- function(prefix, idx = 1L) {
  hits <- lines[startsWith(lines, prefix)]
  stopifnot(length(hits) >= idx)
  parts <- strsplit(hits[idx], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", parts)
}
gsms <- parse_row("!Sample_geo_accession", 1L)
titles <- parse_row("!Sample_title", 1L)
ch_sex <- sub("^Sex: ", "", parse_row("!Sample_characteristics_ch1", 1L))
ch_age <- sub("^age: ", "", parse_row("!Sample_characteristics_ch1", 2L))
ch_dis <- sub("^disease: ", "", parse_row("!Sample_characteristics_ch1", 3L))
ch_acpa <- sub("^acpa positivity: ", "", parse_row("!Sample_characteristics_ch1", 4L))

meta_all <- data.frame(
  gsm = gsms,
  title = titles,
  sex = ch_sex,
  age = ch_age,
  disease = ch_dis,
  acpa = ch_acpa,
  stringsAsFactors = FALSE
)

# 2. Load GSE89408 raw count matrix (header has 218 sample columns, 1st column is gene symbol)
hdr <- strsplit(readLines(gzfile(counts_gz), n = 1), "\t", fixed = TRUE)[[1]]
sample_cols <- hdr[nzchar(hdr)]
stopifnot(length(sample_cols) == nrow(meta_all))
raw_df <- read.table(gzfile(counts_gz), header = FALSE, skip = 1, sep = "\t",
                     stringsAsFactors = FALSE, quote = "", comment.char = "")
stopifnot(ncol(raw_df) == length(sample_cols) + 1L)
genes <- raw_df[[1]]
raw_mat <- as.matrix(raw_df[, -1])
storage.mode(raw_mat) <- "integer"
colnames(raw_mat) <- sample_cols
rownames(raw_mat) <- make.unique(genes)
meta_all$col_name <- sample_cols
rownames(meta_all) <- sample_cols

# Verify positional alignment of count columns vs GEO series matrix titles
stopifnot(all(startsWith(meta_all$col_name[1:28], "normal_tissue_")))
stopifnot(all(startsWith(meta_all$col_name[67:218], "RA_tissue_")))
stopifnot(all(grepl("^Rheumatoid arthritis", meta_all$disease[67:218])))
cat("Loaded GSE89408:", nrow(raw_mat), "genes x", ncol(raw_mat), "samples\n")
print(table(meta_all$disease, meta_all$acpa))

calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_cohort <- function(keep_idx, label, min_row_sum = 10L) {
  sub_meta <- meta_all[keep_idx, , drop = FALSE]
  sub_meta$acpa_fac <- factor(sub_meta$acpa, levels = c("Negative", "Positive"))
  sub_mat <- raw_mat[, sub_meta$col_name, drop = FALSE]
  keep_g <- rowSums(sub_mat) >= min_row_sum
  sub_mat <- sub_mat[keep_g, , drop = FALSE]

  cat(sprintf("\n--- Cohort: %s (n=%d: ACPA-=%d, ACPA+=%d; genes=%d after rowSums>=%d) ---\n",
              label, ncol(sub_mat), sum(sub_meta$acpa_fac == "Negative"),
              sum(sub_meta$acpa_fac == "Positive"), nrow(sub_mat), min_row_sum))

  dds <- DESeqDataSetFromMatrix(countData = sub_mat, colData = sub_meta, design = ~ acpa_fac)
  dds <- suppressMessages(DESeq(dds))
  coef_name <- "acpa_fac_Positive_vs_Negative"

  res_raw <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    rf <- mcols(dds)$replace
    !is.na(rf) & rf
  } else rep(FALSE, nrow(dds))

  tested <- !is.na(res_raw$padj)
  sig05 <- tested & (res_raw$padj < 0.05)
  sig01 <- tested & (res_raw$padj < 0.01)

  bug <- res_bug$log2FoldChange
  fix <- res_fix$log2FoldChange
  valid <- !is.na(bug) & !is.na(fix)
  abs_delta <- abs(bug - fix)
  flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
  flips_sig05 <- sig05 & flips_all
  flips_sig01 <- sig01 & flips_all
  sig_d1 <- sig05 & valid & (abs_delta >= 1.0)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = sub_mat))
  des <- model.matrix(~ acpa_fac, data = sub_meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "acpa_facPositive", number = Inf, sort.by = "none")
  voom_lfc <- setNames(tt$logFC, rownames(tt))

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_mat <- counts(dds, normalized = TRUE)
  idx1 <- which(sub_meta$acpa_fac == "Positive")
  idx2 <- which(sub_meta$acpa_fac == "Negative")

  sf_idx <- which(flips_sig05)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- unname(voom_lfc[gid])
    au <- calc_auc(norm_mat[gid, ], idx1, idx2)
    if (!is.na(vl) && vl != 0) {
      voom_total <- voom_total + 1L
      if (sign(vl) == sign(fix[gi])) voom_fixed <- voom_fixed + 1L
    }
    if (!is.na(au) && au != 0.5) {
      wilcox_total <- wilcox_total + 1L
      if (sign(au - 0.5) == sign(fix[gi])) wilcox_fixed <- wilcox_fixed + 1L
    }
    if (k <= 20) {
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
  cat(sprintf("  tested=%d, sig05=%d, sig01=%d, replaced=%d, total_flips=%d, sig05_flips=%d (sig01_flips=%d), sig05_d>=1=%d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
              sum(tested), sum(sig05), sum(sig01), sum(replaced), sum(flips_all),
              sum(flips_sig05), sum(flips_sig01), sum(sig_d1),
              max_d_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    cohort = label,
    primary_contrast = paste0(label, ": ", coef_name),
    n_acpa_neg = as.integer(sum(sub_meta$acpa_fac == "Negative")),
    n_acpa_pos = as.integer(sum(sub_meta$acpa_fac == "Positive")),
    n_genes_input = nrow(sub_mat),
    n_genes_tested = as.integer(sum(tested)),
    n_sig05 = as.integer(sum(sig05)),
    n_sig01 = as.integer(sum(sig01)),
    n_replaced = as.integer(sum(replaced)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig05)),
    n_sig01_flips = as.integer(sum(flips_sig01)),
    n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
    max_abs_delta_sig = round(max_d_sig, 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_flips
  )
}

is_ra <- grepl("^Rheumatoid arthritis", meta_all$disease) & meta_all$acpa %in% c("Positive", "Negative")
is_early <- meta_all$disease == "Rheumatoid arthritis (early)" & meta_all$acpa %in% c("Positive", "Negative")
is_est <- meta_all$disease == "Rheumatoid arthritis (established)" & meta_all$acpa %in% c("Positive", "Negative")

res_all_ra <- run_cohort(which(is_ra), "GSE89408_All_RA_n139", min_row_sum = 10L)
res_early <- run_cohort(which(is_early), "GSE89408_Early_RA_n57", min_row_sum = 10L)
res_est <- run_cohort(which(is_est), "GSE89408_Established_RA_n82", min_row_sum = 10L)

out <- list(
  pmcid = "PMC8000255",
  accession = "GSE89408",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  cohorts = list(
    all_ra = res_all_ra,
    early_ra = res_early,
    established_ra = res_est
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote JSON:", out_json, "\n")
