#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7762774)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7762774
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC7762774
# Paper: Rother et al., Cell Reports Medicine 2020 (DOI: 10.1016/j.xcrm.2020.100146)
# Title: "Hydroxychloroquine Inhibits the Trained Innate Immune Response to Interferons"
# Accession: GSE159678 (Official NCBI GEO pre-computed raw integer counts GSE159678_raw_counts_GRCh38.p13_NCBI.tsv.gz;
#            note GEO author suppl files hold rlog/normalized floats only, whereas NCBI GEO provides raw integer counts
#            for all 20 COVID-19 patient monocyte samples + 9 in vitro healthy-donor monocyte samples).
# Methods (XML STAR Methods):
#   - DESeq2 v1.18.1 (where default lfcShrink() type is "normal"!), filter genes with rowSums(counts) > 0,
#     rank genes for fgsea using lfcShrink() for prognosis ("recovered vs ICU admission/died" at Day 0:
#     n=9 no-ICU vs n=4 ICU admission -> crosses minReplicatesForReplace = 7 in recovered group!) and HCQ response.
#   - Compares buggy default lfcShrink(..., type="normal") vs fixed counts(dds_rep) <- counts(dds, replaced=TRUE),
#     plus apeglm sensitivity, limma-voom, and Wilcoxon AUC on DESeq2 normalized counts.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
ncbi_tsv_gz <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7762774", "GSE159678_raw_counts_GRCh38.p13_NCBI.tsv.gz")
}
matrix_gz <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7762774", "GSE159678_series_matrix.txt.gz")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC7762774", "replay_PMC7762774_out.json")
}

cat("=== PMC7762774 Replay (Rother et al., Cell Rep Med 2020, GSE159678) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load official NCBI raw counts
raw_df <- read.table(gzfile(ncbi_tsv_gz), header = TRUE, sep = "\t", check.names = FALSE)
raw_mat <- as.matrix(raw_df[, -1])
storage.mode(raw_mat) <- "integer"
rownames(raw_mat) <- as.character(raw_df[[1]])
cat("Loaded NCBI GSE159678 raw counts:", nrow(raw_mat), "genes x", ncol(raw_mat), "samples\n")

# 2. Parse GSE159678_series_matrix.txt.gz metadata for the 29 RNA-seq GSMs
lines <- readLines(gzfile(matrix_gz))
parse_row <- function(prefix, idx = 1L) {
  hits <- lines[startsWith(lines, prefix)]
  stopifnot(length(hits) >= idx)
  parts <- strsplit(hits[idx], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", parts)
}
gsms <- parse_row("!Sample_geo_accession", 1L)
titles <- parse_row("!Sample_title", 1L)
ch1 <- parse_row("!Sample_characteristics_ch1", 1L)
ch2 <- parse_row("!Sample_characteristics_ch1", 2L)
ch3 <- parse_row("!Sample_characteristics_ch1", 3L)
ch4 <- parse_row("!Sample_characteristics_ch1", 4L)

meta_all <- data.frame(
  gsm = gsms,
  title = titles,
  cell_type = sub("^cell type: ", "", ch1),
  disease = sub("^disease state: ", "", ch2),
  treatment = sub("^treatment: ", "", ch3),
  icu = sub("^icu admission: ", "", ch4),
  stringsAsFactors = FALSE
)
meta <- meta_all[match(colnames(raw_mat), meta_all$gsm), ]
rownames(meta) <- meta$gsm
stopifnot(all(meta$gsm == colnames(raw_mat)))
meta$patient <- sub("^(CP-[0-9]+)-.*$", "\\1", meta$title)

# Restrict to COVID-19 patient monocyte samples (n=20: 13 Day 0 + 7 Day 5 HCQ)
cov_meta <- meta[meta$disease == "COVID19 patient", , drop = FALSE]
print(table(cov_meta$treatment, cov_meta$icu))

calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_contrast <- function(sub_meta, group_col, grp1, grp2, shrink_type, label) {
  sub_meta$grp <- factor(sub_meta[[group_col]], levels = c(grp2, grp1))
  sub_mat <- raw_mat[, sub_meta$gsm, drop = FALSE]
  # Exact XML Methods filter: "Genes with no reads mapped in any of the samples were filtered"
  keep <- rowSums(sub_mat) > 0
  sub_mat <- sub_mat[keep, , drop = FALSE]

  cat(sprintf("\n--- %s [%s] (n=%d: %s=%d vs %s=%d; genes=%d) ---\n",
              label, shrink_type, ncol(sub_mat),
              grp1, sum(sub_meta$grp == grp1), grp2, sum(sub_meta$grp == grp2), nrow(sub_mat)))

  dds <- DESeqDataSetFromMatrix(countData = sub_mat, colData = sub_meta, design = ~ grp)
  dds <- suppressMessages(DESeq(dds))
  coef_name <- paste0("grp_", grp1, "_vs_", grp2)

  res_raw <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = shrink_type))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = shrink_type))

  replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    rf <- mcols(dds)$replace
    !is.na(rf) & rf
  } else rep(FALSE, nrow(dds))

  tested <- !is.na(res_raw$padj)
  sig05 <- tested & (res_raw$padj < 0.05)
  bug <- res_bug$log2FoldChange
  fix <- res_fix$log2FoldChange
  valid <- !is.na(bug) & !is.na(fix)
  abs_delta <- abs(bug - fix)
  flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & valid & (abs_delta >= 1.0)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = sub_mat))
  des <- model.matrix(~ grp, data = sub_meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = paste0("grp", grp1), number = Inf, sort.by = "none")
  voom_lfc <- setNames(tt$logFC, rownames(tt))

  # Wilcoxon AUC
  norm_m <- counts(dds, normalized = TRUE)
  idx1 <- which(sub_meta$grp == grp1)
  idx2 <- which(sub_meta$grp == grp2)

  sf_idx <- which(flips_sig)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- unname(voom_lfc[gid])
    au <- calc_auc(norm_m[gid, ], idx1, idx2)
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
        entrez_id = gid,
        baseMean = signif(res_raw$baseMean[gi], 6),
        wald_stat = signif(res_raw$stat[gi], 6),
        padj = res_raw$padj[gi],
        unshrunk_lfc = signif(res_raw$log2FoldChange[gi], 6),
        buggy_lfc = signif(bug[gi], 6),
        fixed_lfc = signif(fix[gi], 6),
        abs_delta = signif(abs_delta[gi], 6),
        voom_lfc = signif(vl, 6),
        wilcox_auc = round(au, 4)
      )
    }
  }

  max_d_sig <- if (any(sig05 & valid)) max(abs_delta[sig05 & valid]) else 0
  max_d_all <- if (any(valid)) max(abs_delta[valid]) else 0
  cat(sprintf("  tested=%d, sig05=%d, replaced=%d, total_flips=%d, sig05_flips=%d, sig05_d>=1=%d, max|d|_sig=%.6f, max|d|_all=%.6f, voom=%d/%d, wilcox=%d/%d\n",
              sum(tested), sum(sig05), sum(replaced), sum(flips_all), sum(flips_sig), sum(sig_d1),
              max_d_sig, max_d_all, voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    label = label,
    shrinkage_type = shrink_type,
    primary_contrast = paste0(label, ": ", coef_name),
    n_group1 = as.integer(sum(sub_meta$grp == grp1)),
    n_group2 = as.integer(sum(sub_meta$grp == grp2)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig05 = as.integer(sum(sig05)),
    n_replaced = as.integer(sum(replaced)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
    max_abs_delta_sig = signif(max_d_sig, 6),
    max_abs_delta_all = signif(max_d_all, 6),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_flips
  )
}

# 1. Primary Prognosis contrast (Day 0 admission: 4 ICU admission vs 9 no ICU admission)
d0_meta <- cov_meta[cov_meta$treatment == "0 days HCQ", , drop = FALSE]
d0_meta$icu_clean <- ifelse(d0_meta$icu == "ICU admission", "ICU", "Recovered")

r_prog_norm <- run_contrast(d0_meta, "icu_clean", "ICU", "Recovered", "normal", "Prognosis_Day0_ICU_vs_Recovered_4v9")
r_prog_ape  <- run_contrast(d0_meta, "icu_clean", "ICU", "Recovered", "apeglm", "Prognosis_Day0_ICU_vs_Recovered_4v9_apeglm")

# 2. Unpaired HCQ response contrast (7 Day 5 HCQ vs 13 Day 0)
cov_meta$hcq_clean <- ifelse(cov_meta$treatment == "5 days HCQ", "Day5_HCQ", "Day0")
r_hcq_norm <- run_contrast(cov_meta, "hcq_clean", "Day5_HCQ", "Day0", "normal", "Response_Day5HCQ_vs_Day0_7v13")
r_hcq_ape  <- run_contrast(cov_meta, "hcq_clean", "Day5_HCQ", "Day0", "apeglm", "Response_Day5HCQ_vs_Day0_7v13_apeglm")

out <- list(
  pmcid = "PMC7762774",
  accession = "GSE159678",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    prognosis_normal = r_prog_norm,
    prognosis_apeglm = r_prog_ape,
    hcq_response_normal = r_hcq_norm,
    hcq_response_apeglm = r_hcq_ape
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nWrote JSON:", out_json, "\n")
