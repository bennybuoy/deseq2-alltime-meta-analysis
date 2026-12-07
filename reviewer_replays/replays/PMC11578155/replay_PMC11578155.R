#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11578155)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11578155
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11578155")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_result.json")

# Load GSE273435 raw integer counts (58,395 ENSG x 124 samples: 60 wAMD vs 64 controls)
cnt_path <- file.path(data_dir, "GSE273435_processed_data_gene_counts.txt.gz")
raw <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
ensg <- as.character(raw[[1]])
cts <- as.matrix(raw[, -1, drop = FALSE])
rownames(cts) <- ensg
storage.mode(cts) <- "integer"

# Parse GSE273435_series_matrix.txt.gz for exact group assignment
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE273435_series_matrix.txt.gz")))
get_sm_row <- function(prefix, idx = 1) {
  hits <- sm_lines[startsWith(sm_lines, prefix)]
  vals <- strsplit(hits[idx], "\t")[[1]][-1]
  gsub('^"|"$', "", vals)
}
titles <- get_sm_row("!Sample_title", 1)
sample_ids <- sub(".*ID=", "", titles)
groups <- sub("^patient group: ", "", get_sm_row("!Sample_characteristics_ch1", 1))
sex <- sub("^Sex: ", "", get_sm_row("!Sample_characteristics_ch1", 3))
stopifnot(all(colnames(cts) %in% sample_ids))
idx <- match(colnames(cts), sample_ids)

coldata <- data.frame(
  sample = colnames(cts),
  group = factor(groups[idx], levels = c("control", "wAMD")),
  sex = factor(sex[idx]),
  row.names = colnames(cts)
)
cat("Sample group table:\n")
print(table(coldata$group))

run_subset <- function(label, mat) {
  cat("\n============================================================\n")
  cat("SUBSET:", label, "| nrow=", nrow(mat), "ncol=", ncol(mat), "\n")
  # Methods: "include a minimum of 10 reads in at least seven patients when assessing the entire dataset"
  keep <- rowSums(mat >= 10) >= 7
  mat_f <- mat[keep, , drop = FALSE]
  cat("After >=10 in >=7 samples filter: nrow=", nrow(mat_f), "\n")

  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  res_u <- results(dds, name = "group_wAMD_vs_control", alpha = 0.05)
  res_b <- lfcShrink(dds, coef = "group_wAMD_vs_control", res = res_u, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_f <- lfcShrink(dds_rep, coef = "group_wAMD_vs_control", res = res_u, type = "apeglm", quiet = TRUE)

  rep_fl <- mcols(dds)$replace
  if (is.null(rep_fl)) rep_fl <- rep(FALSE, nrow(dds))
  rep_fl[is.na(rep_fl)] <- FALSE

  df <- data.frame(
    ensembl = rownames(dds),
    baseMean = res_b$baseMean,
    unshrunk_lfc = res_u$log2FoldChange,
    wald_stat = res_u$stat,
    buggy_lfc = res_b$log2FoldChange,
    fixed_lfc = res_f$log2FoldChange,
    pvalue = res_b$pvalue,
    padj = res_b$padj,
    replaced = rep_fl,
    stringsAsFactors = FALSE
  )
  df$abs_delta <- abs(df$fixed_lfc - df$buggy_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) * sign(df$fixed_lfc) < 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  # limma-voom + Wilcoxon AUC
  dge <- calcNormFactors(DGEList(counts = mat_f))
  design <- model.matrix(~ group, data = coldata)
  fit <- eBayes(lmFit(voom(dge, design, plot = FALSE), design))
  df$voom_lfc <- fit$coefficients[df$ensembl, "groupwAMD"]

  norm_cts <- counts(dds, normalized = TRUE)
  g1 <- which(coldata$group == "wAMD")
  g0 <- which(coldata$group == "control")
  n1 <- length(g1); n0 <- length(g0)
  df$wilcox_auc <- apply(norm_cts, 1, function(x) {
    r <- rank(c(x[g1], x[g0]))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })

  sf <- df[df$sig05 & df$sign_flip, ]
  sf <- sf[order(-sf$abs_delta), ]
  voom_ag <- if (nrow(sf) > 0) sum(sign(sf$voom_lfc) == sign(sf$fixed_lfc), na.rm = TRUE) else 0L
  auc_ag <- if (nrow(sf) > 0) sum(sign(sf$wilcox_auc - 0.5) == sign(sf$fixed_lfc), na.rm = TRUE) else 0L

  # Also check unshrunk DEG counts vs published (16 up, 273 down = 289 total)
  u_up <- sum(df$sig05 & df$unshrunk_lfc > 0, na.rm = TRUE)
  u_dn <- sum(df$sig05 & df$unshrunk_lfc < 0, na.rm = TRUE)
  b_up <- sum(df$sig05 & df$buggy_lfc > 0, na.rm = TRUE)
  b_dn <- sum(df$sig05 & df$buggy_lfc < 0, na.rm = TRUE)
  f_up <- sum(df$sig05 & df$fixed_lfc > 0, na.rm = TRUE)
  f_dn <- sum(df$sig05 & df$fixed_lfc < 0, na.rm = TRUE)

  cat(sprintf("  tested=%d replaced=%d total_flips=%d sig05_flips=%d sig_d>=1=%d max|d|_sig=%.4f | voom=%d/%d auc=%d/%d\n",
              nrow(df), sum(df$replaced), sum(df$sign_flip), nrow(sf),
              sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
              if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
              voom_ag, nrow(sf), auc_ag, nrow(sf)))
  cat(sprintf("  padj<0.05 counts (published unshrunk: 16 up, 273 down): unshrunk=%d up / %d down | buggy_apeglm=%d up / %d down | fixed_apeglm=%d up / %d down\n",
              u_up, u_dn, b_up, b_dn, f_up, f_dn))
  if (nrow(sf) > 0) {
    cat("  Top sig05 flips:\n")
    print(head(sf[, c("ensembl", "baseMean", "padj", "wald_stat", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "wilcox_auc")], 20))
  }

  list(
    subset = label,
    n_genes_tested = nrow(df),
    n_replaced = as.integer(sum(df$replaced)),
    n_total_flips = as.integer(sum(df$sign_flip)),
    n_sig_flips = nrow(sf),
    n_sig_delta_ge_1 = as.integer(sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE)),
    max_abs_delta_sig = if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
    voom_agree = as.integer(voom_ag),
    auc_agree = as.integer(auc_ag),
    deg_counts = list(
      published_unshrunk = list(up = 16L, down = 273L),
      replay_unshrunk = list(up = as.integer(u_up), down = as.integer(u_dn)),
      replay_buggy_apeglm = list(up = as.integer(b_up), down = as.integer(b_dn)),
      replay_fixed_apeglm = list(up = as.integer(f_up), down = as.integer(f_dn))
    ),
    sig_flip_genes = if (nrow(sf) > 0) head(sf, 50) else list()
  )
}

pc_file <- file.path(data_dir, "protein_coding_ensg.txt")
results_list <- list()
if (file.exists(pc_file)) {
  pc_ids <- unique(sub("\\..*", "", readLines(pc_file)))
  cat("Loaded protein_coding_ensg.txt:", length(pc_ids), "unique ENSG IDs; overlap with GSE273435:", sum(rownames(cts) %in% pc_ids), "\n")
  results_list$protein_coding <- run_subset("protein_coding", cts[rownames(cts) %in% pc_ids, , drop = FALSE])
}
results_list$all_genes <- run_subset("all_genes", cts)

out <- list(
  pmcid = "PMC11578155",
  accession = "GSE273435",
  design = "~ group (60 wAMD vs 64 control, serum RNA-seq)",
  subsets = results_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 10)
cat("\nDONE writing:", out_json, "\n")
