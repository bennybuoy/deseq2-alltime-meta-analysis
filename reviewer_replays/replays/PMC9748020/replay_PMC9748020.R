#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9748020)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9748020
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC9748020
# Paper: Willems et al., Scientific Reports 2022 (DOI: 10.1038/s41598-022-26011-6)
# Title: "Transcriptomic differences between fibrotic and non-fibrotic testicular tissue reveal
#         possible key players in Klinefelter syndrome-related testicular fibrosis"
# Accession: GSE200680 (20 HTSeq raw count files: 10 Fibrotic [5 KS + 5 TA] vs 10 Non-fibrotic [5 SCO + 5 FC])
# Methods (XML): STAR v2.5.0c (hg19) -> HTSeq v0.11.0 -> DESeq2 v1.24.0, lfcShrink(type="apeglm"),
#   DEGs extracted at |log2FoldChange| > 2 (after apeglm shrinkage) and padj < 0.01 (Analysis 1: Fibrotic vs Non-fibrotic,
#   published in MOESM3_ESM.xlsx "DEGs analysis 1": 731 DEGs).
#   Note: Analysis 2 (KS n=5 vs TA n=5) and Extra (KS n=5 vs FC n=5) have max cell n = 5 < 7 (immune).
#   Analysis 1 (Fibrotic n=10 vs Non-fibrotic n=10) crosses minReplicatesForReplace = 7 in BOTH groups!

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
counts_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9748020", "counts")
}
pub_tsv <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9748020", "moesm3_analysis1.tsv")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9748020", "replay_PMC9748020_out.json")
}

cat("=== PMC9748020 Replay (Willems et al., Sci Rep 2022, GSE200680) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# Sample metadata directly from GSE200680_series_matrix.txt.gz:
# GSM6041941..945 = KS (Fibrotic), GSM6041946..950 = TA (Fibrotic)
# GSM6041951..955 = SCO (Non-fibrotic), GSM6041956..960 = FC (Non-fibrotic)
files <- sort(list.files(counts_dir, pattern = "\\.count\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(files) == 20)
gsms <- sub("_(.*)$", "", basename(files))

sample_df <- data.frame(
  gsm = gsms,
  file = files,
  subgroup = c(rep("KS", 5), rep("TA", 5), rep("SCO", 5), rep("FC", 5)),
  fibrosis = factor(c(rep("Fibrotic", 10), rep("NonFibrotic", 10)),
                    levels = c("NonFibrotic", "Fibrotic")),
  stringsAsFactors = FALSE
)
rownames(sample_df) <- sample_df$gsm
print(table(sample_df$fibrosis, sample_df$subgroup))

# Read HTSeq counts and strip summary rows (__no_feature, __ambiguous, etc.)
read_htseq <- function(fp) {
  d <- read.table(fp, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
  d <- d[!startsWith(d$V1, "__"), , drop = FALSE]
  setNames(as.integer(d$V2), d$V1)
}
lst <- lapply(sample_df$file, read_htseq)
genes <- names(lst[[1]])
for (k in seq_along(lst)) stopifnot(identical(names(lst[[k]]), genes))
raw_mat <- do.call(cbind, lst)
colnames(raw_mat) <- sample_df$gsm
rownames(raw_mat) <- genes
cat("Loaded HTSeq matrix:", nrow(raw_mat), "genes x", ncol(raw_mat), "samples\n")

# Helper: Wilcoxon AUC (positive when idx1 > idx2 -> AUC > 0.5)
calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# Optional Ensembl -> Symbol mapping
ens_base <- sub("\\..*$", "", rownames(raw_mat))
sym_map <- setNames(rownames(raw_mat), rownames(raw_mat))
if (requireNamespace("org.Hs.eg.db", quietly = TRUE) && requireNamespace("AnnotationDbi", quietly = TRUE)) {
  mapped <- suppressMessages(AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = unique(ens_base),
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  ))
  s <- unname(mapped[ens_base])
  sym_map <- ifelse(!is.na(s) & nzchar(s), s, rownames(raw_mat))
  names(sym_map) <- rownames(raw_mat)
}

run_variant <- function(mat, label) {
  cat(sprintf("\n--- Variant: %s (nrow=%d) ---\n", label, nrow(mat)))
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = sample_df, design = ~ fibrosis)
  dds <- suppressMessages(DESeq(dds))
  coef_name <- "fibrosis_Fibrotic_vs_NonFibrotic"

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
  sig01_fc2_bug <- tested & (res_raw$padj < 0.01) & !is.na(res_bug$log2FoldChange) & (abs(res_bug$log2FoldChange) > 2)
  sig01_fc2_fix <- tested & (res_raw$padj < 0.01) & !is.na(res_fix$log2FoldChange) & (abs(res_fix$log2FoldChange) > 2)

  bug <- res_bug$log2FoldChange
  fix <- res_fix$log2FoldChange
  valid <- !is.na(bug) & !is.na(fix)
  abs_delta <- abs(bug - fix)
  flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & valid & (abs_delta >= 1.0)

  # limma-voom comparator
  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ fibrosis, data = sample_df)
  keep_v <- rowSums(mat) > 0
  v <- voom(dge[keep_v, ], des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "fibrosisFibrotic", number = Inf, sort.by = "none")
  voom_lfc <- setNames(tt$logFC, rownames(tt))

  # Wilcoxon AUC on DESeq2 normalized counts (Fibrotic vs NonFibrotic)
  norm_mat <- counts(dds, normalized = TRUE)
  idx1 <- which(sample_df$fibrosis == "Fibrotic")
  idx2 <- which(sample_df$fibrosis == "NonFibrotic")

  sf_idx <- which(flips_sig)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- if (gid %in% names(voom_lfc)) unname(voom_lfc[gid]) else NA_real_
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
        gene_id = gid,
        symbol = unname(sym_map[gid]),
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

  # Top shifted padj<0.05 genes regardless of flip
  sd_idx <- which(sig_d1)
  sd_idx <- sd_idx[order(abs_delta[sd_idx], decreasing = TRUE)]
  top_shifts <- list()
  for (k in seq_len(min(15, length(sd_idx)))) {
    gi <- sd_idx[k]
    gid <- rownames(dds)[gi]
    vl <- if (gid %in% names(voom_lfc)) unname(voom_lfc[gid]) else NA_real_
    au <- calc_auc(norm_mat[gid, ], idx1, idx2)
    top_shifts[[k]] <- list(
      gene_id = gid,
      symbol = unname(sym_map[gid]),
      baseMean = round(res_raw$baseMean[gi], 4),
      padj = res_raw$padj[gi],
      unshrunk_lfc = round(res_raw$log2FoldChange[gi], 4),
      buggy_lfc = round(bug[gi], 6),
      fixed_lfc = round(fix[gi], 6),
      abs_delta = round(abs_delta[gi], 4),
      voom_lfc = round(vl, 4),
      wilcox_auc = round(au, 4)
    )
  }

  # Cross-check vs published MOESM3 DEGs analysis 1
  pub_check <- NULL
  if (file.exists(pub_tsv)) {
    pub <- read.table(pub_tsv, header = TRUE, sep = "\t", stringsAsFactors = FALSE, quote = "")
    # Map replay symbols to pub
    df_rep <- data.frame(
      gene_id = rownames(dds),
      symbol = unname(sym_map[rownames(dds)]),
      baseMean = res_raw$baseMean,
      padj = res_raw$padj,
      replaced = replaced,
      buggy_lfc = bug,
      fixed_lfc = fix,
      abs_delta = abs_delta,
      stringsAsFactors = FALSE
    )
    df_rep <- df_rep[!duplicated(df_rep$symbol), ]
    m <- merge(pub, df_rep, by.x = "SYMBOL", by.y = "symbol")
    ok <- !is.na(m$pub_lfc) & !is.na(m$buggy_lfc) & !is.na(m$fixed_lfc)
    m_ok <- m[ok, ]
    pub_rep <- m_ok[m_ok$replaced, ]
    pub_flips <- m_ok[m_ok$buggy_lfc != 0 & m_ok$fixed_lfc != 0 & sign(m_ok$buggy_lfc) != sign(m_ok$fixed_lfc), ]
    pub_check <- list(
      n_pub_rows = nrow(pub),
      n_matched = nrow(m_ok),
      n_pub_replaced = sum(m_ok$replaced),
      n_pub_delta_ge_1 = sum(m_ok$abs_delta >= 1.0),
      n_pub_flips = nrow(pub_flips),
      pearson_buggy_vs_pub = cor(m_ok$buggy_lfc, m_ok$pub_lfc),
      pearson_fixed_vs_pub = cor(m_ok$fixed_lfc, m_ok$pub_lfc),
      spearman_buggy_vs_pub = cor(m_ok$buggy_lfc, m_ok$pub_lfc, method = "spearman"),
      spearman_fixed_vs_pub = cor(m_ok$fixed_lfc, m_ok$pub_lfc, method = "spearman"),
      replaced_pearson_buggy = if (nrow(pub_rep) >= 3) cor(pub_rep$buggy_lfc, pub_rep$pub_lfc) else NA_real_,
      replaced_pearson_fixed = if (nrow(pub_rep) >= 3) cor(pub_rep$fixed_lfc, pub_rep$pub_lfc) else NA_real_,
      pub_top_replaced_genes = head(pub_rep[order(pub_rep$abs_delta, decreasing = TRUE),
                                            c("SYMBOL", "pub_lfc", "buggy_lfc", "fixed_lfc", "abs_delta", "padj")], 10)
    )
    cat(sprintf("  [MOESM3 check] matched=%d/%d, replaced=%d, |delta|>=1=%d, flips=%d; all r(bug)=%.5f vs r(fix)=%.5f; replaced r(bug)=%.5f vs r(fix)=%.5f\n",
                pub_check$n_matched, pub_check$n_pub_rows, pub_check$n_pub_replaced,
                pub_check$n_pub_delta_ge_1, pub_check$n_pub_flips,
                pub_check$pearson_buggy_vs_pub, pub_check$pearson_fixed_vs_pub,
                ifelse(is.na(pub_check$replaced_pearson_buggy), NA, pub_check$replaced_pearson_buggy),
                ifelse(is.na(pub_check$replaced_pearson_fixed), NA, pub_check$replaced_pearson_fixed)))
  }

  max_d_sig <- if (any(sig05 & valid)) max(abs_delta[sig05 & valid]) else 0
  cat(sprintf("  tested=%d, replaced=%d, total_flips=%d, sig05_flips=%d, sig05_d>=1=%d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d, DEGs(padj<0.01,|LFC|>2): bug=%d fix=%d\n",
              sum(tested), sum(replaced), sum(flips_all), sum(flips_sig), sum(sig_d1),
              max_d_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total,
              sum(sig01_fc2_bug), sum(sig01_fc2_fix)))

  list(
    variant = label,
    primary_contrast = coef_name,
    n_genes_input = nrow(mat),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(sum(replaced)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
    max_abs_delta_sig = round(max_d_sig, 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    n_pub_threshold_buggy = as.integer(sum(sig01_fc2_bug)),
    n_pub_threshold_fixed = as.integer(sum(sig01_fc2_fix)),
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts,
    moesm3_check = pub_check
  )
}

res_all <- run_variant(raw_mat, "unfiltered_all_htseq_rows")
res_nz <- run_variant(raw_mat[rowSums(raw_mat) > 0, ], "nonzero_rows")
res_ge10 <- run_variant(raw_mat[rowSums(raw_mat) >= 10, ], "rowSums_ge_10")

out <- list(
  pmcid = "PMC9748020",
  accession = "GSE200680",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  variants = list(
    unfiltered = res_all,
    nonzero = res_nz,
    rowSums_ge_10 = res_ge10
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote JSON:", out_json, "\n")
