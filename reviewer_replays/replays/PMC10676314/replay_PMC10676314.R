#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10676314)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10676314
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10676314
# Paper: Awamleh et al., Human Genetics 2023 (DOI: 10.1007/s00439-023-02608-3; preprint PMC10418288)
# Title: "KAT6A mutations in Arboleda-Tham syndrome drive epigenetic regulation of posterior HOXC cluster"
# Accession: GSE237022 (SubSeries of GSE237023; 7 ARTHS/KAT6A vs 8 Control dermal fibroblast RNA-seq)
# Data sources (BOTH audited):
#   1) Primary: GSE237022_KAT6A_fibro_RNAseq_norm_counts.csv.gz (60,662 GENCODE v31 genes x 15 samples:
#      7 KAT6A vs 8 Control, PLUS the authors' published DESeq2 + apeglm table: baseMean, log2FoldChange, lfcSE, pvalue, padj).
#      Because DESeq2 normalized counts equal raw_integer / sizeFactor_j at 15-digit IEEE-754 precision,
#      dividing each sample column by its minimum positive value (1 / sizeFactor_j) losslessly recovers
#      exact raw integer counts across all 15 samples x 60,662 genes (verified max_int_err < 1e-9!).
#   2) Independent sensitivity: Official NCBI GEO pre-computed raw integer counts
#      GSE237022_raw_counts_GRCh38.p13_NCBI.tsv.gz (39,376 Entrez genes x 12 processed GSMs: 5 KAT6A vs 7 Control;
#      Control n=7 >= minReplicatesForReplace=7).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
norm_csv_gz <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10676314", "GSE237022_norm_counts.csv.gz")
}
ncbi_tsv_gz <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10676314", "GSE237022_raw_counts_GRCh38.p13_NCBI.tsv.gz")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10676314", "replay_PMC10676314_out.json")
}

cat("=== PMC10676314 Replay (Awamleh et al., Hum Genet 2023, GSE237022) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# 1. Lossless integer count recovery from GSE237022_KAT6A_fibro_RNAseq_norm_counts.csv.gz
df <- read.csv(gzfile(norm_csv_gz), stringsAsFactors = FALSE, check.names = FALSE)
sample_cols <- c("CTRL_11", "CTRL_9", "MGD1094", "MGD1105", "MGD1135", "MGD1149", "MGD1191",
                 "CTRL_12", "CTRL_8", "CTRL_6", "CTRL_10", "MGD1618", "MGD1360", "CTRL_5", "CTRL_1")
stopifnot(all(sample_cols %in% colnames(df)))

norm_mat_pub <- as.matrix(df[, sample_cols])
storage.mode(norm_mat_pub) <- "numeric"
rownames(norm_mat_pub) <- make.unique(df$gene_id)

# Recover exact size factors: for each sample, min(x[x > 0]) = 1 / sizeFactor_j (verify all ratios integer!)
inv_sf <- apply(norm_mat_pub, 2, function(col) min(col[col > 0], na.rm = TRUE))
rec_float <- sweep(norm_mat_pub, 2, inv_sf, "/")
rec_int <- round(rec_float)
max_int_err <- max(abs(rec_float - rec_int), na.rm = TRUE)
cat(sprintf("Lossless raw integer recovery (60,662 x 15): max_int_err = %.3e\n", max_int_err))
stopifnot(max_int_err < 1e-6)
storage.mode(rec_int) <- "integer"

cond <- factor(ifelse(startsWith(sample_cols, "MGD"), "KAT6A", "Control"),
               levels = c("Control", "KAT6A"))
meta15 <- data.frame(sample = sample_cols, condition = cond, row.names = sample_cols)
print(table(meta15$condition))

# Run DESeq2 (~ condition) on exact recovered 15-sample matrix
dds15 <- DESeqDataSetFromMatrix(countData = rec_int, colData = meta15, design = ~ condition)
dds15 <- suppressMessages(DESeq(dds15))
coef15 <- "condition_KAT6A_vs_Control"
res15_raw <- results(dds15, name = coef15)
res15_bug <- suppressMessages(lfcShrink(dds15, coef = coef15, type = "apeglm"))

dds15_rep <- dds15
if ("replaceCounts" %in% assayNames(dds15_rep)) {
  counts(dds15_rep) <- counts(dds15, replaced = TRUE)
}
res15_fix <- suppressMessages(lfcShrink(dds15_rep, coef = coef15, type = "apeglm"))

# Cross-check against published DESeq2+apeglm columns embedded in GSE237022_norm_counts.csv.gz!
pub_lfc <- df$log2FoldChange
pub_padj <- df$padj
pub_bm <- df$baseMean
ok_pub <- !is.na(pub_lfc) & !is.na(res15_bug$log2FoldChange) & !is.na(res15_fix$log2FoldChange)
replaced15 <- if ("replaceCounts" %in% assayNames(dds15)) {
  rf <- mcols(dds15)$replace
  !is.na(rf) & rf
} else rep(FALSE, nrow(dds15))

ok_rep <- ok_pub & replaced15
pub_check <- list(
  n_matched = sum(ok_pub),
  pub_n_sig05 = sum(!is.na(pub_padj) & pub_padj < 0.05),
  replay_n_sig05 = sum(!is.na(res15_raw$padj) & res15_raw$padj < 0.05),
  baseMean_max_diff = max(abs(pub_bm[ok_pub] - res15_raw$baseMean[ok_pub])),
  all_pearson_buggy_vs_pub = cor(res15_bug$log2FoldChange[ok_pub], pub_lfc[ok_pub]),
  all_pearson_fixed_vs_pub = cor(res15_fix$log2FoldChange[ok_pub], pub_lfc[ok_pub]),
  all_max_diff_buggy_vs_pub = max(abs(res15_bug$log2FoldChange[ok_pub] - pub_lfc[ok_pub])),
  all_max_diff_fixed_vs_pub = max(abs(res15_fix$log2FoldChange[ok_pub] - pub_lfc[ok_pub])),
  replaced_n = sum(ok_rep),
  replaced_pearson_buggy_vs_pub = if (sum(ok_rep) >= 3) cor(res15_bug$log2FoldChange[ok_rep], pub_lfc[ok_rep]) else NA_real_,
  replaced_pearson_fixed_vs_pub = if (sum(ok_rep) >= 3) cor(res15_fix$log2FoldChange[ok_rep], pub_lfc[ok_rep]) else NA_real_,
  replaced_mae_buggy_vs_pub = if (sum(ok_rep) > 0) mean(abs(res15_bug$log2FoldChange[ok_rep] - pub_lfc[ok_rep])) else NA_real_,
  replaced_mae_fixed_vs_pub = if (sum(ok_rep) > 0) mean(abs(res15_fix$log2FoldChange[ok_rep] - pub_lfc[ok_rep])) else NA_real_
)
cat(sprintf("[Published table parity (n=%d)] pub_sig05=%d vs replay_sig05=%d; baseMean maxDiff=%.3e\n",
            pub_check$n_matched, pub_check$pub_n_sig05, pub_check$replay_n_sig05, pub_check$baseMean_max_diff))
cat(sprintf("  All genes: r(bug)=%.8f (maxDiff=%.4e) vs r(fix)=%.8f (maxDiff=%.4e)\n",
            pub_check$all_pearson_buggy_vs_pub, pub_check$all_max_diff_buggy_vs_pub,
            pub_check$all_pearson_fixed_vs_pub, pub_check$all_max_diff_fixed_vs_pub))
cat(sprintf("  Replaced genes (n=%d): r(bug)=%.6f (MAE=%.4e) vs r(fix)=%.6f (MAE=%.4e)\n",
            pub_check$replaced_n, pub_check$replaced_pearson_buggy_vs_pub, pub_check$replaced_mae_buggy_vs_pub,
            pub_check$replaced_pearson_fixed_vs_pub, pub_check$replaced_mae_fixed_vs_pub))

eval_metrics <- function(dds, res_raw, res_bug, res_fix, raw_mat, meta_df, coef_voom, grp1, grp2,
                         sym_vec, pub_lfc_vec = NULL, pub_padj_vec = NULL, label = "primary") {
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

  keep_v <- rowSums(raw_mat) > 0
  dge <- calcNormFactors(DGEList(counts = raw_mat[keep_v, , drop = FALSE]))
  des <- model.matrix(~ condition, data = meta_df)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = coef_voom, number = Inf, sort.by = "none")
  voom_lfc <- setNames(tt$logFC, rownames(tt))

  norm_m <- counts(dds, normalized = TRUE)
  idx1 <- which(meta_df$condition == grp1)
  idx2 <- which(meta_df$condition == grp2)

  sf_idx <- which(flips_sig)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- if (gid %in% names(voom_lfc)) unname(voom_lfc[gid]) else NA_real_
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
      rec <- list(
        gene_id = gid,
        gene = unname(sym_vec[gi]),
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
      if (!is.null(pub_lfc_vec)) {
        rec$pub_lfc <- signif(pub_lfc_vec[gi], 6)
        rec$pub_padj <- pub_padj_vec[gi]
      }
      top_flips[[length(top_flips) + 1L]] <- rec
    }
  }

  # Also capture top shifted sig genes & top shifted all genes
  sd_idx <- which(sig05 & valid & replaced)
  sd_idx <- sd_idx[order(abs_delta[sd_idx], decreasing = TRUE)]
  top_sig_shifts <- list()
  for (k in seq_len(min(10, length(sd_idx)))) {
    gi <- sd_idx[k]
    gid <- rownames(dds)[gi]
    rec <- list(
      gene_id = gid,
      gene = unname(sym_vec[gi]),
      baseMean = signif(res_raw$baseMean[gi], 6),
      padj = res_raw$padj[gi],
      unshrunk_lfc = signif(res_raw$log2FoldChange[gi], 6),
      buggy_lfc = signif(bug[gi], 6),
      fixed_lfc = signif(fix[gi], 6),
      abs_delta = signif(abs_delta[gi], 6)
    )
    if (!is.null(pub_lfc_vec)) rec$pub_lfc <- signif(pub_lfc_vec[gi], 6)
    top_sig_shifts[[k]] <- rec
  }

  max_d_sig <- if (any(sig05 & valid)) max(abs_delta[sig05 & valid]) else 0
  max_d_all <- if (any(valid)) max(abs_delta[valid]) else 0
  cat(sprintf("[%s] tested=%d, sig05=%d, replaced=%d, total_flips=%d, sig05_flips=%d, sig05_d>=1=%d, max|d|_sig=%.6f, max|d|_all=%.6f, voom=%d/%d, wilcox=%d/%d\n",
              label, sum(tested), sum(sig05), sum(replaced), sum(flips_all), sum(flips_sig), sum(sig_d1),
              max_d_sig, max_d_all, voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    variant = label,
    primary_contrast = "condition_KAT6A_vs_Control",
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
    top_sig_flips = top_flips,
    top_sig_shifts = top_sig_shifts
  )
}

m15 <- eval_metrics(dds15, res15_raw, res15_bug, res15_fix, rec_int, meta15,
                    "conditionKAT6A", "KAT6A", "Control", df$gene_name, pub_lfc, pub_padj,
                    label = "primary_recovered_15samples_7v8")

# 2. Independent sensitivity: Official NCBI pre-computed raw counts (12 GSMs: 5 KAT6A vs 7 Control)
ncbi_df <- read.table(gzfile(ncbi_tsv_gz), header = TRUE, sep = "\t", check.names = FALSE)
ncbi_mat <- as.matrix(ncbi_df[, -1])
storage.mode(ncbi_mat) <- "integer"
rownames(ncbi_mat) <- as.character(ncbi_df[[1]])
kat_gsms <- c("GSM7593134", "GSM7593135", "GSM7593136", "GSM7593137", "GSM7593138")
meta12 <- data.frame(
  gsm = colnames(ncbi_mat),
  condition = factor(ifelse(colnames(ncbi_mat) %in% kat_gsms, "KAT6A", "Control"),
                     levels = c("Control", "KAT6A")),
  row.names = colnames(ncbi_mat)
)
dds12 <- suppressMessages(DESeq(DESeqDataSetFromMatrix(ncbi_mat, meta12, ~ condition)))
res12_raw <- results(dds12, name = "condition_KAT6A_vs_Control")
res12_bug <- suppressMessages(lfcShrink(dds12, coef = "condition_KAT6A_vs_Control", type = "apeglm"))
dds12_rep <- dds12
if ("replaceCounts" %in% assayNames(dds12_rep)) counts(dds12_rep) <- counts(dds12, replaced = TRUE)
res12_fix <- suppressMessages(lfcShrink(dds12_rep, coef = "condition_KAT6A_vs_Control", type = "apeglm"))

m12 <- eval_metrics(dds12, res12_raw, res12_bug, res12_fix, ncbi_mat, meta12,
                    "conditionKAT6A", "KAT6A", "Control", rownames(ncbi_mat),
                    label = "sensitivity_ncbi_raw_12samples_5v7")

out <- list(
  pmcid = "PMC10676314",
  accession = "GSE237022",
  max_int_recovery_error = max_int_err,
  published_table_parity = pub_check,
  primary_7v8 = m15,
  sensitivity_ncbi_5v7 = m12,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma"))
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON:", out_json, "\n")
