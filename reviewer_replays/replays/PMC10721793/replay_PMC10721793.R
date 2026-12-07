#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10721793)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10721793
# ---------------------------------------------------------------------------
# Replay audit of PMC10721793 (Nat Commun 2023, 10.1038/s41467-023-43336-6)
# GEO GSE194244: peripheral blood ILC2s from 12 Healthy Controls (HC) vs 19 IPF patients
# Runs DESeq2 + lfcShrink (apeglm & normal) buggy vs fixed (counts(dds_rep) <- counts(dds, replaced=TRUE))
# plus limma-voom and Wilcoxon AUC independent direction checks.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10721793", "raw")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10721793", "replay_PMC10721793_out.json")

files <- sort(list.files(data_dir, pattern = "\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(files) == 31)

sample_names <- sub("^GSM\\d+_([^_]+)_.*$", "\\1", basename(files))
condition <- ifelse(grepl("^HC", sample_names), "HC", "IPF")
stopifnot(sum(condition == "HC") == 12, sum(condition == "IPF") == 19)

# Read and assemble integer count matrix
lst <- lapply(files, function(f) {
  df <- read.delim(gzfile(f), header = FALSE, stringsAsFactors = FALSE)
  setNames(as.integer(df[[2]]), df[[1]])
})
genes <- names(lst[[1]])
for (i in seq_along(lst)) {
  stopifnot(identical(names(lst[[i]]), genes))
}
mat <- do.call(cbind, lst)
rownames(mat) <- genes
colnames(mat) <- sample_names
storage.mode(mat) <- "integer"

coldata <- data.frame(
  sample = sample_names,
  condition = factor(condition, levels = c("HC", "IPF")),
  row.names = sample_names
)

calc_auc <- function(x_ipf, x_hc) {
  # P(IPF > HC) + 0.5 * P(IPF == HC)
  r <- rank(c(x_ipf, x_hc))
  n1 <- length(x_ipf)
  n2 <- length(x_hc)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_audit <- function(count_mat, label, shrink_type = "apeglm") {
  dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  res_unshrunk <- results(dds, name = "condition_IPF_vs_HC")
  res_buggy <- lfcShrink(dds, coef = "condition_IPF_vs_HC", type = shrink_type, quiet = TRUE)

  # Fixed: replace raw assay counts with Cook's-replaced counts before lfcShrink
  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = "condition_IPF_vs_HC", type = shrink_type, quiet = TRUE)

  # Replace tracking
  raw_c <- counts(dds, normalized = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  replaced_flag <- rowSums(raw_c != rep_c) > 0
  n_replaced <- sum(replaced_flag)

  # Independent direction checks: limma-voom & Wilcoxon AUC on DESeq2 normalized counts
  dge <- DGEList(counts = count_mat)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ condition, data = coldata)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "conditionIPF", number = Inf, sort.by = "none")
  voom_lfc <- tt[rownames(count_mat), "logFC"]

  norm_c <- counts(dds, normalized = TRUE)
  idx_ipf <- which(coldata$condition == "IPF")
  idx_hc  <- which(coldata$condition == "HC")

  df <- data.frame(
    gene = rownames(count_mat),
    baseMean = res_unshrunk$baseMean,
    unshrunk_lfc = res_unshrunk$log2FoldChange,
    stat = res_unshrunk$stat,
    pvalue = res_unshrunk$pvalue,
    padj = res_unshrunk$padj,
    buggy_lfc = res_buggy$log2FoldChange,
    buggy_se = res_buggy$lfcSE,
    fixed_lfc = res_fixed$log2FoldChange,
    fixed_se = res_fixed$lfcSE,
    replaced = replaced_flag,
    voom_lfc = voom_lfc,
    stringsAsFactors = FALSE
  )
  df$delta <- df$buggy_lfc - df$fixed_lfc
  df$abs_delta <- abs(df$delta)

  tested <- !is.na(df$padj)
  sig05 <- tested & df$padj < 0.05
  sig_replaced <- sig05 & df$replaced
  sign_flip_all <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  sign_flip_sig <- sig05 & sign_flip_all
  stat_flip_sig <- sig05 & !is.na(df$buggy_lfc) & !is.na(df$stat) & (sign(df$buggy_lfc) != sign(df$stat)) & (df$buggy_lfc != 0)

  # Compute Wilcoxon AUC for all replaced or sig-flip genes
  check_idx <- which(df$replaced | sign_flip_sig | df$abs_delta >= 0.5)
  df$wilcox_auc <- NA_real_
  for (k in check_idx) {
    df$wilcox_auc[k] <- calc_auc(norm_c[k, idx_ipf], norm_c[k, idx_hc])
  }

  flips_df <- df[sign_flip_sig, , drop = FALSE]
  flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]
  voom_agree_fixed <- if (nrow(flips_df) > 0) sum(sign(flips_df$voom_lfc) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L
  auc_agree_fixed  <- if (nrow(flips_df) > 0) sum(sign(flips_df$wilcox_auc - 0.5) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L

  shifts_df <- df[sig05 & df$abs_delta >= 0.5, , drop = FALSE]
  shifts_df <- shifts_df[order(-shifts_df$abs_delta), , drop = FALSE]

  # Paper Fig 8b check: log2FC > 5 & P < 1e-25
  fig8b_buggy <- sum(!is.na(df$pvalue) & df$pvalue < 1e-25 & df$buggy_lfc > 5, na.rm = TRUE)
  fig8b_fixed <- sum(!is.na(df$pvalue) & df$pvalue < 1e-25 & df$fixed_lfc > 5, na.rm = TRUE)

  # Fig 8d marker genes check
  markers <- intersect(c("IL5", "IL13", "IL1RL1", "IFNGR1", "IFNGR2", "GATA3"), df$gene)
  marker_tbl <- df[match(markers, df$gene), c("gene", "baseMean", "unshrunk_lfc", "buggy_lfc", "fixed_lfc", "pvalue", "padj", "replaced")]

  list(
    label = label,
    shrink_type = shrink_type,
    n_genes_input = nrow(count_mat),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced_total = n_replaced,
    n_replaced_sig05 = sum(sig_replaced),
    n_flips_all = sum(sign_flip_all),
    n_flips_sig05 = sum(sign_flip_sig),
    n_stat_vs_buggy_flips_sig05 = sum(stat_flip_sig),
    n_sig05_delta_ge_1 = sum(sig05 & df$abs_delta >= 1.0, na.rm = TRUE),
    n_sig05_delta_ge_05 = sum(sig05 & df$abs_delta >= 0.5, na.rm = TRUE),
    max_abs_delta_all = if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0,
    max_abs_delta_sig05 = if (any(sig05)) max(df$abs_delta[sig05], na.rm = TRUE) else 0,
    voom_agree_fixed_on_sig_flips = voom_agree_fixed,
    auc_agree_fixed_on_sig_flips = auc_agree_fixed,
    fig8b_high_genes_buggy = fig8b_buggy,
    fig8b_high_genes_fixed = fig8b_fixed,
    top_sig_flips = head(flips_df, 25),
    top_sig_shifts = head(shifts_df, 20),
    fig8d_markers = marker_tbl
  )
}

# Filter 1 (Primary): non-zero expressed genes excluding abnormally high (> mean + 2*SD) & low (< mean - 2*SD on log2(mean+1))
rm_raw <- rowMeans(mat)
keep_nz <- rowSums(mat) > 0
log_m <- log2(rm_raw[keep_nz] + 1)
mu_l <- mean(log_m); sd_l <- sd(log_m)
keep_log2sd <- keep_nz
keep_log2sd[keep_nz] <- (log_m >= (mu_l - 2 * sd_l)) & (log_m <= (mu_l + 2 * sd_l))

# Filter 2: raw mean within mean ± 2*SD (after removing all-zero genes)
mu_r <- mean(rm_raw[keep_nz]); sd_r <- sd(rm_raw[keep_nz])
keep_raw2sd <- keep_nz & (rm_raw >= (mu_r - 2 * sd_r)) & (rm_raw <= (mu_r + 2 * sd_r))

# Filter 3: standard rowSums >= 10
keep_rs10 <- rowSums(mat) >= 10

cat(sprintf("Input matrix: %d genes x %d samples (12 HC, 19 IPF)\n", nrow(mat), ncol(mat)))
cat(sprintf("Filter sizes: nz=%d, log2sd=%d, raw2sd=%d, rs10=%d\n", sum(keep_nz), sum(keep_log2sd), sum(keep_raw2sd), sum(keep_rs10)))

results <- list(
  pmcid = "PMC10721793",
  gse = "GSE194244",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  n_hc = 12,
  n_ipf = 19,
  runs = list(
    primary_raw2sd_apeglm = run_audit(mat[keep_raw2sd, ], "raw_mean_2SD_apeglm", "apeglm"),
    sens_raw2sd_normal    = run_audit(mat[keep_raw2sd, ], "raw_mean_2SD_normal", "normal"),
    sens_log2sd_apeglm    = run_audit(mat[keep_log2sd, ], "log2_mean_2SD_apeglm", "apeglm"),
    sens_log2sd_normal    = run_audit(mat[keep_log2sd, ], "log2_mean_2SD_normal", "normal"),
    sens_rs10_apeglm      = run_audit(mat[keep_rs10, ],   "rowSums10_apeglm", "apeglm")
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)

for (nm in names(results$runs)) {
  r <- results$runs[[nm]]
  cat(sprintf(
    "\n[%s] tested=%d sig05=%d replaced=%d(sig=%d) sig05_flips=%d(voom=%d,auc=%d) sig05_d>=1=%d max|d|_sig=%.4f fig8b(bug=%d,fix=%d)\n",
    nm, r$n_genes_tested, r$n_sig05, r$n_replaced_total, r$n_replaced_sig05,
    r$n_flips_sig05, r$voom_agree_fixed_on_sig_flips, r$auc_agree_fixed_on_sig_flips,
    r$n_sig05_delta_ge_1, r$max_abs_delta_sig05, r$fig8b_high_genes_buggy, r$fig8b_high_genes_fixed
  ))
  if (nrow(r$top_sig_flips) > 0) {
    print(head(r$top_sig_flips[, c("gene", "baseMean", "stat", "buggy_lfc", "fixed_lfc", "voom_lfc", "wilcox_auc", "padj", "delta")], 8))
  }
}
