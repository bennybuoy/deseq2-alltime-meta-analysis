#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13140379)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13140379
# ---------------------------------------------------------------------------
# Standalone replay script for PMC13140379
# Journal of Diabetes Research (2026-03-24), DOI: 10.1155/jdr/7913374
# "Disruption of Mitophagy-Related Gene Expression in Gestational Diabetes Mellitus:
#  A Transcriptomic and Machine Learning Approach"
#
# Reproduces Methods 2.7 (GSE154377 maternal blood RNA-seq, raw integer counts merged across GSMs):
#   - Restricted to Gestational Diabetes (GDM) and No Complications (Normal) pregnancies
#   - Design: ~ condition (levels = c("Normal", "GDM")), contrast GDM vs Normal
#   - Prefilter: rowSums(counts) >= 10
#   - Shrinkage: lfcShrink(dds, coef = "condition_GDM_vs_Normal", type = "apeglm")
#   - Replays both overall maternal-blood model (27 GDM vs 35 Normal; and 33 vs 44 incl. cordB)
#     and all 4 trimester/stage models explicitly specified in Methods 2.7:
#     1stT (7 vs 8), 2ndT (7 vs 9), 3rdT (6 vs 9), delivery (7 vs 9).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13140379")
out_json <- file.path(data_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Parse GSE154377_series_matrix.txt.gz
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE154377_series_matrix.txt.gz")))
parse_row <- function(prefix) {
  ln <- sm_lines[startsWith(sm_lines, paste0(prefix, "\t"))][1]
  gsub('^"|"$', "", strsplit(ln, "\t", fixed = TRUE)[[1]][-1])
}
meta <- data.frame(
  gsm = parse_row("!Sample_geo_accession"),
  title = parse_row("!Sample_title"),
  comp = parse_row("!Sample_characteristics_ch1"),
  stringsAsFactors = FALSE
)
meta$condition <- ifelse(grepl("Gestational Diabetes", meta$comp), "GDM",
                  ifelse(grepl("No Complications", meta$comp), "Normal", NA_character_))
meta$stage <- ifelse(grepl("1st Trimester", meta$title), "1stT",
              ifelse(grepl("2nd Trimester", meta$title), "2ndT",
              ifelse(grepl("3rd Trimester", meta$title), "3rdT",
              ifelse(grepl("delivery", meta$title), "delivery",
              ifelse(grepl("cord blood", meta$title), "cordB", NA_character_)))))

meta_sub <- meta[!is.na(meta$condition), ]
rownames(meta_sub) <- meta_sub$gsm
cat("GSE154377 GDM/Normal samples:\n")
print(table(meta_sub$stage, meta_sub$condition))

# 2. Load raw integer count files from gse154377_raw/
raw_dir <- file.path(data_dir, "gse154377_raw")
all_files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
file_gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(all_files))
names(all_files) <- file_gsm
stopifnot(all(meta_sub$gsm %in% names(all_files)))

first_df <- read.delim(gzfile(all_files[meta_sub$gsm[1]]), header = FALSE, stringsAsFactors = FALSE)
keep_rows <- !grepl("^N_|^__", first_df$V1)
gene_ids <- first_df$V1[keep_rows]
cnt_mat <- matrix(0L, nrow = length(gene_ids), ncol = nrow(meta_sub),
                  dimnames = list(gene_ids, meta_sub$gsm))
for (i in seq_len(nrow(meta_sub))) {
  g <- meta_sub$gsm[i]
  d <- read.delim(gzfile(all_files[g]), header = FALSE, stringsAsFactors = FALSE)
  stopifnot(identical(d$V1[keep_rows], gene_ids))
  cnt_mat[, i] <- as.integer(d$V2[keep_rows])
}
cat("Loaded count matrix:", nrow(cnt_mat), "genes x", ncol(cnt_mat), "samples\n")

run_contrast <- function(idx, label) {
  cat("\n============================================================\n")
  cd <- meta_sub[idx, , drop = FALSE]
  cd$condition <- factor(cd$condition, levels = c("Normal", "GDM"))
  cm <- cnt_mat[, cd$gsm, drop = FALSE]
  keep <- rowSums(cm) >= 10
  cm <- cm[keep, , drop = FALSE]
  cat("Contrast:", label, "| N =", ncol(cm), "(GDM =", sum(cd$condition == "GDM"),
      ", Normal =", sum(cd$condition == "Normal"), ") | genes =", nrow(cm), "\n")

  dds <- DESeqDataSetFromMatrix(countData = cm, colData = cd, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "condition_GDM_vs_Normal"
  res_mle <- results(dds, contrast = c("condition", "GDM", "Normal"), alpha = 0.05)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  mm <- model.matrix(~ condition, data = cd)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "conditionGDM", number = Inf, sort.by = "none")

  norm_counts <- counts(dds, normalized = TRUE)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- cd$condition == "GDM"
  ctrl_mask <- cd$condition == "Normal"
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace

  df <- data.frame(
    gene_id = rownames(dds),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    is_replaced = replaced_flag,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    })
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
  top_shifts <- add_details(head(df[df$sig05 & df$is_replaced, ][order(-df$abs_delta[df$sig05 & df$is_replaced]), ], 10))

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- nrow(sig_flips)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("tested=%d | replaceable=%d | replaced=%d | tot_flips=%d | sig05_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f | voom=%d/%d | auc=%d/%d\n",
              n_tested, sum(dds$replaceable), n_replaced, n_total_flips, n_sig_flips,
              n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all,
              sum(sig_flips$voom_agrees_fixed), nrow(sig_flips),
              sum(sig_flips$auc_agrees_fixed), nrow(sig_flips)))
  if (nrow(sig_flips) > 0) {
    print(head(sig_flips[, c("gene_id", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced")], 15))
  }

  list(
    label = label,
    n_samples = ncol(cm),
    n_gdm = sum(case_mask),
    n_normal = sum(ctrl_mask),
    replaceable_samples = sum(dds$replaceable),
    n_genes_input = nrow(cm),
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    voom_agree = sprintf("%d/%d", sum(sig_flips$voom_agrees_fixed), nrow(sig_flips)),
    wilcox_agree = sprintf("%d/%d", sum(sig_flips$auc_agrees_fixed), nrow(sig_flips)),
    sig_flips = head(sig_flips, 30),
    top_sig_shifts = top_shifts
  )
}

res <- list(
  maternal_all_no_cordB = run_contrast(meta_sub$stage != "cordB", "maternal_all_no_cordB"),
  all_with_cordB = run_contrast(rep(TRUE, nrow(meta_sub)), "all_with_cordB"),
  trimester_1stT = run_contrast(meta_sub$stage == "1stT", "trimester_1stT"),
  trimester_2ndT = run_contrast(meta_sub$stage == "2ndT", "trimester_2ndT"),
  trimester_3rdT = run_contrast(meta_sub$stage == "3rdT", "trimester_3rdT"),
  delivery = run_contrast(meta_sub$stage == "delivery", "delivery")
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(res, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote", out_json, "\n")
