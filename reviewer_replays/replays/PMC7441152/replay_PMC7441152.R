#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7441152)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7441152
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC7441152
# DOI:        10.1038/s41598-020-70967-2
# Journal:    Scientific Reports (2020-08-20)
# Title:      Transcriptomics uncovers substantial variability associated with
#             alterations in manufacturing processes of macrophage cell therapy
#             products
# Accession:  GEO GSE146028 (GSE146028_raw_counts.tsv.gz; 37 samples across
#             7 cell types: CD14 n=9, Mreg_UKR n=9, M2a n=5, Mreg n=4,
#             PCMO n=4, M0 n=3, M1 n=3)
# Design:     ~ cell_type (unpaired 7-group design; Table 1 cross-check against
#             published DEG counts at s-value<=0.01, |LFC|>=1, baseMean>=5 with
#             apeglm lfcThreshold=1)
# Shrinkage:  apeglm (Methods: DESeq2 v1.24.0 + apeglm v1.6.0, lfcThreshold=1)
# Versions:   DESeq2, apeglm, limma recorded in output JSON
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7441152")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC7441152_summary.json")

counts_file <- file.path(data_dir, "GSE146028_raw_counts.tsv.gz")
matrix_file <- file.path(data_dir, "GSE146028_series_matrix.txt.gz")
stopifnot(file.exists(counts_file), file.exists(matrix_file))

raw_df <- read.table(gzfile(counts_file), header = TRUE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
mat <- as.matrix(raw_df)
storage.mode(mat) <- "integer"

cat("Raw matrix dim:", dim(mat), "\n")
cat("Colnames:", paste(colnames(mat), collapse = ", "), "\n")

# Parse cell type directly from colnames or series matrix
snames <- colnames(mat)
ctype <- ifelse(grepl("^CD14", snames, ignore.case = TRUE),     "CD14",
         ifelse(grepl("^Mreg_UKR", snames, ignore.case = TRUE), "Mreg_UKR",
         ifelse(grepl("^Mreg", snames, ignore.case = TRUE),     "Mreg",
         ifelse(grepl("^M2a", snames, ignore.case = TRUE),      "M2a",
         ifelse(grepl("^M1", snames, ignore.case = TRUE),       "M1",
         ifelse(grepl("^M0", snames, ignore.case = TRUE),       "M0",
         ifelse(grepl("^PCMO", snames, ignore.case = TRUE),     "PCMO", NA_character_)))))))

if (any(is.na(ctype))) {
  # Fallback: parse from series matrix titles/characteristics
  mlines <- readLines(gzfile(matrix_file))
  tline <- mlines[grepl("^!Sample_title", mlines)][1]
  cline <- mlines[grepl("^!Sample_characteristics_ch1\t\"cell type:", mlines)][1]
  titles <- gsub('"', '', strsplit(tline, "\t")[[1]][-1])
  ctypes_sm <- gsub('^cell type: ', '', gsub('"', '', strsplit(cline, "\t")[[1]][-1]))
  stopifnot(length(ctypes_sm) == ncol(mat))
  ctype <- ctypes_sm
}

coldata <- data.frame(
  sample = snames,
  cell_type = factor(ctype, levels = c("CD14", "Mreg_UKR", "Mreg", "M2a", "M1", "M0", "PCMO")),
  row.names = snames,
  stringsAsFactors = FALSE
)
cat("Cell type counts:\n")
print(table(coldata$cell_type))

# Keep genes with non-zero counts (paper uses baseMean >= 5 post-DESeq2)
keep <- rowSums(mat) > 0
mat_f <- mat[keep, , drop = FALSE]

audit_contrast <- function(ref_lvl, test_lvl, lfc_thresh = 1, label = NULL) {
  if (is.null(label)) label <- paste0(test_lvl, "_vs_", ref_lvl)
  cd <- coldata
  cd$cell_type <- relevel(cd$cell_type, ref = ref_lvl)
  coef_name <- paste0("cell_type_", test_lvl, "_vs_", ref_lvl)

  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = cd, design = ~ cell_type)
  dds <- DESeq(dds, quiet = TRUE)

  res_unshrunk <- results(dds, name = coef_name)
  res_buggy_t1 <- lfcShrink(dds, coef = coef_name, type = "apeglm", lfcThreshold = lfc_thresh, svalue = TRUE, quiet = TRUE)
  res_buggy_t0 <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed_t1 <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", lfcThreshold = lfc_thresh, svalue = TRUE, quiet = TRUE)
  res_fixed_t0 <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  rep_mask <- if (has_rep) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }

  # Published Table 1 rule: s-value <= 0.01, |LFC| >= 1, baseMean >= 5 (from lfcThreshold=1 apeglm)
  pub_bm <- !is.na(res_buggy_t1$baseMean) & res_buggy_t1$baseMean >= 5
  pub_buggy <- sum(pub_bm & !is.na(res_buggy_t1$svalue) & res_buggy_t1$svalue <= 0.01 & abs(res_buggy_t1$log2FoldChange) >= 1)
  pub_fixed <- sum(pub_bm & !is.na(res_fixed_t1$svalue) & res_fixed_t1$svalue <= 0.01 & abs(res_fixed_t1$log2FoldChange) >= 1)

  # limma-voom and Wilcoxon AUC
  dge <- calcNormFactors(DGEList(counts = mat_f))
  mm <- model.matrix(~ cell_type, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_col <- which(colnames(mm) == paste0("cell_type", test_lvl))
  stopifnot(length(voom_col) == 1)
  voom_lfc <- fit$coefficients[, voom_col]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(cd$cell_type == test_lvl)
  idx_neg <- which(cd$cell_type == ref_lvl)
  calc_auc <- function(x) {
    r <- rank(c(x[idx_pos], x[idx_neg]))
    n1 <- length(idx_pos); n2 <- length(idx_neg)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  }

  # Primary metrics using paper's exact apeglm(lfcThreshold=1) + padj<0.05 (and svalue<=0.01)
  b_lfc <- res_buggy_t1$log2FoldChange
  f_lfc <- res_fixed_t1$log2FoldChange
  padj  <- res_unshrunk$padj
  sval_b <- res_buggy_t1$svalue
  sval_f <- res_fixed_t1$svalue
  delta <- f_lfc - b_lfc
  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj) & padj < 0.05
  sig_sval <- valid & pub_bm & ((!is.na(sval_b) & sval_b <= 0.01) | (!is.na(sval_f) & sval_f <= 0.01))

  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all
  flips_sval <- sig_sval & flips_all

  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(mat_f))
  if (length(check_idx) > 0) {
    auc_vec[check_idx] <- apply(norm_cnt[check_idx, , drop = FALSE], 1, calc_auc)
  }

  agree_voom <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    ok <- !is.na(voom_lfc[idx]) & (sign(voom_lfc[idx]) == sign(f_lfc[idx]))
    list(fixed = as.integer(sum(ok)), total = as.integer(length(idx)))
  }
  agree_wilcox <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    w_sign <- ifelse(auc_vec[idx] > 0.5, 1, ifelse(auc_vec[idx] < 0.5, -1, 0))
    ok <- !is.na(w_sign) & (w_sign == sign(f_lfc[idx]))
    list(fixed = as.integer(sum(ok)), total = as.integer(length(idx)))
  }

  sig_idx <- which(flips_sig)
  all_idx <- which(flips_all)
  v_sig <- agree_voom(sig_idx); w_sig <- agree_wilcox(sig_idx)
  v_all <- agree_voom(all_idx); w_all <- agree_wilcox(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene = rownames(mat_f)[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 4),
      sval_buggy = signif(sval_b[i], 4),
      sval_fixed = signif(sval_f[i], 4),
      unshrunk_lfc = round(res_unshrunk$log2FoldChange[i], 4),
      buggy_lfc = round(b_lfc[i], 4),
      fixed_lfc = round(f_lfc[i], 4),
      delta = round(delta[i], 4),
      voom_lfc = round(voom_lfc[i], 4),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  # Also report lfcThreshold=0 (standard apeglm) counts for comparison
  b0 <- res_buggy_t0$log2FoldChange; f0 <- res_fixed_t0$log2FoldChange
  v0 <- !is.na(b0) & !is.na(f0)
  s0 <- v0 & !is.na(padj) & padj < 0.05
  fl0 <- s0 & (sign(b0) != sign(f0)) & (b0 != 0) & (f0 != 0)

  out <- list(
    model_label = label,
    primary_contrast = coef_name,
    n_samples = ncol(mat_f),
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_mask)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sval01_flips = as.integer(sum(flips_sval)),
    n_sig_delta_ge_1 = as.integer(sum(sig05 & abs(delta) >= 1)),
    max_abs_delta_sig = if (any(sig05)) round(max(abs(delta[sig05])), 6) else 0,
    max_abs_delta_all = if (any(valid)) round(max(abs(delta[valid])), 6) else 0,
    voom_fixed = v_sig$fixed,
    voom_total = v_sig$total,
    wilcox_fixed = w_sig$fixed,
    wilcox_total = w_sig$total,
    voom_all_flips_fixed = v_all$fixed,
    voom_all_flips_total = v_all$total,
    wilcox_all_flips_fixed = w_all$fixed,
    wilcox_all_flips_total = w_all$total,
    published_table1_check = list(
      rule = "svalue<=0.01 & |LFC|>=1 & baseMean>=5 (apeglm lfcThreshold=1)",
      deg_buggy = as.integer(pub_buggy),
      deg_fixed = as.integer(pub_fixed),
      deg_lost = as.integer(sum(pub_bm & !is.na(sval_b) & sval_b <= 0.01 & abs(b_lfc) >= 1 & !(!is.na(sval_f) & sval_f <= 0.01 & abs(f_lfc) >= 1))),
      deg_gained = as.integer(sum(pub_bm & !(!is.na(sval_b) & sval_b <= 0.01 & abs(b_lfc) >= 1) & (!is.na(sval_f) & sval_f <= 0.01 & abs(f_lfc) >= 1)))
    ),
    lfcThreshold0_sig_flips = as.integer(sum(fl0)),
    top_sig_flips = top_flips
  )
  cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sval01_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d Table1_DEGs=%d->%d (t0_sig_flips=%d)\n",
              label, out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sval01_flips, out$n_sig_delta_ge_1, out$max_abs_delta_sig,
              out$voom_fixed, out$voom_total, out$wilcox_fixed, out$wilcox_total,
              pub_buggy, pub_fixed, out$lfcThreshold0_sig_flips))
  out
}

# Primary focal contrasts from Table 1 (both n=9 groups, plus focal regulatory macrophage contrast Mreg_UKR vs Mreg):
# Table 1 published DEG counts: Mreg_UKR_vs_CD14 = 5,781; Mreg_UKR_vs_Mreg = 1,002; M2a_vs_CD14 = 6,637
res_mregukr_cd14 <- audit_contrast("CD14", "Mreg_UKR", 1, "Mreg_UKR_vs_CD14")
res_mregukr_mreg <- audit_contrast("Mreg", "Mreg_UKR", 1, "Mreg_UKR_vs_Mreg")
res_m2a_cd14     <- audit_contrast("CD14", "M2a",      1, "M2a_vs_CD14")

summary_obj <- list(
  pmcid = "PMC7441152",
  accession = "GSE146028",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  cell_counts = as.list(table(coldata$cell_type)),
  primary = res_mregukr_cd14,
  secondary_mregukr_vs_mreg = res_mregukr_mreg,
  secondary_m2a_vs_cd14 = res_m2a_cd14
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
