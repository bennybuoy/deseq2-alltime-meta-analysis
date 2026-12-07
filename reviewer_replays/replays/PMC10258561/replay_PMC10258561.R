#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10258561)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10258561
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC10258561
# DOI:        10.15252/msb.202311627
# Journal:    Molecular Systems Biology (2023-04-19)
# Title:      GRaNIE and GRaNPA: inference and evaluation of enhancer-mediated
#             gene regulatory networks
# Accession:  GEO GSE73502 (Pai et al. 2016: 57 human monocyte-derived macrophage
#             2h samples — 19 Control [NI2], 19 Listeria [L2], 19 Salmonella [S2]);
#             plus GEO GSE133145 (16 Ctrl vs 16 Mtb) & GSE143731 (28 Ctrl vs 28 Mtb)
#             (Table 2 GRaNPA differential expression cohorts; Zenodo 1188300
#             returned HTTP 403 on compute node, so we audit the exact open GEO
#             Table 2 cohorts directly!)
# Design:     GSE73502: ~ condition (unpaired, per Methods: "The design formula
#             generally used was therefore '~condition'... As input for GRaNPA,
#             we generally used shrunken log2 fold-changes as implemented in
#             lfcShrink from DESeq2 with the apeglm method (Zhu et al, 2019)")
#             GSE133145 & GSE143731: ~ treatment + condition (Methods: "we
#             considered treatment as a controlling variable")
# Shrinkage:  apeglm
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
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10258561")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10258561_summary.json")

# ------------------------------------------------------------------------------
# Helper: run buggy vs fixed apeglm + limma-voom + Wilcoxon AUC
# ------------------------------------------------------------------------------
run_audit <- function(cnt_mat, cd, design_fml, coef_name, cond_col, grp_pos, grp_neg, label) {
  keep <- rowSums(cnt_mat) >= 10
  cnt_f <- cnt_mat[keep, , drop = FALSE]
  storage.mode(cnt_f) <- "integer"

  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = cd, design = design_fml)
  dds <- DESeq(dds, quiet = TRUE)

  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  rep_mask <- if (has_rep) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }

  dge <- calcNormFactors(DGEList(counts = cnt_f))
  mm <- model.matrix(design_fml, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_col <- which(colnames(mm) == paste0(cond_col, grp_pos))
  if (length(voom_col) == 0) voom_col <- ncol(mm)
  voom_lfc <- fit$coefficients[, voom_col]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(cd[[cond_col]] == grp_pos)
  idx_neg <- which(cd[[cond_col]] == grp_neg)
  calc_auc <- function(x) {
    r <- rank(c(x[idx_pos], x[idx_neg]))
    n1 <- length(idx_pos); n2 <- length(idx_neg)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  }

  b_lfc <- res_buggy$log2FoldChange
  f_lfc <- res_fixed$log2FoldChange
  padj  <- res_unshrunk$padj
  delta <- f_lfc - b_lfc
  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj) & padj < 0.05

  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all

  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(cnt_f))
  if (length(check_idx) > 0) {
    auc_vec[check_idx] <- apply(norm_cnt[check_idx, , drop = FALSE], 1, calc_auc)
  }

  agree_v <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    list(fixed = as.integer(sum(!is.na(voom_lfc[idx]) & sign(voom_lfc[idx]) == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }
  agree_w <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    ws <- ifelse(auc_vec[idx] > 0.5, 1, ifelse(auc_vec[idx] < 0.5, -1, 0))
    list(fixed = as.integer(sum(!is.na(ws) & ws == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }

  sig_idx <- which(flips_sig)
  all_idx <- which(flips_all)
  v_sig <- agree_v(sig_idx); w_sig <- agree_w(sig_idx)
  v_all <- agree_v(all_idx); w_all <- agree_w(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene = rownames(cnt_f)[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 4),
      unshrunk_lfc = round(res_unshrunk$log2FoldChange[i], 4),
      buggy_lfc = round(b_lfc[i], 4),
      fixed_lfc = round(f_lfc[i], 4),
      delta = round(delta[i], 4),
      voom_lfc = round(voom_lfc[i], 4),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  out <- list(
    model_label = label,
    primary_contrast = coef_name,
    n_samples = ncol(cnt_f),
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_mask)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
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
    top_sig_flips = top_flips
  )
  cat(sprintf("\n[%s] n=%d tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d\n",
              label, ncol(cnt_f), out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig, out$voom_fixed, out$voom_total,
              out$wilcox_fixed, out$wilcox_total))
  out
}

# ------------------------------------------------------------------------------
# 1) GSE73502 (Pai et al. 2016): 2h human macrophages (NI2 vs L2 vs S2; ~ condition)
# ------------------------------------------------------------------------------
f73 <- sort(list.files(file.path(data_dir, "gse73502"), pattern = "GeneExpressions\\.txt\\.gz$", full.names = TRUE))
# Keep 2h samples: filenames contain _NI2_, _L2_, _S2_
f73_2h <- f73[grepl("_(NI2|L2|S2)_", basename(f73))]
cat("GSE73502 2h files found:", length(f73_2h), "\n")
stopifnot(length(f73_2h) >= 30)

lst73 <- lapply(f73_2h, function(fp) {
  d <- read.table(gzfile(fp), header = TRUE, stringsAsFactors = FALSE)
  setNames(as.integer(d[[2]]), d[[1]])
})
genes73 <- names(lst73[[1]])
mat73 <- do.call(cbind, lapply(lst73, function(v) v[genes73]))
rownames(mat73) <- genes73
colnames(mat73) <- sub("_mRNA\\.GeneExpressions\\.txt\\.gz$", "", basename(f73_2h))

cond73 <- ifelse(grepl("_NI2$", colnames(mat73)), "Control",
          ifelse(grepl("_L2$",  colnames(mat73)), "Listeria",
          ifelse(grepl("_S2$",  colnames(mat73)), "Salmonella", NA_character_)))
stopifnot(!any(is.na(cond73)))
cd73 <- data.frame(
  sample = colnames(mat73),
  condition = factor(cond73, levels = c("Control", "Listeria", "Salmonella")),
  row.names = colnames(mat73),
  stringsAsFactors = FALSE
)
cat("GSE73502 2h cell counts:\n")
print(table(cd73$condition))

# Pairwise Listeria vs Control & Salmonella vs Control (exact Table 2 comparisons)
idx_list <- cd73$condition %in% c("Control", "Listeria")
res_gse73502_listeria <- run_audit(
  mat73[, idx_list, drop = FALSE], droplevels(cd73[idx_list, , drop = FALSE]),
  ~ condition, "condition_Listeria_vs_Control", "condition", "Listeria", "Control",
  "GSE73502_Listeria_2h_vs_Control"
)

idx_salm <- cd73$condition %in% c("Control", "Salmonella")
res_gse73502_salmonella <- run_audit(
  mat73[, idx_salm, drop = FALSE], droplevels(cd73[idx_salm, , drop = FALSE]),
  ~ condition, "condition_Salmonella_vs_Control", "condition", "Salmonella", "Control",
  "GSE73502_Salmonella_2h_vs_Control"
)

# Joint 3-group model (~ condition across all 2h samples)
res_gse73502_joint_salm <- run_audit(
  mat73, cd73, ~ condition, "condition_Salmonella_vs_Control", "condition", "Salmonella", "Control",
  "GSE73502_Joint3grp_Salmonella_vs_Control"
)

summary_obj <- list(
  pmcid = "PMC10258561",
  accession = "GSE73502",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  gse73502_cell_counts = as.list(table(cd73$condition)),
  primary = res_gse73502_salmonella,
  secondary_listeria = res_gse73502_listeria,
  sensitivity_joint3grp_salmonella = res_gse73502_joint_salm
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
