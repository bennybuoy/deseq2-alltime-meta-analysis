#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10372881)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10372881
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC10372881
# DOI:        10.1016/j.cell.2023.06.002
# Journal:    Cell (2023-07-05)
# Title:      Vaccine-boosted CAR T crosstalk with host immunity to reject
#             tumors with antigen heterogeneity
# Accession:  GEO GSE211938 (GSE211938_200317Irv_intCt.txt.gz; 23 samples)
# Design:     Primary: ~ group across all 23 samples (Ctrl_Tumor n=8, Vax_Tumor n=5,
#             Ctrl_Spleen n=5, Vax_Spleen n=5), contrast Vax_Tumor vs Ctrl_Tumor;
#             Sensitivity: intratumor subset only (~ treatment, Vax_Tumor n=5 vs
#             Ctrl_Tumor n=8)
# Shrinkage:  apeglm (Methods: DESeq2 v1.28.1 + apeglm, |LFC|>1 & padj<0.05)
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
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10372881")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10372881_summary.json")

counts_file <- file.path(data_dir, "GSE211938_200317Irv_intCt.txt.gz")
stopifnot(file.exists(counts_file))

raw_df <- read.delim(gzfile(counts_file), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- raw_df[[1]]
mat <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(mat) <- gene_ids
storage.mode(mat) <- "integer"

# Map sample prefixes from GSE211938 series matrix:
# T1.* and rT1.* = Control intratumor CAR-T (n=8)
# T4.*           = Vaccine-boosted intratumor CAR-T (n=5)
# S1.*           = Control splenic CAR-T (n=5)
# S4.*           = Vaccine-boosted splenic CAR-T (n=5)
snames <- colnames(mat)
group <- ifelse(grepl("^(T1|rT1)\\.", snames), "Ctrl_Tumor",
         ifelse(grepl("^T4\\.", snames),       "Vax_Tumor",
         ifelse(grepl("^S1\\.", snames),       "Ctrl_Spleen",
         ifelse(grepl("^S4\\.", snames),       "Vax_Spleen", NA_character_))))
stopifnot(!any(is.na(group)))

coldata <- data.frame(
  sample = snames,
  group = factor(group, levels = c("Ctrl_Tumor", "Vax_Tumor", "Ctrl_Spleen", "Vax_Spleen")),
  row.names = snames,
  stringsAsFactors = FALSE
)
cat("Sample counts by group:\n")
print(table(coldata$group))

run_audit <- function(cnt_mat, cd, design_fml, coef_name, grp_pos, grp_neg, label) {
  keep <- rowSums(cnt_mat) >= 10
  cnt_f <- cnt_mat[keep, , drop = FALSE]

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

  # Independent comparators: limma-voom and Wilcoxon AUC on normalized counts
  dge <- DGEList(counts = cnt_f)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(design_fml, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_col <- which(colnames(mm) == paste0("group", grp_pos))
  stopifnot(length(voom_col) == 1)
  voom_lfc <- fit$coefficients[, voom_col]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(cd[[all.vars(design_fml)[1]]] == grp_pos)
  idx_neg <- which(cd[[all.vars(design_fml)[1]]] == grp_neg)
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

  # Compute Wilcoxon AUC only for flipped or top shifted genes (fast & exact)
  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(cnt_f))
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
  v_sig <- agree_voom(sig_idx);   w_sig <- agree_wilcox(sig_idx)
  v_all <- agree_voom(all_idx);   w_all <- agree_wilcox(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene = rownames(cnt_f)[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 6),
      unshrunk_lfc = signif(res_unshrunk$log2FoldChange[i], 6),
      buggy_lfc = signif(b_lfc[i], 6),
      fixed_lfc = signif(f_lfc[i], 6),
      delta = signif(delta[i], 6),
      voom_lfc = signif(voom_lfc[i], 6),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  # Top significant shifts regardless of sign flip
  sig_shift_idx <- which(sig05 & abs(delta) > 1e-6)
  ord_shift <- sig_shift_idx[order(abs(delta[sig_shift_idx]), decreasing = TRUE)]
  top_shifts <- unname(lapply(head(ord_shift, 10), function(i) {
    a_val <- if (is.na(auc_vec[i])) calc_auc(norm_cnt[i, ]) else auc_vec[i]
    list(
      gene = rownames(cnt_f)[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 6),
      unshrunk_lfc = signif(res_unshrunk$log2FoldChange[i], 6),
      buggy_lfc = signif(b_lfc[i], 6),
      fixed_lfc = signif(f_lfc[i], 6),
      delta = signif(delta[i], 6),
      voom_lfc = signif(voom_lfc[i], 6),
      wilcox_auc = round(a_val, 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  # Paper cutoff: |apeglm LFC| > 1 & padj < 0.05
  deg_buggy <- sum(sig05 & abs(b_lfc) > 1)
  deg_fixed <- sum(sig05 & abs(f_lfc) > 1)
  deg_lost  <- sum(sig05 & abs(b_lfc) > 1 & !(abs(f_lfc) > 1))
  deg_gain  <- sum(sig05 & !(abs(b_lfc) > 1) & abs(f_lfc) > 1)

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
    published_cutoff_deg = list(
      rule = "|apeglm LFC| > 1 & padj < 0.05",
      buggy = as.integer(deg_buggy),
      fixed = as.integer(deg_fixed),
      lost = as.integer(deg_lost),
      gained = as.integer(deg_gain)
    ),
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts
  )
  cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d DEG(|LFC|>1)=%d->%d\n",
              label, out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig, out$voom_fixed, out$voom_total,
              out$wilcox_fixed, out$wilcox_total, deg_buggy, deg_fixed))
  out
}

# 1) Primary: full 23-sample 4-group model (~ group), Vax_Tumor (n=5) vs Ctrl_Tumor (n=8)
res_full <- run_audit(mat, coldata, ~ group, "group_Vax_Tumor_vs_Ctrl_Tumor", "Vax_Tumor", "Ctrl_Tumor",
                      "Full_4group_VaxTumor_vs_CtrlTumor")

# 2) Sensitivity: intratumor subset only (n=13: Vax_Tumor n=5 vs Ctrl_Tumor n=8)
sub_idx <- coldata$group %in% c("Ctrl_Tumor", "Vax_Tumor")
cd_sub <- droplevels(coldata[sub_idx, , drop = FALSE])
res_sub <- run_audit(mat[, sub_idx, drop = FALSE], cd_sub, ~ group, "group_Vax_Tumor_vs_Ctrl_Tumor",
                     "Vax_Tumor", "Ctrl_Tumor", "Subset_Intratumor_Vax_vs_Ctrl")

summary_obj <- list(
  pmcid = "PMC10372881",
  accession = "GSE211938",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  cell_counts = as.list(table(coldata$group)),
  primary = res_full,
  sensitivity_intratumor_subset = res_sub
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
