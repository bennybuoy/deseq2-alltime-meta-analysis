#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11975945)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11975945
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

datadir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11975945")

compute_wilcoxon_auc <- function(norm_mat, grp_vec, pos_level, neg_level) {
  pos_idx <- which(grp_vec == pos_level)
  neg_idx <- which(grp_vec == neg_level)
  n1 <- length(pos_idx)
  n0 <- length(neg_idx)
  apply(norm_mat, 1, function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

run_contrast_audit <- function(counts_mat, coldata, design_formula, contrast_vec,
                               coef_name, group_col, pos_level, neg_level,
                               lfc_cutoff = log2(1.5), label = "contrast") {
  cat("\n============================================================\n")
  cat("CONTRAST:", label, "\n")
  cat("============================================================\n")

  # Keep genes with > 0 counts in this subset
  keep <- rowSums(counts_mat) > 0
  counts_sub <- counts_mat[keep, , drop = FALSE]
  cat(sprintf("Samples: %d | Genes with counts > 0: %d / %d\n", ncol(counts_sub), nrow(counts_sub), nrow(counts_mat)))

  dds <- DESeqDataSetFromMatrix(countData = counts_sub, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  n_replaceable <- sum(colData(dds)$replaceable, na.rm = TRUE)
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replace_flag <- sum(replaced_flag)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  actually_modified <- rowSums(raw_c != rep_c) > 0
  n_actually_modified <- sum(actually_modified)
  cat(sprintf("Replaceable samples: %d / %d | mcols$replace TRUE: %d | Counts actually modified: %d / %d\n",
              n_replaceable, ncol(dds), n_replace_flag, n_actually_modified, nrow(dds)))

  res <- results(dds, contrast = contrast_vec, alpha = 0.05)
  cat("Shrinking coef:", coef_name, "(type='apeglm')\n")

  # Buggy default lfcShrink
  sh_bug <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # Fixed replacement-consistent lfcShrink
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  sh_fix <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # limma-voom ground truth with identical design matrix
  mm <- model.matrix(design_formula, data = coldata)
  dge <- DGEList(counts = raw_c)
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- lmFit(v, mm)
  fit <- eBayes(fit)
  voom_col <- which(colnames(mm) == paste0(group_col, pos_level))
  if (length(voom_col) == 0) voom_col <- ncol(mm)
  voom_lfc <- fit$coefficients[, voom_col]

  # Wilcoxon AUC ground truth on counts(dds, normalized=TRUE)
  norm_c <- counts(dds, normalized = TRUE)
  auc_vec <- compute_wilcoxon_auc(norm_c, as.character(coldata[[group_col]]), pos_level, neg_level)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res$baseMean,
    mle_lfc = res$log2FoldChange,
    pvalue = res$pvalue,
    padj = res$padj,
    replace_flag = replaced_flag,
    count_modified = actually_modified,
    lfc_bug = sh_bug$log2FoldChange,
    lfcSE_bug = sh_bug$lfcSE,
    lfc_fix = sh_fix$log2FoldChange,
    lfcSE_fix = sh_fix$lfcSE,
    delta = sh_bug$log2FoldChange - sh_fix$log2FoldChange,
    abs_delta = abs(sh_bug$log2FoldChange - sh_fix$log2FoldChange),
    voom_lfc = voom_lfc[rownames(dds)],
    wilcoxon_auc = auc_vec[rownames(dds)],
    stringsAsFactors = FALSE
  )

  valid <- is.finite(df$lfc_bug) & is.finite(df$lfc_fix)
  sig <- valid & !is.na(df$padj) & df$padj < 0.05
  flip_all <- valid & (sign(df$lfc_bug) != sign(df$lfc_fix)) & (df$lfc_bug != 0) & (df$lfc_fix != 0)
  flip_sig <- sig & flip_all

  deg_bug <- sig & abs(df$lfc_bug) >= lfc_cutoff
  deg_fix <- sig & abs(df$lfc_fix) >= lfc_cutoff
  deg_fp <- sum(deg_bug & !deg_fix)
  deg_fn <- sum(!deg_bug & deg_fix)

  sig_flips_df <- df[flip_sig, , drop = FALSE]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
  all_flips_df <- df[flip_all, , drop = FALSE]
  all_flips_df <- all_flips_df[order(-all_flips_df$abs_delta), , drop = FALSE]

  voom_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$voom_lfc) == sign(sig_flips_df$lfc_fix)) else 0L
  auc_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$wilcoxon_auc - 0.5) == sign(sig_flips_df$lfc_fix)) else 0L
  voom_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$voom_lfc) == sign(all_flips_df$lfc_fix)) else 0L
  auc_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$wilcoxon_auc - 0.5) == sign(all_flips_df$lfc_fix)) else 0L

  n_sig_delta_ge_1 <- sum(sig & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (sum(sig) > 0) max(df$abs_delta[sig]) else 0
  max_abs_delta_all <- if (sum(valid) > 0) max(df$abs_delta[valid]) else 0

  cat(sprintf("Total sign flips: %d | Sig (padj<0.05) sign flips: %d | Sig |delta|>=1: %d\n",
              sum(flip_all), sum(flip_sig), n_sig_delta_ge_1))
  cat(sprintf("max|delta| (sig): %.4f | max|delta| (all): %.4f | DEGs (padj<0.05, FC>=1.5): bug=%d fix=%d (FP=%d FN=%d)\n",
              max_abs_delta_sig, max_abs_delta_all, sum(deg_bug), sum(deg_fix), deg_fp, deg_fn))
  cat("Top DEGs (bug, padj<0.05 & FC>=1.5):", paste(head(df$gene[order(df$padj)][df$gene[order(df$padj)] %in% df$gene[deg_bug]], 15), collapse=", "), "\n")

  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("SIG FLIPS ground truth: limma-voom=%d/%d (%.1f%%) | Wilcoxon AUC=%d/%d (%.1f%%)\n",
                voom_agree_sig, nrow(sig_flips_df), 100 * voom_agree_sig / nrow(sig_flips_df),
                auc_agree_sig, nrow(sig_flips_df), 100 * auc_agree_sig / nrow(sig_flips_df)))
    for (i in seq_len(min(25, nrow(sig_flips_df)))) {
      r <- sig_flips_df[i, ]
      cat(sprintf("  FLIP %-15s padj=%.3e | bug=%+.4f -> fix=%+.4f | |d|=%.4f | voom=%+.3f | AUC=%.3f\n",
                  r$gene, r$padj, r$lfc_bug, r$lfc_fix, r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }

  # Also print top sig modified genes even if not flipped
  sig_mod <- df[sig & df$count_modified, , drop = FALSE]
  sig_mod <- sig_mod[order(-sig_mod$abs_delta), , drop = FALSE]
  if (nrow(sig_mod) > 0) {
    cat(sprintf("Sig modified genes (%d total), top 10 by |delta|:\n", nrow(sig_mod)))
    for (i in seq_len(min(10, nrow(sig_mod)))) {
      r <- sig_mod[i, ]
      cat(sprintf("  MOD  %-15s padj=%.3e | bug=%+.4f -> fix=%+.4f | |d|=%.4f | voom=%+.3f | AUC=%.3f\n",
                  r$gene, r$padj, r$lfc_bug, r$lfc_fix, r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }

  list(
    contrast = label,
    design = paste(deparse(design_formula), collapse = ""),
    n_samples = ncol(dds),
    n_replaceable = as.integer(n_replaceable),
    n_genes_tested = nrow(dds),
    n_replaced_mcols_flag = as.integer(n_replace_flag),
    n_replaced = as.integer(n_actually_modified),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    deg_cutoff_rule = "padj < 0.05 & FC >= 1.5 (|LFC| >= 0.58496)",
    deg_bug_count = as.integer(sum(deg_bug)),
    deg_fix_count = as.integer(sum(deg_fix)),
    deg_fp = as.integer(deg_fp),
    deg_fn = as.integer(deg_fn),
    voom_agree_sig_flips = as.integer(voom_agree_sig),
    wilcoxon_auc_agree_sig_flips = as.integer(auc_agree_sig),
    voom_agree_all_flips = as.integer(voom_agree_all),
    wilcoxon_auc_agree_all_flips = as.integer(auc_agree_all),
    sig_flip_genes = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 30) else list(),
    all_flip_genes = if (nrow(all_flips_df) > 0) head(all_flips_df, 20) else list(),
    top_sig_modified = if (nrow(sig_mod) > 0) head(sig_mod, 20) else list()
  )
}

# Load counts & metadata
cnt_df <- read.table(gzfile(file.path(datadir, "counts_72.tsv.gz")), header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
genes <- make.unique(cnt_df$gene)
mat72 <- as.matrix(cnt_df[, -1]); rownames(mat72) <- genes; storage.mode(mat72) <- "integer"

meta_all <- read.table(file.path(datadir, "metadata_78.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
meta72 <- meta_all[meta_all$gsm %in% colnames(mat72), ]
rownames(meta72) <- meta72$gsm
meta72 <- meta72[colnames(mat72), ]
meta72$sex <- factor(meta72$sex, levels = c("F", "M"))
meta72$pop_eth <- factor(meta72$pop_eth, levels = c("White_NonLatino", "Black_NonLatino", "WhiteOrOther_Latino"))
meta72$causality <- factor(meta72$causality, levels = c("Low", "High"))

# 1. Causality: High (n=55) vs Low (n=17), N=72
res_caus <- run_contrast_audit(
  mat72, meta72, ~ sex + pop_eth + causality,
  c("causality", "High", "Low"), "causality_High_vs_Low",
  "causality", "High", "Low", label = "IDILI_Causality_High_vs_Low_N72"
)

# Check specific paper-reported DEGs (CFD, SQLE, INKA1)
cat("Published causality DEGs check:\n")
# 2. Severity: High (n=13) vs Low (n=39), N=52
idx_sev <- which(meta72$causality == "High" & !(toupper(as.character(meta72$excl_sev)) == "TRUE"))
meta52 <- droplevels(meta72[idx_sev, ])
meta52$severity_bin <- factor(meta52$severity_bin, levels = c("Low", "High"))
mat52 <- mat72[, rownames(meta52)]

res_sev <- run_contrast_audit(
  mat52, meta52, ~ sex + pop_eth + severity_bin,
  c("severity_bin", "High", "Low"), "severity_bin_High_vs_Low",
  "severity_bin", "High", "Low", label = "IDILI_Severity_High_vs_Low_N52"
)

# 3. IDILI (n=55) vs AIH (n=5), N=60
idx_aih <- which(meta72$causality == "High" | (toupper(as.character(meta72$aih)) == "TRUE"))
meta60 <- droplevels(meta72[idx_aih, ])
meta60$group <- factor(ifelse(meta60$causality == "High", "IDILI", "AIH"), levels = c("AIH", "IDILI"))
mat60 <- mat72[, rownames(meta60)]

res_aih <- run_contrast_audit(
  mat60, meta60, ~ sex + pop_eth + group,
  c("group", "IDILI", "AIH"), "group_IDILI_vs_AIH",
  "group", "IDILI", "AIH", label = "IDILI_vs_AIH_N60"
)

out_json <- file.path(datadir, "replay_PMC11975945_out.json")
write_json(list(
  pmcid = "PMC11975945",
  contrasts = list(
    Causality_High_vs_Low = res_caus,
    Severity_High_vs_Low = res_sev,
    IDILI_vs_AIH = res_aih
  )
), out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nSaved:", out_json, "\n")
