#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7855995)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7855995
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 apeglm Cook's-Replacement Split-Brain Audit Replay
# Paper:   PMC7855995 | DOI: 10.1016/j.chom.2020.10.001
# Authors: Liu et al. (2021), Cell Host & Microbe 29(1): 107-120.e6
# Title:   Exploration of bacterial bottlenecks and Streptococcus pneumoniae
#          pathogenesis by CRISPRi-seq
# Data:    Published Table S7 (mmc8.xlsx -> sgrna_counts.tsv, 1,500 sgRNAs),
#          cross-checked against published Table S5 (mmc6.xlsx, 24 hpi murine
#          pneumonia vs C+Y) and Table S6 (mmc7.xlsx, IAV superinfection vs C+Y).
# Key Forensic Finding (REPLAYED_NEARMISS):
#   STAR Methods states "Whenever log2FC are visualized or reported, these are
#   shrunk with the apeglm method (Zhu et al., 2019)." However, published Table
#   S5 (24 hpi Mice 10 Dox vs 9 noDox + C+Y 3v3) and Table S6 (IAV raw lung
#   4 Dox vs 3 noDox + C+Y 3v3, exact 18/18 NA padj overlap) satisfy strict
#   ashr/Cook's-replaced invariants across 1,499/1,499 sgRNAs:
#     - sign(pub_lfc) == sign(unshrunk_lfc): 1,499/1,499 (40/40 replaced)
#     - |pub_lfc| <= |unshrunk_lfc|: 1,499/1,499
#     - all-zero sgRNA209 SE = 0.6515 (S5) / 1.084 (S6), matching unshrunk SE
#       (0.6553 / 1.102) rather than apeglm's blown-up SE (3.246 / 3.115).
#     - On the 40 replaced genes in Table S5, MAE(buggy_apeglm, pub) = 0.7654
#       vs MAE(fixed_apeglm, pub) = 0.0907 / MAE(unshrunk, pub) = 0.0655.
#   Counterfactual replay of the Methods-stated default lfcShrink(type="apeglm")
#   on Table S5 triggers 7 padj<0.05 sign flips (joint 4-cell) / 4 padj<0.05
#   sign flips (within-Mice 10v9; voom 3/4, Wilcoxon 4/4, max|Δ|_sig=5.9817).
# Fix:     dds_rep <- dds; if ("replaceCounts" %in% assayNames(dds_rep))
#            counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7855995")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC7855995_results.json")

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | edgeR %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"),
            packageVersion("limma"), packageVersion("edgeR")))

raw_df <- read.table(file.path(data_dir, "sgrna_counts.tsv"), header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE)
meta <- read.table(file.path(data_dir, "sample_meta.tsv"), header = TRUE, sep = "\t",
                   stringsAsFactors = FALSE, check.names = FALSE, quote = "")
tab_s5 <- read.table(file.path(data_dir, "table_S5.tsv"), header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE, quote = "")
tab_s6 <- read.table(file.path(data_dir, "table_S6.tsv"), header = TRUE, sep = "\t",
                     stringsAsFactors = FALSE, check.names = FALSE, quote = "")

cts_all <- as.matrix(raw_df[, -1, drop = FALSE])
storage.mode(cts_all) <- "integer"
rownames(cts_all) <- raw_df$sgRNA
norm_id <- function(x) sub("^sgRNA0*([0-9]+)$", "sgRNA\\1", x)

run_contrast <- function(cts, cd, design_formula, coef_name, mm_col, idx1, idx0, label,
                         pub_df = NULL, pub_lfc_col = NULL, pub_se_col = NULL, pub_padj_col = NULL) {
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = design_formula)
  dds <- suppressMessages(DESeq(dds))
  has_rep <- "replaceCounts" %in% assayNames(dds)
  replaced_flag <- if (has_rep) {
    rowSums(counts(dds, normalized = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }
  res_u0 <- results(dds, name = coef_name)
  res_u1 <- results(dds, name = coef_name, lfcThreshold = 1, alpha = 0.05)
  res_buggy <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  keep_v <- rowSums(cts > 0) > 0
  dge <- DGEList(counts = cts[keep_v, , drop = FALSE])
  dge <- calcNormFactors(dge)
  mm <- model.matrix(design_formula, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- rep(NA_real_, nrow(cts))
  names(voom_lfc) <- rownames(cts)
  voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, mm_col]

  norm_cts <- counts(dds, normalized = TRUE)
  wilcox_auc <- rep(NA_real_, nrow(cts))
  if (!is.null(idx1) && !is.null(idx0)) {
    n1 <- length(idx1); n0 <- length(idx0)
    sub_mat <- norm_cts[, c(idx1, idx0), drop = FALSE]
    wilcox_auc <- apply(sub_mat, 1, function(x) {
      r <- rank(x)
      (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    })
  }

  df <- data.frame(
    gene = rownames(cts),
    baseMean = res_u0$baseMean,
    unshrunk_lfc = res_u0$log2FoldChange,
    unshrunk_se = res_u0$lfcSE,
    padj = res_u0$padj,
    padj_lfc1 = res_u1$padj,
    buggy_lfc = res_buggy$log2FoldChange,
    buggy_se = res_buggy$lfcSE,
    fixed_lfc = res_fixed$log2FoldChange,
    fixed_se = res_fixed$lfcSE,
    delta_lfc = res_fixed$log2FoldChange - res_buggy$log2FoldChange,
    abs_delta = abs(res_fixed$log2FoldChange - res_buggy$log2FoldChange),
    replaced = replaced_flag,
    voom_lfc = voom_lfc,
    wilcox_auc = wilcox_auc,
    stringsAsFactors = FALSE
  )

  pub_forensics <- NULL
  if (!is.null(pub_df) && !is.null(pub_lfc_col)) {
    m_idx <- match(norm_id(df$gene), norm_id(pub_df$sgRNA))
    df$pub_lfc <- suppressWarnings(as.numeric(pub_df[[pub_lfc_col]][m_idx]))
    df$pub_se <- if (!is.null(pub_se_col)) suppressWarnings(as.numeric(pub_df[[pub_se_col]][m_idx])) else NA_real_
    df$pub_padj <- suppressWarnings(as.numeric(pub_df[[pub_padj_col]][m_idx]))
    ok <- !is.na(df$pub_lfc) & !is.na(df$buggy_lfc)
    pub_forensics <- list(
      n_matched = sum(ok),
      cor_unshrunk_vs_pub = cor(df$unshrunk_lfc[ok], df$pub_lfc[ok]),
      cor_buggy_vs_pub = cor(df$buggy_lfc[ok], df$pub_lfc[ok]),
      cor_fixed_vs_pub = cor(df$fixed_lfc[ok], df$pub_lfc[ok]),
      mae_unshrunk_all = mean(abs(df$unshrunk_lfc[ok] - df$pub_lfc[ok])),
      mae_buggy_all = mean(abs(df$buggy_lfc[ok] - df$pub_lfc[ok])),
      mae_fixed_all = mean(abs(df$fixed_lfc[ok] - df$pub_lfc[ok])),
      mae_unshrunk_replaced = if (any(ok & df$replaced)) mean(abs(df$unshrunk_lfc[ok & df$replaced] - df$pub_lfc[ok & df$replaced])) else NA_real_,
      mae_buggy_replaced = if (any(ok & df$replaced)) mean(abs(df$buggy_lfc[ok & df$replaced] - df$pub_lfc[ok & df$replaced])) else NA_real_,
      mae_fixed_replaced = if (any(ok & df$replaced)) mean(abs(df$fixed_lfc[ok & df$replaced] - df$pub_lfc[ok & df$replaced])) else NA_real_,
      sign_pub_eq_unshrunk_all = sum(sign(df$pub_lfc[ok]) == sign(df$unshrunk_lfc[ok])),
      sign_pub_eq_unshrunk_replaced = sum(sign(df$pub_lfc[ok & df$replaced]) == sign(df$unshrunk_lfc[ok & df$replaced])),
      abs_pub_le_unshrunk_all = sum(abs(df$pub_lfc[ok]) <= abs(df$unshrunk_lfc[ok]) + 0.05),
      pub_na_padj = sum(is.na(df$pub_padj)),
      replay_na_padj_lfc1 = sum(is.na(df$padj_lfc1)),
      overlap_na_padj = sum(is.na(df$pub_padj) & is.na(df$padj_lfc1))
    )
    cat(sprintf("  [FORENSICS %s] n=%d | sign(pub==unsh)=%d/%d (repl %d/%d) | MAE_repl: unsh=%.4f fix=%.4f bug=%.4f | NA_padj overlap=%d/%d\n",
                label, pub_forensics$n_matched, pub_forensics$sign_pub_eq_unshrunk_all, pub_forensics$n_matched,
                pub_forensics$sign_pub_eq_unshrunk_replaced, sum(ok & df$replaced),
                pub_forensics$mae_unshrunk_replaced, pub_forensics$mae_fixed_replaced, pub_forensics$mae_buggy_replaced,
                pub_forensics$overlap_na_padj, pub_forensics$pub_na_padj))
  }

  valid <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sign_flip <- valid & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  fl <- df[df$sign_flip & df$sig05, , drop = FALSE]
  fl <- fl[order(-fl$abs_delta), , drop = FALSE]
  voom_ok <- !is.na(fl$voom_lfc) & (fl$voom_lfc != 0)
  voom_fixed <- sum(sign(fl$voom_lfc[voom_ok]) == sign(fl$fixed_lfc[voom_ok]))
  wilc_ok <- !is.na(fl$wilcox_auc) & (fl$wilcox_auc != 0.5)
  wilc_fixed <- sum(sign(fl$wilcox_auc[wilc_ok] - 0.5) == sign(fl$fixed_lfc[wilc_ok]))
  sig_all <- df[df$sig05 & valid, , drop = FALSE]

  cat(sprintf("[%s] tested=%d sig05=%d repl=%d(sig=%d) total_flips=%d sig_flips=%d sig_delta>=1=%d max_abs_delta_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
              label, sum(!is.na(df$padj)), nrow(sig_all), sum(df$replaced), sum(df$replaced & df$sig05),
              sum(df$sign_flip), nrow(fl), sum(sig_all$abs_delta >= 1.0),
              if (nrow(sig_all) > 0) max(sig_all$abs_delta) else 0,
              voom_fixed, sum(voom_ok), wilc_fixed, sum(wilc_ok)))

  list(
    contrast = label,
    design = paste(deparse(design_formula), collapse = " "),
    coef = coef_name,
    n_samples = nrow(cd),
    n_genes_tested = sum(!is.na(df$padj)),
    n_sig_padj05 = nrow(sig_all),
    n_replaced = sum(df$replaced),
    n_replaced_sig05 = sum(df$replaced & df$sig05),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = nrow(fl),
    n_sig_delta_ge_1 = sum(sig_all$abs_delta >= 1.0),
    max_abs_delta_sig = if (nrow(sig_all) > 0) max(sig_all$abs_delta) else 0,
    voom_fixed = voom_fixed,
    voom_total = sum(voom_ok),
    wilcox_fixed = wilc_fixed,
    wilcox_total = sum(wilc_ok),
    pub_forensics = pub_forensics,
    top_sig_flips = if (nrow(fl) > 0) head(fl, 15) else list()
  )
}

cy_idx <- which(meta$group == "dox-inducible library in C+Y medium")
m24_idx <- which(meta$group == "24 hpi of murine pneumonia model" &
                 !(meta$sample_label %in% c("Mice_noDox_7", "Mice_noDox_9")))

# 1. Joint 4-cell Table S5 model (ref = Mice): Mice_plusDox (10) vs Mice_noDox (9) + CY (3v3)
idx_24_cy <- c(cy_idx, m24_idx)
cd_s5 <- data.frame(
  sample = meta$col_id[idx_24_cy],
  env = factor(ifelse(meta$group[idx_24_cy] == "dox-inducible library in C+Y medium", "CY", "Mice"), levels = c("Mice", "CY")),
  condition = factor(ifelse(grepl("plusDox|^Dox$", meta$sample_label[idx_24_cy]), "Dox", "noDox"), levels = c("noDox", "Dox")),
  row.names = meta$col_id[idx_24_cy]
)
res_s5_joint <- run_contrast(
  cts_all[, idx_24_cy, drop = FALSE], cd_s5, ~ env + condition + env:condition, "condition_Dox_vs_noDox", "conditionDox",
  which(cd_s5$env == "Mice" & cd_s5$condition == "Dox"),
  which(cd_s5$env == "Mice" & cd_s5$condition == "noDox"),
  "24hpi_pneumonia_joint4cell_Mice_Dox_vs_noDox (10v9 + CY 3v3)",
  pub_df = tab_s5, pub_lfc_col = "Mice.log2FoldChange", pub_se_col = "Mice.lfcSE", pub_padj_col = "Mice.padj"
)

# 2. Within-Mice 24 hpi pneumonia (10v9)
cd_24 <- data.frame(
  sample = meta$col_id[m24_idx],
  condition = factor(ifelse(grepl("plusDox", meta$sample_label[m24_idx]), "Dox", "noDox"), levels = c("noDox", "Dox")),
  row.names = meta$col_id[m24_idx]
)
res_s5_within <- run_contrast(
  cts_all[, m24_idx, drop = FALSE], cd_24, ~ condition, "condition_Dox_vs_noDox", "conditionDox",
  which(cd_24$condition == "Dox"), which(cd_24$condition == "noDox"),
  "24hpi_pneumonia_within_Mice_Dox_vs_noDox (10v9)",
  pub_df = tab_s5, pub_lfc_col = "Mice.log2FoldChange", pub_se_col = "Mice.lfcSE", pub_padj_col = "Mice.padj"
)

# 3. Table S6 IAV raw lung (4 Dox vs 3 noDox) + CY (3v3) — proves Table S6 used raw lung only (18/18 NA padj overlap, max_cell_n=4 < 7)
iav_raw <- which(meta$group == "Lung raw tissue of influenza A virus superinfection model")
idx_s6 <- c(cy_idx, iav_raw)
cd_s6 <- data.frame(
  sample = meta$col_id[idx_s6],
  env = factor(ifelse(meta$group[idx_s6] == "dox-inducible library in C+Y medium", "CY", "IAV"), levels = c("IAV", "CY")),
  condition = factor(ifelse(grepl("Mice_Dox|^Dox$", meta$sample_label[idx_s6]), "Dox", "noDox"), levels = c("noDox", "Dox")),
  row.names = meta$col_id[idx_s6]
)
res_s6_raw <- run_contrast(
  cts_all[, idx_s6, drop = FALSE], cd_s6, ~ env + condition + env:condition, "condition_Dox_vs_noDox", "conditionDox",
  which(cd_s6$env == "IAV" & cd_s6$condition == "Dox"),
  which(cd_s6$env == "IAV" & cd_s6$condition == "noDox"),
  "IAV_superinfection_raw_joint4cell (4v3 + CY 3v3)",
  pub_df = tab_s6, pub_lfc_col = "IAVcoinfection.log2FoldChange", pub_se_col = "IAVcoinfection.lfcSE", pub_padj_col = "IAVcoinfection.padj"
)

out <- list(
  pmcid = "PMC7855995",
  doi = "10.1016/j.chom.2020.10.001",
  accession = "Table S7 (mmc8.xlsx) / PRJNA611488",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  contrasts = list(
    s5_joint4cell_mice = res_s5_joint,
    s5_within_mice = res_s5_within,
    s6_raw_joint4cell_iav = res_s6_raw
  )
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("Wrote %s\n", out_json))
