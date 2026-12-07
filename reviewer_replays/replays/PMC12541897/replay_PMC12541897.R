#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12541897)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12541897
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain replay
# Paper: PMC12541897 (Lopez-Ortiz et al., Glia 2025; doi:10.1002/glia.70078)
# Data:  NCBI GEO GSE296508 (GSE296508_counts.csv.gz [Basal] & GSE296508_counts_Jan_2023.csv.gz [LPS])

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12541897")
out_json <- file.path(data_dir, "replay_PMC12541897_out.json")

calc_wilcox_auc <- function(norm_mat, idx_num, idx_den) {
  # AUC = P(X_num > X_den) + 0.5 * P(X_num == X_den)
  # AUC > 0.5 corresponds to positive LFC (num > den)
  n1 <- length(idx_num)
  n0 <- length(idx_den)
  vapply(seq_len(nrow(norm_mat)), function(i) {
    x1 <- norm_mat[i, idx_num]
    x0 <- norm_mat[i, idx_den]
    r <- rank(c(x1, x0))
    u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
    u / (n1 * n0)
  }, numeric(1))
}

audit_contrast <- function(dds, coef_name, group_col, num_lvl, den_lvl, label) {
  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom on the same count matrix and design
  dge <- DGEList(counts = counts(dds, normalized = FALSE))
  dge <- calcNormFactors(dge)
  des <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
  v <- voom(dge, des, plot = FALSE)
  fit <- lmFit(v, des)
  fit <- eBayes(fit)
  # Match coefficient column in design matrix
  coef_idx <- which(colnames(des) == coef_name)
  if (length(coef_idx) == 0) {
    # Fallback: match num_lvl in colnames(des)
    coef_idx <- which(grepl(paste0(group_col, num_lvl, "$"), colnames(des)))
  }
  stopifnot(length(coef_idx) == 1)
  voom_lfc <- fit$coefficients[, coef_idx]
  names(voom_lfc) <- rownames(dds)

  # Wilcoxon AUC on counts(dds, normalized=TRUE)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_num <- which(as.character(colData(dds)[[group_col]]) == num_lvl)
  idx_den <- which(as.character(colData(dds)[[group_col]]) == den_lvl)

  # Per-gene replacement count (how many samples were replaced for each gene)
  if ("replaceCounts" %in% assayNames(dds)) {
    rep_mat <- counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE)
    n_rep_samples_per_gene <- rowSums(rep_mat)
  } else {
    n_rep_samples_per_gene <- rep(0L, nrow(dds))
  }

  replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
    !is.na(mcols(dds)$replace) & mcols(dds)$replace
  } else {
    rep(FALSE, nrow(dds))
  }

  valid <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig <- valid & !is.na(res_bug$padj) & res_bug$padj < 0.05
  nearmiss <- valid & !is.na(res_bug$padj) & res_bug$padj >= 0.05 & res_bug$padj < 0.10
  flips_all <- valid & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
    (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  flips_sig <- sig & flips_all
  flips_nm <- nearmiss & flips_all

  delta_all <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
  delta_sig <- delta_all[sig]

  # Compute Wilcoxon AUC for significant flipped genes (and top shifted sig genes)
  sig_flip_idx <- which(flips_sig)
  top_flips <- list()
  voom_agree <- 0L
  wilcox_agree <- 0L
  if (length(sig_flip_idx) > 0) {
    auc_sub <- calc_wilcox_auc(norm_cnt[sig_flip_idx, , drop = FALSE], idx_num, idx_den)
    v_sub <- voom_lfc[sig_flip_idx]
    fix_sign <- sign(res_fix$log2FoldChange[sig_flip_idx])
    voom_agree <- sum(sign(v_sub) == fix_sign, na.rm = TRUE)
    wilcox_agree <- sum(sign(auc_sub - 0.5) == fix_sign, na.rm = TRUE)

    df_flips <- data.frame(
      gene_id = rownames(dds)[sig_flip_idx],
      padj = as.numeric(res_bug$padj[sig_flip_idx]),
      apeglm_buggy_lfc = as.numeric(res_bug$log2FoldChange[sig_flip_idx]),
      apeglm_consistent_lfc = as.numeric(res_fix$log2FoldChange[sig_flip_idx]),
      mle_lfc = as.numeric(res_mle$log2FoldChange[sig_flip_idx]),
      abs_delta_lfc = as.numeric(delta_all[sig_flip_idx]),
      voom_lfc = as.numeric(v_sub),
      wilcoxon_auc = as.numeric(auc_sub),
      n_replaced_samples = as.integer(n_rep_samples_per_gene[sig_flip_idx]),
      stringsAsFactors = FALSE
    )
    df_flips <- df_flips[order(-df_flips$abs_delta_lfc), ]
    n_show <- min(nrow(df_flips), 15L)
    for (k in seq_len(n_show)) {
      r <- df_flips[k, ]
      top_flips[[k]] <- list(
        gene_id = r$gene_id,
        padj = signif(r$padj, 5),
        apeglm_buggy_lfc = round(r$apeglm_buggy_lfc, 6),
        apeglm_consistent_lfc = round(r$apeglm_consistent_lfc, 6),
        mle_lfc = round(r$mle_lfc, 6),
        abs_delta_lfc = round(r$abs_delta_lfc, 6),
        voom_lfc = round(r$voom_lfc, 6),
        wilcoxon_auc = round(r$wilcoxon_auc, 6),
        n_replaced_samples = r$n_replaced_samples,
        direction_label = sprintf("buggy \u274c (%+.4f) vs consistent \u2705 (%+.4f)", r$apeglm_buggy_lfc, r$apeglm_consistent_lfc)
      )
    }
  }

  # Also report top shifted significant genes (even if not flipped)
  sig_idx <- which(sig & replaced_flag)
  top_shifted <- list()
  if (length(sig_idx) > 0) {
    ord_s <- sig_idx[order(-delta_all[sig_idx])]
    n_sh <- min(length(ord_s), 10L)
    sel_s <- ord_s[seq_len(n_sh)]
    auc_sh <- calc_wilcox_auc(norm_cnt[sel_s, , drop = FALSE], idx_num, idx_den)
    for (k in seq_len(n_sh)) {
      i <- sel_s[k]
      top_shifted[[k]] <- list(
        gene_id = rownames(dds)[i],
        padj = signif(as.numeric(res_bug$padj[i]), 5),
        apeglm_buggy_lfc = round(as.numeric(res_bug$log2FoldChange[i]), 6),
        apeglm_consistent_lfc = round(as.numeric(res_fix$log2FoldChange[i]), 6),
        mle_lfc = round(as.numeric(res_mle$log2FoldChange[i]), 6),
        abs_delta_lfc = round(as.numeric(delta_all[i]), 6),
        voom_lfc = round(as.numeric(voom_lfc[i]), 6),
        wilcoxon_auc = round(as.numeric(auc_sh[k]), 6),
        n_replaced_samples = as.integer(n_rep_samples_per_gene[i]),
        sign_flipped = isTRUE(flips_sig[i])
      )
    }
  }

  cat(sprintf(
    "[%s] tested=%d | replaced=%d | sig=%d | flips_all=%d | flips_sig=%d | flips_nm=%d | sig_delta>=1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
    label, nrow(dds), sum(replaced_flag), sum(sig), sum(flips_all), sum(flips_sig), sum(flips_nm),
    sum(delta_sig >= 1, na.rm = TRUE), ifelse(length(delta_sig) > 0, max(delta_sig, na.rm = TRUE), 0),
    voom_agree, length(sig_flip_idx), wilcox_agree, length(sig_flip_idx)
  ))

  list(
    contrast = label,
    coef = coef_name,
    n_num = length(idx_num),
    n_den = length(idx_den),
    n_genes_tested = as.integer(nrow(dds)),
    n_replaced = as.integer(sum(replaced_flag)),
    n_sig_padj05 = as.integer(sum(sig)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_nearmiss_flips = as.integer(sum(flips_nm)),
    n_sig_delta_ge_1 = as.integer(sum(delta_sig >= 1, na.rm = TRUE)),
    max_abs_delta_all = round(max(c(0, delta_all[valid]), na.rm = TRUE), 6),
    max_abs_delta_sig = round(max(c(0, delta_sig), na.rm = TRUE), 6),
    limma_voom_agreement = if (length(sig_flip_idx) > 0) sprintf("%d/%d", voom_agree, length(sig_flip_idx)) else "N/A",
    wilcoxon_auc_agreement = if (length(sig_flip_idx) > 0) sprintf("%d/%d", wilcox_agree, length(sig_flip_idx)) else "N/A",
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifted
  )
}

# ==============================================================================
# 1. LPS DATASET (GSE296508_counts_Jan_2023.csv.gz)
#    33 deposited -> dropping 4 treatment-swapped WT samples (S1, S5, S17, S22)
#    yields exact Fig 4/5 cohort: n=13 WT (6M, 7F) & n=16 KO (8M, 8F)
#    Cells: WT_NS=6, WT_LPS=7, KO_NS=8, KO_LPS=8
# ==============================================================================
l_df <- read.table(gzfile(file.path(data_dir, "GSE296508_counts_Jan_2023.csv.gz")),
                   header = TRUE, check.names = FALSE)
rownames(l_df) <- make.unique(as.character(l_df[, 1]))
mat_l <- round(as.matrix(l_df[, 2:ncol(l_df)]))
storage.mode(mat_l) <- "integer"

grp_num <- as.integer(sub("^KO4339-([0-9]+)-.*$", "\\1", colnames(mat_l)))
geno_l <- ifelse(grp_num %in% c(1, 2, 5, 6), "WT", "KO")
trt_l  <- ifelse(grp_num %in% c(1, 3, 5, 7), "NS", "LPS")
sex_l  <- ifelse(grp_num <= 4, "M", "F")
cond_l <- paste0(geno_l, "_", trt_l)

meta_l <- data.frame(
  sample = colnames(mat_l),
  sex = factor(sex_l),
  genotype = factor(geno_l, levels = c("WT", "KO")),
  treatment = factor(trt_l, levels = c("NS", "LPS")),
  condition = factor(cond_l, levels = c("WT_NS", "WT_LPS", "KO_NS", "KO_LPS")),
  row.names = colnames(mat_l)
)

drop4 <- c("KO4339-1-2_S1", "KO4339-2-2_S5", "KO4339-5-2_S17", "KO4339-6-2_S22")
keep29 <- setdiff(colnames(mat_l), drop4)
mat_l29 <- mat_l[, keep29]
meta_l29 <- meta_l[keep29, ]

# Paper filter: "retaining genes with at least 15 counts in 14 or more samples"
keep_genes_l29 <- rowSums(mat_l29 >= 15) >= 14
mat_l29_f <- mat_l29[keep_genes_l29, ]

# 1A. Pooled 4-group ~ condition: KO_LPS vs KO_NS (n=8 vs n=8)
meta_ko_ref <- meta_l29
meta_ko_ref$condition <- relevel(meta_ko_ref$condition, ref = "KO_NS")
dds_l29_ko <- DESeqDataSetFromMatrix(mat_l29_f, meta_ko_ref, ~ condition)
dds_l29_ko <- DESeq(dds_l29_ko, quiet = TRUE)
res_l29_ko <- audit_contrast(dds_l29_ko, "condition_KO_LPS_vs_KO_NS", "condition", "KO_LPS", "KO_NS",
                             "LPS29_4grp_KO_LPS_vs_KO_NS")

# 1B. Pooled 4-group ~ condition: WT_LPS vs WT_NS (n=7 vs n=6)
dds_l29_wt <- DESeqDataSetFromMatrix(mat_l29_f, meta_l29, ~ condition)
dds_l29_wt <- DESeq(dds_l29_wt, quiet = TRUE)
res_l29_wt <- audit_contrast(dds_l29_wt, "condition_WT_LPS_vs_WT_NS", "condition", "WT_LPS", "WT_NS",
                             "LPS29_4grp_WT_LPS_vs_WT_NS")

# 1C. Pooled 4-group ~ condition: KO_LPS vs WT_LPS (n=8 vs n=7; Fig 5)
meta_wtlps_ref <- meta_l29
meta_wtlps_ref$condition <- relevel(meta_wtlps_ref$condition, ref = "WT_LPS")
dds_l29_kvsw <- DESeqDataSetFromMatrix(mat_l29_f, meta_wtlps_ref, ~ condition)
dds_l29_kvsw <- DESeq(dds_l29_kvsw, quiet = TRUE)
res_l29_kvsw <- audit_contrast(dds_l29_kvsw, "condition_KO_LPS_vs_WT_LPS", "condition", "KO_LPS", "WT_LPS",
                               "LPS29_4grp_KO_LPS_vs_WT_LPS")

# 1D. Sensitivity: Separate pairwise KO subset (n=16: KO_LPS=8 vs KO_NS=8, ~ treatment)
keep_ko16 <- rownames(meta_l29)[meta_l29$genotype == "KO"]
mat_ko16 <- mat_l29[, keep_ko16]
mat_ko16_f <- mat_ko16[rowSums(mat_ko16 >= 15) >= 14, ]
dds_ko16 <- DESeqDataSetFromMatrix(mat_ko16_f, meta_l29[keep_ko16, ], ~ treatment)
dds_ko16 <- DESeq(dds_ko16, quiet = TRUE)
res_ko16_pair <- audit_contrast(dds_ko16, "treatment_LPS_vs_NS", "treatment", "LPS", "NS",
                                "LPS_pairwise_KO16_LPS_vs_NS")

# ==============================================================================
# 2. BASAL DATASET (GSE296508_counts.csv.gz)
#    18 deposited -> dropping 2 extreme PC1 WT outliers (MWT_5, FWT_2)
#    yields exact Fig 1/2 cohort: n=6 WT (3M, 3F) & n=10 KO (5M, 5F)
# ==============================================================================
b_df <- read.csv(gzfile(file.path(data_dir, "GSE296508_counts.csv.gz")), check.names = FALSE)
rownames(b_df) <- make.unique(as.character(b_df[, 1]))
mat_b <- round(as.matrix(b_df[, 7:ncol(b_df)]))
storage.mode(mat_b) <- "integer"

keep_b16 <- setdiff(colnames(mat_b), c("MWT_5", "FWT_2"))
mat_b16 <- mat_b[, keep_b16]
meta_b16 <- data.frame(
  sample = keep_b16,
  sex = factor(ifelse(grepl("^F", keep_b16), "F", "M")),
  genotype = factor(ifelse(grepl("KO", keep_b16), "KO", "WT"), levels = c("WT", "KO")),
  row.names = keep_b16
)
mat_b16_f <- mat_b16[rowSums(mat_b16 >= 15) >= 14, ]
dds_b16 <- DESeqDataSetFromMatrix(mat_b16_f, meta_b16, ~ genotype)
dds_b16 <- DESeq(dds_b16, quiet = TRUE)
res_b16 <- audit_contrast(dds_b16, "genotype_KO_vs_WT", "genotype", "KO", "WT",
                          "Basal16_KO_vs_WT")

out <- list(
  pmcid = "PMC12541897",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    LPS29_4grp_KO_LPS_vs_KO_NS = res_l29_ko,
    LPS29_4grp_WT_LPS_vs_WT_NS = res_l29_wt,
    LPS29_4grp_KO_LPS_vs_WT_LPS = res_l29_kvsw,
    LPS_pairwise_KO16_LPS_vs_NS = res_ko16_pair,
    Basal16_KO_vs_WT = res_b16
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
