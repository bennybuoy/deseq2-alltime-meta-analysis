#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11970547)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11970547
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain replay
# Paper: PMC11970547 (Simon et al., Int J Cancer 2025; doi:10.1002/ijc.35310)
# Data:
#   - Author GitHub repo (adrsimon-pathology/IJC-24-2092-Repositor_H2AX-in-soft-tissue-sacoma):
#       counts_LMS_all.txt (17,960 genes x 104 TCGA LMS samples), col_LMS.csv (H2AX_status: 13 high, 91 low)
#   - GTEx v11 benign smooth muscle controls (n=30 Esophagus - Muscularis; sensitivity n=30 Uterus)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11970547")
out_json <- file.path(data_dir, "replay_PMC11970547_out.json")

calc_wilcox_auc <- function(norm_mat, idx_num, idx_den) {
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

audit_two_group <- function(cnt_mat, group_vec, num_lvl, den_lvl, label) {
  meta <- data.frame(
    group = factor(group_vec, levels = c(den_lvl, num_lvl)),
    row.names = colnames(cnt_mat)
  )
  dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = meta, design = ~ group)
  dds <- dds[rowSums(counts(dds)) >= 10, ]
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- paste0("group_", num_lvl, "_vs_", den_lvl)
  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom comparator
  dge <- DGEList(counts = counts(dds, normalized = FALSE))
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ group, data = as.data.frame(colData(dds)))
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  voom_lfc <- fit$coefficients[, 2]
  names(voom_lfc) <- rownames(dds)

  # Wilcoxon AUC on counts(dds, normalized = TRUE)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_num <- which(meta$group == num_lvl)
  idx_den <- which(meta$group == den_lvl)

  if ("replaceCounts" %in% assayNames(dds)) {
    n_rep_samples_per_gene <- rowSums(counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE))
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

  # Check published hub genes if present
  hub_genes <- c("PLK1", "TOP2A", "FOXM1", "CDC20", "NME1", "ZNF582", "ZNF100",
                 "CCR5", "HLA-DRA", "CXCL9", "LMOD1", "TPM2", "TOP1", "TBX5", "ABL1")
  hg_present <- intersect(hub_genes, rownames(dds))
  hub_check <- list()
  for (g in hg_present) {
    hub_check[[g]] <- list(
      buggy_lfc = round(as.numeric(res_bug[g, "log2FoldChange"]), 4),
      consistent_lfc = round(as.numeric(res_fix[g, "log2FoldChange"]), 4),
      padj = signif(as.numeric(res_bug[g, "padj"]), 4),
      replaced = isTRUE(replaced_flag[which(rownames(dds) == g)])
    )
  }

  # Threshold impact at paper's |LFC| >= 1.0 (GSEA) and >= 2.5 (Hub genes)
  deg1_bug <- sum(sig & abs(res_bug$log2FoldChange) >= 1.0)
  deg1_fix <- sum(sig & abs(res_fix$log2FoldChange) >= 1.0)
  deg25_bug <- sum(sig & abs(res_bug$log2FoldChange) >= 2.5)
  deg25_fix <- sum(sig & abs(res_fix$log2FoldChange) >= 2.5)

  cat(sprintf(
    "[%s] tested=%d | replaced=%d | sig=%d | flips_all=%d | flips_sig=%d | sig_delta>=1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d | DEG1(bug/fix)=%d/%d | DEG2.5=%d/%d\n",
    label, nrow(dds), sum(replaced_flag), sum(sig), sum(flips_all), sum(flips_sig),
    sum(delta_sig >= 1, na.rm = TRUE), ifelse(length(delta_sig) > 0, max(delta_sig, na.rm = TRUE), 0),
    voom_agree, length(sig_flip_idx), wilcox_agree, length(sig_flip_idx),
    deg1_bug, deg1_fix, deg25_bug, deg25_fix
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
    deg_lfc1_buggy = as.integer(deg1_bug),
    deg_lfc1_consistent = as.integer(deg1_fix),
    deg_lfc25_buggy = as.integer(deg25_bug),
    deg_lfc25_consistent = as.integer(deg25_fix),
    top_sig_flips = top_flips,
    published_hub_genes = hub_check
  )
}

# Load author GitHub TCGA LMS counts and metadata
cnt_lms <- read.table(file.path(data_dir, "repo/counts_LMS_all.txt"),
                      header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
col_lms <- read.csv(file.path(data_dir, "repo/col_LMS.csv"),
                    header = TRUE, sep = ";", row.names = 1, check.names = FALSE)
common_s <- intersect(colnames(cnt_lms), rownames(col_lms))
mat_lms <- round(as.matrix(cnt_lms[, common_s]))
storage.mode(mat_lms) <- "integer"
col_lms <- col_lms[common_s, , drop = FALSE]

high_ids <- rownames(col_lms)[col_lms$H2AX_status == 1]
low_ids  <- rownames(col_lms)[col_lms$H2AX_status == 0]
cat(sprintf("Loaded author TCGA LMS: %d genes, H2AX_high=%d, H2AX_low=%d\n", nrow(mat_lms), length(high_ids), length(low_ids)))

# Load extracted GTEx v11 benign smooth muscle controls (30 Esophagus-Muscularis + 30 Uterus)
gtex_df <- read.delim(gzfile(file.path(data_dir, "gtex_smooth_muscle_counts.tsv.gz")),
                      header = TRUE, check.names = FALSE)
gtex_meta <- read.delim(file.path(data_dir, "gtex_smooth_muscle_meta.tsv"), stringsAsFactors = FALSE)
# Deduplicate gene symbols by taking first occurrence
gtex_df <- gtex_df[!duplicated(gtex_df[[1]]), ]
rownames(gtex_df) <- gtex_df[[1]]
mat_gtex <- round(as.matrix(gtex_df[, -1]))
storage.mode(mat_gtex) <- "integer"

common_genes <- intersect(rownames(mat_lms), rownames(mat_gtex))
cat(sprintf("Matched gene symbols between author TCGA LMS and GTEx v11: %d\n", length(common_genes)))

esoph_ids  <- intersect(gtex_meta$sample[gtex_meta$tissue == "Esophagus_Muscularis"], colnames(mat_gtex))
uterus_ids <- intersect(gtex_meta$sample[gtex_meta$tissue == "Uterus"], colnames(mat_gtex))

# 1. Primary Paper Design: H2AX_high LMS (13) vs GTEx Esophagus-Muscularis smooth muscle (30)
m_he <- cbind(mat_gtex[common_genes, esoph_ids], mat_lms[common_genes, high_ids])
g_he <- c(rep("GTEx_SM", length(esoph_ids)), rep("H2AX_high", length(high_ids)))
res_he <- audit_two_group(m_he, g_he, "H2AX_high", "GTEx_SM", "H2AX_high_13_vs_GTEx_EsophMusc_30")

# 2. Primary Paper Design: H2AX_low LMS (91) vs GTEx Esophagus-Muscularis smooth muscle (30)
m_le <- cbind(mat_gtex[common_genes, esoph_ids], mat_lms[common_genes, low_ids])
g_le <- c(rep("GTEx_SM", length(esoph_ids)), rep("H2AX_low", length(low_ids)))
res_le <- audit_two_group(m_le, g_le, "H2AX_low", "GTEx_SM", "H2AX_low_91_vs_GTEx_EsophMusc_30")

# 3. Sensitivity: H2AX_high LMS (13) vs GTEx Uterus smooth muscle (30)
m_hu <- cbind(mat_gtex[common_genes, uterus_ids], mat_lms[common_genes, high_ids])
g_hu <- c(rep("GTEx_Uterus", length(uterus_ids)), rep("H2AX_high", length(high_ids)))
res_hu <- audit_two_group(m_hu, g_hu, "H2AX_high", "GTEx_Uterus", "H2AX_high_13_vs_GTEx_Uterus_30")

# 4. Direct author-repository-only contrast: H2AX_high (13) vs H2AX_low (91)
m_hl <- mat_lms[, c(low_ids, high_ids)]
g_hl <- c(rep("H2AX_low", length(low_ids)), rep("H2AX_high", length(high_ids)))
res_hl <- audit_two_group(m_hl, g_hl, "H2AX_high", "H2AX_low", "AuthorRepo_H2AX_high_13_vs_H2AX_low_91")

out <- list(
  pmcid = "PMC11970547",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    H2AX_high_13_vs_GTEx_EsophMusc_30 = res_he,
    H2AX_low_91_vs_GTEx_EsophMusc_30 = res_le,
    H2AX_high_13_vs_GTEx_Uterus_30 = res_hu,
    AuthorRepo_H2AX_high_13_vs_H2AX_low_91 = res_hl
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
