#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12697342)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12697342
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain replay
# Paper: PMC12697342 (Morbe et al., J Exp Med 2025; doi:10.1084/jem.20250471)
# Data:  BioStudies S-BSST2281 (11 ileal Peyer's patch scRNA-seq filtered_feature_bc_matrix
#        aggregated to donor-level raw integer pseudobulk counts in aggregate_pb.py)
# Fig 7B: TRC pseudobulk CD_inflamed (n=3, donors with >=30 TRC) vs CRC_noninflamed (n=7)
#         Design: ~ disease (Seq-batch is 100% confounded with disease: CRC=Batch 1-6, CD=Batch 7-9;
#         site is constant [ileal PP]; 1 sample per donor).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12697342")
out_json <- file.path(data_dir, "replay_PMC12697342_out.json")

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

audit_pb <- function(tsv_gz, keep_donors, label, min_row_sum = 10L) {
  df <- read.delim(gzfile(file.path(data_dir, tsv_gz)), header = TRUE, row.names = 1, check.names = FALSE)
  mat <- as.matrix(df[, keep_donors, drop = FALSE])
  storage.mode(mat) <- "integer"

  disease <- ifelse(grepl("^CD_", colnames(mat)), "CD", "CRC")
  meta <- data.frame(
    donor = colnames(mat),
    disease = factor(disease, levels = c("CRC", "CD")),
    row.names = colnames(mat)
  )

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ disease)
  dds <- dds[rowSums(counts(dds)) >= min_row_sum, ]
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "disease_CD_vs_CRC"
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
  des <- model.matrix(~ disease, data = as.data.frame(colData(dds)))
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  voom_lfc <- fit$coefficients[, 2]
  names(voom_lfc) <- rownames(dds)

  # Wilcoxon AUC on counts(dds, normalized = TRUE)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_num <- which(meta$disease == "CD")
  idx_den <- which(meta$disease == "CRC")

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

  # Top significant shifted genes (even if not flipped)
  sig_rep_idx <- which(sig & replaced_flag)
  top_shifts <- list()
  if (length(sig_rep_idx) > 0) {
    ord_s <- sig_rep_idx[order(-delta_all[sig_rep_idx])]
    n_sh <- min(length(ord_s), 10L)
    sel_s <- ord_s[seq_len(n_sh)]
    auc_sh <- calc_wilcox_auc(norm_cnt[sel_s, , drop = FALSE], idx_num, idx_den)
    for (k in seq_len(n_sh)) {
      i <- sel_s[k]
      top_shifts[[k]] <- list(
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

  # Published Fig 7B marker genes check (FAP, CXCL1, CXCL8, ACTG2, MMP1, HIF1A)
  pub_genes <- c("FAP", "CXCL1", "CXCL8", "ACTG2", "MMP1", "HIF1A", "CCL19", "CCL21", "CD24")
  pub_check <- list()
  for (g in intersect(pub_genes, rownames(dds))) {
    pub_check[[g]] <- list(
      buggy_lfc = round(as.numeric(res_bug[g, "log2FoldChange"]), 4),
      consistent_lfc = round(as.numeric(res_fix[g, "log2FoldChange"]), 4),
      padj = signif(as.numeric(res_bug[g, "padj"]), 4),
      replaced = isTRUE(replaced_flag[which(rownames(dds) == g)])
    )
  }

  # Paper threshold: padj < 0.05 & |LFC| > 0.58 (paper reports 211 DEG in Fig 7B)
  deg058_bug <- sum(sig & abs(res_bug$log2FoldChange) > 0.58)
  deg058_fix <- sum(sig & abs(res_fix$log2FoldChange) > 0.58)

  cat(sprintf(
    "[%s] n_CD=%d n_CRC=%d | tested=%d | replaced=%d | sig=%d | DEG0.58(bug/fix)=%d/%d | flips_all=%d | flips_sig=%d | flips_nm=%d | sig_delta>=1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
    label, length(idx_num), length(idx_den), nrow(dds), sum(replaced_flag), sum(sig),
    deg058_bug, deg058_fix, sum(flips_all), sum(flips_sig), sum(flips_nm),
    sum(delta_sig >= 1, na.rm = TRUE), ifelse(length(delta_sig) > 0, max(delta_sig, na.rm = TRUE), 0),
    voom_agree, length(sig_flip_idx), wilcox_agree, length(sig_flip_idx)
  ))

  list(
    contrast = label,
    coef = coef_name,
    n_CD = length(idx_num),
    n_CRC = length(idx_den),
    n_genes_tested = as.integer(nrow(dds)),
    n_replaced = as.integer(sum(replaced_flag)),
    n_sig_padj05 = as.integer(sum(sig)),
    deg_lfc058_buggy = as.integer(deg058_bug),
    deg_lfc058_consistent = as.integer(deg058_fix),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_nearmiss_flips = as.integer(sum(flips_nm)),
    n_sig_delta_ge_1 = as.integer(sum(delta_sig >= 1, na.rm = TRUE)),
    max_abs_delta_all = round(max(c(0, delta_all[valid]), na.rm = TRUE), 6),
    max_abs_delta_sig = round(max(c(0, delta_sig), na.rm = TRUE), 6),
    limma_voom_agreement = if (length(sig_flip_idx) > 0) sprintf("%d/%d", voom_agree, length(sig_flip_idx)) else "N/A",
    wilcoxon_auc_agreement = if (length(sig_flip_idx) > 0) sprintf("%d/%d", wilcox_agree, length(sig_flip_idx)) else "N/A",
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts,
    published_marker_genes = pub_check
  )
}

cell_counts <- read.delim(file.path(data_dir, "cell_counts_summary.tsv"), stringsAsFactors = FALSE)
print(cell_counts)

# Primary Fig 7B cohort: all PP donors with >= 30 TRC -> 7 CRC + 3 inflamed CD (CD_Donor_3 excluded: 15 TRC < 30)
trc_donors <- cell_counts$donor[cell_counts$n_trc >= 30]
all_11_donors <- cell_counts$donor

res_trc <- audit_pb("pb_trc_counts.tsv.gz", trc_donors, "Fig7B_TRC_CD3_vs_CRC7")
res_frc <- audit_pb("pb_frc_counts.tsv.gz", trc_donors, "Sensitivity_GALT_FRC_CD3_vs_CRC7")
res_frc11 <- audit_pb("pb_frc_counts.tsv.gz", all_11_donors, "Sensitivity_GALT_FRC_CD4_vs_CRC7")
res_fb11 <- audit_pb("pb_fb_counts.tsv.gz", all_11_donors, "Sensitivity_All_FB_CD4_vs_CRC7")

out <- list(
  pmcid = "PMC12697342",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  cell_counts_summary = cell_counts,
  contrasts = list(
    Fig7B_TRC_CD3_vs_CRC7 = res_trc,
    Sensitivity_GALT_FRC_CD3_vs_CRC7 = res_frc,
    Sensitivity_GALT_FRC_CD4_vs_CRC7 = res_frc11,
    Sensitivity_All_FB_CD4_vs_CRC7 = res_fb11
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
