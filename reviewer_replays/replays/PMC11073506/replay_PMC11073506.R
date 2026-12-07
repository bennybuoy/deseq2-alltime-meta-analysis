#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11073506)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11073506
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11073506", "recount3_g026")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11073506", "replay_output.json")

bp <- MulticoreParam(workers = 4)
row_info <- readRDS(file.path(data_dir, "gencode_v26_rowData.rds"))
sym_map <- setNames(row_info$gene_name, row_info$gene_id)

compute_auc_vec <- function(mat, idx_case, idx_ctrl) {
  n1 <- length(idx_case); n0 <- length(idx_ctrl)
  out <- numeric(nrow(mat))
  for (i in seq_len(nrow(mat))) {
    v <- c(mat[i, idx_case], mat[i, idx_ctrl])
    r <- rank(v)
    out[i] <- (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }
  out
}

run_cancer <- function(label, tcga_rds, gtex_rds, pub_csv, filter_fn, lfc_sig_thresh = 1.5) {
  cat("\n============================================================\n")
  cat("PMC11073506 Audit:", label, "\n")
  tcga <- readRDS(file.path(data_dir, tcga_rds))
  gtex <- readRDS(file.path(data_dir, gtex_rds))

  stopifnot(identical(rownames(tcga$counts), rownames(gtex$counts)))
  tcga_counts <- tcga$counts
  gtex_counts <- gtex$counts
  colnames(tcga_counts) <- tcga$colData$external_id
  colnames(gtex_counts) <- gtex$colData$external_id

  tcga_meta <- data.frame(
    nam = tcga$colData$external_id,
    database = "TCGA",
    status = as.character(tcga$colData$tcga.cgc_sample_sample_type),
    hist_other = if ("tcga.cgc_case_other_histological_diagnosis" %in% colnames(tcga$colData))
      as.character(tcga$colData$tcga.cgc_case_other_histological_diagnosis) else NA_character_,
    stringsAsFactors = FALSE
  )
  rownames(tcga_meta) <- tcga_meta$nam

  gtex_meta <- data.frame(
    nam = gtex$colData$external_id,
    database = "GTEx",
    status = "Solid Tissue Normal",
    hist_other = NA_character_,
    stringsAsFactors = FALSE
  )
  rownames(gtex_meta) <- gtex_meta$nam

  all_meta <- rbind(tcga_meta, gtex_meta)
  counts_all <- cbind(tcga_counts, gtex_counts)
  stopifnot(identical(rownames(all_meta), colnames(counts_all)))

  keep_s <- filter_fn(all_meta)
  all_meta <- all_meta[keep_s, , drop = FALSE]
  counts_all <- counts_all[, keep_s, drop = FALSE]
  storage.mode(counts_all) <- "integer"

  all_meta$database <- factor(all_meta$database, levels = c("GTEx", "TCGA"))
  all_meta$status <- factor(all_meta$status, levels = c("Solid Tissue Normal", "Primary Tumor"))

  cat("Cell counts (database x status):\n")
  cell_tab <- table(all_meta$database, all_meta$status)
  print(cell_tab)
  n_replaceable <- sum(cell_tab[cell_tab >= 7])

  # Exact paper call from functions_cancer_signature_reversion_JLF.R:
  # design = ~ database + status, no pre-filtering, default DESeq2, lfcShrink(coef=3, type="apeglm")
  dds <- DESeqDataSetFromMatrix(countData = counts_all, colData = all_meta, design = ~ database + status)
  dds <- DESeq(dds, parallel = TRUE, BPPARAM = bp)
  rnames <- resultsNames(dds)
  cat("resultsNames:", paste(rnames, collapse = ", "), "\n")
  coef_name <- "status_Primary.Tumor_vs_Solid.Tissue.Normal"
  stopifnot(coef_name %in% rnames)

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bp)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bp)

  replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
    !is.na(mcols(dds)$replace) & mcols(dds)$replace
  } else {
    rep(FALSE, nrow(dds))
  }

  tested <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig05 <- tested & (res_mle$padj < 0.05)

  delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
  flips_all <- tested & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  flips_sig <- sig05 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  sig_d1 <- sig05 & (abs(delta) >= 1)

  # limma-voom comparator on exact same ~ database + status design
  dge <- DGEList(counts = counts_all[tested, , drop = FALSE])
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ database + status, data = all_meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "statusPrimary Tumor", number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (overall Tumor vs Normal, and TCGA-only Tumor vs Normal)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_case <- which(all_meta$status == "Primary Tumor")
  idx_ctrl <- which(all_meta$status == "Solid Tissue Normal")
  idx_tcga_ctrl <- which(all_meta$database == "TCGA" & all_meta$status == "Solid Tissue Normal")

  flip_idx <- which(flips_sig)
  n_flips_sig <- length(flip_idx)

  voom_agree_fix <- NA_integer_; voom_agree_bug <- NA_integer_
  wilcox_agree_fix <- NA_integer_; wilcox_agree_bug <- NA_integer_; wilcox_ties <- NA_integer_
  wilcox_tcga_agree_fix <- NA_integer_; wilcox_tcga_agree_bug <- NA_integer_
  top_flips_df <- data.frame()

  # Load published DESeq2 CSV from repo
  pub_df <- read.csv(file.path(data_dir, pub_csv), row.names = 1, check.names = FALSE)
  common_ids <- intersect(rownames(dds), rownames(pub_df))
  pub_lfc_vec <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  pub_padj_vec <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  pub_lfc_vec[common_ids] <- pub_df[common_ids, "log2FoldChange"]
  pub_padj_vec[common_ids] <- pub_df[common_ids, "padj"]

  ok_pub <- tested & !is.na(pub_lfc_vec)
  r_pub_bug_all <- suppressWarnings(cor(pub_lfc_vec[ok_pub], res_bug$log2FoldChange[ok_pub]))
  r_pub_fix_all <- suppressWarnings(cor(pub_lfc_vec[ok_pub], res_fix$log2FoldChange[ok_pub]))
  r_pub_mle_all <- suppressWarnings(cor(pub_lfc_vec[ok_pub], res_mle$log2FoldChange[ok_pub]))
  rep_pub <- ok_pub & replaced_flag
  r_pub_bug_rep <- suppressWarnings(cor(pub_lfc_vec[rep_pub], res_bug$log2FoldChange[rep_pub]))
  r_pub_fix_rep <- suppressWarnings(cor(pub_lfc_vec[rep_pub], res_fix$log2FoldChange[rep_pub]))
  med_abs_diff_pub_bug_rep <- median(abs(pub_lfc_vec[rep_pub] - res_bug$log2FoldChange[rep_pub]), na.rm = TRUE)
  med_abs_diff_pub_fix_rep <- median(abs(pub_lfc_vec[rep_pub] - res_fix$log2FoldChange[rep_pub]), na.rm = TRUE)

  pub_match_bug_sign <- NA_integer_
  pub_match_fix_sign <- NA_integer_
  pub_flips_in_sig_thresh <- NA_integer_

  if (n_flips_sig > 0) {
    gids <- rownames(dds)[flip_idx]
    auc_all <- compute_auc_vec(norm_cnt[flip_idx, , drop = FALSE], idx_case, idx_ctrl)
    auc_tcga <- compute_auc_vec(norm_cnt[flip_idx, , drop = FALSE], idx_case, idx_tcga_ctrl)
    s_fix <- sign(res_fix$log2FoldChange[flip_idx])
    s_bug <- sign(res_bug$log2FoldChange[flip_idx])
    s_voom <- sign(voom_lfc[flip_idx])
    s_auc <- sign(auc_all - 0.5)
    s_auc_tcga <- sign(auc_tcga - 0.5)

    voom_agree_fix <- sum(s_voom == s_fix, na.rm = TRUE)
    voom_agree_bug <- sum(s_voom == s_bug, na.rm = TRUE)
    wilcox_agree_fix <- sum(s_auc == s_fix, na.rm = TRUE)
    wilcox_agree_bug <- sum(s_auc == s_bug, na.rm = TRUE)
    wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)
    wilcox_tcga_agree_fix <- sum(s_auc_tcga == s_fix, na.rm = TRUE)
    wilcox_tcga_agree_bug <- sum(s_auc_tcga == s_bug, na.rm = TRUE)

    pub_s <- sign(pub_lfc_vec[flip_idx])
    pub_match_bug_sign <- sum(pub_s == s_bug, na.rm = TRUE)
    pub_match_fix_sign <- sum(pub_s == s_fix, na.rm = TRUE)
    pub_flips_in_sig_thresh <- sum(!is.na(pub_lfc_vec[flip_idx]) & !is.na(pub_padj_vec[flip_idx]) &
                                   pub_padj_vec[flip_idx] < 0.05 & abs(pub_lfc_vec[flip_idx]) > lfc_sig_thresh)

    raw_mat <- counts_all[flip_idx, , drop = FALSE]
    rep_mat <- if (has_rep) counts(dds, replaced = TRUE)[flip_idx, , drop = FALSE] else raw_mat
    max_col <- max.col(raw_mat, ties.method = "first")
    max_raw <- raw_mat[cbind(seq_len(n_flips_sig), max_col)]
    rep_at_max <- rep_mat[cbind(seq_len(n_flips_sig), max_col)]

    top_flips_df <- data.frame(
      gene_id = gids,
      symbol = unname(sym_map[gids]),
      baseMean = res_mle$baseMean[flip_idx],
      pub_lfc = pub_lfc_vec[flip_idx],
      pub_padj = pub_padj_vec[flip_idx],
      mle_lfc = res_mle$log2FoldChange[flip_idx],
      buggy_lfc = res_bug$log2FoldChange[flip_idx],
      fixed_lfc = res_fix$log2FoldChange[flip_idx],
      delta_lfc = delta[flip_idx],
      padj = res_mle$padj[flip_idx],
      voom_lfc = voom_lfc[flip_idx],
      wilcox_auc_all = auc_all,
      wilcox_auc_tcga = auc_tcga,
      max_raw_outlier = max_raw,
      replaced_val_at_max = rep_at_max,
      stringsAsFactors = FALSE
    )
    top_flips_df <- top_flips_df[order(top_flips_df$padj, -abs(top_flips_df$delta_lfc)), ]
  }

  max_abs_delta_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

  cat(sprintf("n_input=%d | n_tested=%d | n_sig05=%d | replaceable=%d/%d | n_replaced=%d\n",
              nrow(dds), sum(tested), sum(sig05), n_replaceable, ncol(dds), sum(replaced_flag)))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              sum(flips_all), n_flips_sig, sum(sig_d1), max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("Comparators on %d sig05 flips: voom FIXED %d/%d (bug %d) | Wilcox(all) FIXED %d/%d (bug %d) | Wilcox(TCGA) FIXED %d/%d\n",
              n_flips_sig, voom_agree_fix, n_flips_sig, voom_agree_bug,
              wilcox_agree_fix, n_flips_sig, wilcox_agree_bug, wilcox_tcga_agree_fix, n_flips_sig))
  cat(sprintf("Published CSV match (%s): r_all(bug=%.6f, fix=%.6f) | r_replaced(bug=%.6f, fix=%.6f) | med|diff|_rep(bug=%.6f, fix=%.6f) | pub_sig_flips_match_BUGGY=%d/%d | in_pub_sig(|LFC|>%.1f)=%d\n",
              pub_csv, r_pub_bug_all, r_pub_fix_all, r_pub_bug_rep, r_pub_fix_rep,
              med_abs_diff_pub_bug_rep, med_abs_diff_pub_fix_rep,
              pub_match_bug_sign, n_flips_sig, lfc_sig_thresh, pub_flips_in_sig_thresh))
  if (nrow(top_flips_df) > 0) {
    print(head(top_flips_df, 20))
  }

  list(
    label = label,
    design = "~ database + status",
    shrinkage = "apeglm",
    coef = coef_name,
    n_samples = ncol(dds),
    n_replaceable_samples = n_replaceable,
    cell_counts = as.data.frame(cell_tab),
    n_input = nrow(dds),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced = sum(replaced_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = n_flips_sig,
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_fixed = voom_agree_fix,
    voom_agree_buggy = voom_agree_bug,
    wilcox_agree_fixed = wilcox_agree_fix,
    wilcox_agree_buggy = wilcox_agree_bug,
    wilcox_ties = wilcox_ties,
    wilcox_tcga_agree_fixed = wilcox_tcga_agree_fix,
    wilcox_tcga_agree_buggy = wilcox_tcga_agree_bug,
    published_csv = pub_csv,
    published_match = list(
      r_pub_vs_buggy_all = r_pub_bug_all,
      r_pub_vs_fixed_all = r_pub_fix_all,
      r_pub_vs_mle_all = r_pub_mle_all,
      r_pub_vs_buggy_replaced = r_pub_bug_rep,
      r_pub_vs_fixed_replaced = r_pub_fix_rep,
      med_abs_diff_pub_vs_buggy_replaced = med_abs_diff_pub_bug_rep,
      med_abs_diff_pub_vs_fixed_replaced = med_abs_diff_pub_fix_rep,
      pub_sig_flips_match_buggy_sign = pub_match_bug_sign,
      pub_sig_flips_match_fixed_sign = pub_match_fix_sign,
      pub_flips_exceeding_sig_thresh = pub_flips_in_sig_thresh,
      lfc_sig_thresh = lfc_sig_thresh
    ),
    top_sig_flips = head(top_flips_df, 30)
  )
}

res_lihc <- run_cancer(
  label = "LIHC_TCGA_vs_TCGA_GTEx",
  tcga_rds = "tcga_LIHC_g026.rds",
  gtex_rds = "gtex_LIVER_g026.rds",
  pub_csv = "220929_deseq2_lihc_normal_gtx_res.csv",
  filter_fn = function(m) {
    (m$nam != "GTEX-WK11-1326-SM-4OOSI.1") & (m$status != "Recurrent Tumor")
  },
  lfc_sig_thresh = 2.0
)

res_paad <- run_cancer(
  label = "PAAD_TCGA_vs_TCGA_GTEx",
  tcga_rds = "tcga_PAAD_g026.rds",
  gtex_rds = "gtex_PANCREAS_g026.rds",
  pub_csv = "Deseq2_paad_normal_gtx_res.csv",
  filter_fn = function(m) {
    !grepl("NEUROENDOCRINE", ifelse(is.na(m$hist_other), "", m$hist_other), ignore.case = TRUE) &
      (m$status != "Metastatic")
  },
  lfc_sig_thresh = 1.5
)

out <- list(
  pmcid = "PMC11073506",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    LIHC = res_lihc,
    PAAD = res_paad
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
