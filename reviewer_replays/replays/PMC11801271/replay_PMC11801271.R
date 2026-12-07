#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11801271)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11801271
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
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11801271")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_output.json")

bp <- MulticoreParam(workers = 4)
sn <- readLines(file.path(data_dir, "sample_names.txt"))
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

load_tissue <- function(rds_file, smtsd_label) {
  x <- readRDS(file.path(data_dir, rds_file))
  keep <- (x$colData$gtex.sampid %in% sn) & (x$colData$gtex.smtsd == smtsd_label)
  # Deduplicate by gtex.sampid if any
  idx <- which(keep)
  idx <- idx[!duplicated(x$colData$gtex.sampid[idx])]
  mat <- x$counts[, idx, drop = FALSE]
  colnames(mat) <- x$colData$gtex.sampid[idx]
  storage.mode(mat) <- "integer"
  mat
}

t_muscle <- load_tissue("gtex_MUSCLE_g026.rds", "Muscle - Skeletal")
t_lung   <- load_tissue("gtex_LUNG_g026.rds", "Lung")
t_panc   <- load_tissue("gtex_PANCREAS_g026.rds", "Pancreas")
t_adip   <- load_tissue("gtex_ADIPOSE_TISSUE_g026.rds", "Adipose - Subcutaneous")

cat(sprintf("Loaded exact PMC11801271 GTEx samples: Muscle=%d, Lung=%d, Pancreas=%d, Adipose_Subcut=%d\n",
            ncol(t_muscle), ncol(t_lung), ncol(t_panc), ncol(t_adip)))

run_pair <- function(name1, mat1, name2, mat2) {
  cat("\n============================================================\n")
  cat(sprintf("PMC11801271 Pair: %s (n=%d) vs %s (n=%d)\n", name1, ncol(mat1), name2, ncol(mat2)))
  stopifnot(identical(rownames(mat1), rownames(mat2)))
  counts_mat <- cbind(mat1, mat2)
  tissues <- factor(c(rep(name1, ncol(mat1)), rep(name2, ncol(mat2))), levels = c(name1, name2))
  col_df <- data.frame(tissues = tissues, row.names = colnames(counts_mat))

  # Exact code from suzheng/PTR_RNA_seq analysis/src/dge_functions_data/DESeq2.func.R:
  # dds <- DESeqDataSetFromMatrix(counts_int, DataFrame(tissues), ~ tissues)
  # dds <- dds[ rowSums(counts(dds)) > 15, ]
  # dds <- DESeq(dds)
  # res <- lfcShrink(dds, coef=2, type="apeglm")
  dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = col_df, design = ~ tissues)
  dds <- dds[rowSums(counts(dds)) > 15, ]
  dds <- DESeq(dds, parallel = TRUE, BPPARAM = bp)
  rnames <- resultsNames(dds)
  coef_name <- rnames[2]
  cat("coef_name:", coef_name, "\n")

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = 2, type = "apeglm", parallel = TRUE, BPPARAM = bp)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = 2, type = "apeglm", parallel = TRUE, BPPARAM = bp)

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

  # limma-voom comparator
  dge <- DGEList(counts = counts(dds)[tested, , drop = FALSE])
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ tissues, data = col_df)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Also edgeR comparator (the paper's own robustness check in Fig Sa!)
  dge_e <- estimateDisp(dge, des)
  fit_e <- glmQLFit(dge_e, des)
  qlf <- glmQLFTest(fit_e, coef = 2)
  edger_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  edger_lfc[rownames(qlf$table)] <- qlf$table$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (coef=2 is name2 vs name1)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_case <- which(col_df$tissues == name2)
  idx_ctrl <- which(col_df$tissues == name1)

  flip_idx <- which(flips_sig)
  n_flips_sig <- length(flip_idx)

  voom_agree_fix <- NA_integer_; voom_agree_bug <- NA_integer_
  edger_agree_fix <- NA_integer_; edger_agree_bug <- NA_integer_
  wilcox_agree_fix <- NA_integer_; wilcox_agree_bug <- NA_integer_; wilcox_ties <- NA_integer_
  top_flips_df <- data.frame()

  if (n_flips_sig > 0) {
    gids <- rownames(dds)[flip_idx]
    auc_vals <- compute_auc_vec(norm_cnt[flip_idx, , drop = FALSE], idx_case, idx_ctrl)
    s_fix <- sign(res_fix$log2FoldChange[flip_idx])
    s_bug <- sign(res_bug$log2FoldChange[flip_idx])
    s_voom <- sign(voom_lfc[flip_idx])
    s_edger <- sign(edger_lfc[flip_idx])
    s_auc <- sign(auc_vals - 0.5)

    voom_agree_fix <- sum(s_voom == s_fix, na.rm = TRUE)
    voom_agree_bug <- sum(s_voom == s_bug, na.rm = TRUE)
    edger_agree_fix <- sum(s_edger == s_fix, na.rm = TRUE)
    edger_agree_bug <- sum(s_edger == s_bug, na.rm = TRUE)
    wilcox_agree_fix <- sum(s_auc == s_fix, na.rm = TRUE)
    wilcox_agree_bug <- sum(s_auc == s_bug, na.rm = TRUE)
    wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)

    raw_mat <- counts(dds)[flip_idx, , drop = FALSE]
    rep_mat <- if (has_rep) counts(dds, replaced = TRUE)[flip_idx, , drop = FALSE] else raw_mat
    max_col <- max.col(raw_mat, ties.method = "first")
    max_raw <- raw_mat[cbind(seq_len(n_flips_sig), max_col)]
    rep_at_max <- rep_mat[cbind(seq_len(n_flips_sig), max_col)]

    top_flips_df <- data.frame(
      gene_id = gids,
      symbol = unname(sym_map[gids]),
      baseMean = res_mle$baseMean[flip_idx],
      mle_lfc = res_mle$log2FoldChange[flip_idx],
      buggy_lfc = res_bug$log2FoldChange[flip_idx],
      fixed_lfc = res_fix$log2FoldChange[flip_idx],
      delta_lfc = delta[flip_idx],
      padj = res_mle$padj[flip_idx],
      voom_lfc = voom_lfc[flip_idx],
      edger_lfc = edger_lfc[flip_idx],
      wilcox_auc = auc_vals,
      max_raw_outlier = max_raw,
      replaced_val_at_max = rep_at_max,
      stringsAsFactors = FALSE
    )
    top_flips_df <- top_flips_df[order(top_flips_df$padj, -abs(top_flips_df$delta_lfc)), ]
  }

  max_abs_delta_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

  cat(sprintf("n_input=%d | n_tested=%d | n_sig05=%d | n_replaced=%d\n",
              nrow(dds), sum(tested), sum(sig05), sum(replaced_flag)))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              sum(flips_all), n_flips_sig, sum(sig_d1), max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("Comparators on %d sig05 flips: voom FIXED %d/%d | edgeR FIXED %d/%d | Wilcox FIXED %d/%d (ties %d)\n",
              n_flips_sig, voom_agree_fix, n_flips_sig, edger_agree_fix, n_flips_sig,
              wilcox_agree_fix, n_flips_sig, wilcox_ties))
  if (nrow(top_flips_df) > 0) print(head(top_flips_df, 15))

  list(
    pair = paste0(name2, "_vs_", name1),
    design = "~ tissues",
    shrinkage = "apeglm",
    coef = coef_name,
    n_group1 = ncol(mat1),
    n_group2 = ncol(mat2),
    n_replaceable_samples = ncol(mat1) + ncol(mat2),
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
    edger_agree_fixed = edger_agree_fix,
    edger_agree_buggy = edger_agree_bug,
    wilcox_agree_fixed = wilcox_agree_fix,
    wilcox_agree_buggy = wilcox_agree_bug,
    wilcox_ties = wilcox_ties,
    top_sig_flips = head(top_flips_df, 25)
  )
}

p1 <- run_pair("Muscle_Skeletal", t_muscle, "Lung", t_lung)
p2 <- run_pair("Muscle_Skeletal", t_muscle, "Pancreas", t_panc)
p3 <- run_pair("Adipose_Subcutaneous", t_adip, "Lung", t_lung)

out <- list(
  pmcid = "PMC11801271",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  note = "Replays exact suzheng/PTR_RNA_seq DESeq2.func.R pipeline (rowSums>15, ~tissues, DESeq(), lfcShrink(coef=2, type='apeglm')) on exact GTEx V8 sample_names.txt (100 vs 100 per tissue) from Recount3 G026 exon-level gene counts.",
  contrasts = list(
    Lung_vs_Muscle = p1,
    Pancreas_vs_Muscle = p2,
    Lung_vs_Adipose_Subcut = p3
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
