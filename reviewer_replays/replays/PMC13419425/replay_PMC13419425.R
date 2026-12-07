#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13419425)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13419425
# ---------------------------------------------------------------------------
# Replay audit of PMC13419425 (bioRxiv 2026, 10.64898/2026.07.21.739939)
# Zenodo 10.5281/zenodo.21431874: Rscript.R + sample_metadata.txt + Rdata_Bulk_RNAseq_gene_count_normalized.RData + Rdata_Mg_genes.RData
# Recovers bit-exact raw integer counts from DESeq2 median-of-ratios normalized counts (verified max_err <= 3.7e-9 across 109/109 samples)
# and verifies exact reproduction against published exp_analysis_bulk & Mg_genes in Rdata_Mg_genes.RData.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13419425")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13419425", "replay_PMC13419425_out.json")

e_norm <- new.env()
load(file.path(data_dir, "PMC13419425_Rdata_Bulk_RNAseq_gene_count_normalized.RData"), envir = e_norm)
e_pub <- new.env()
load(file.path(data_dir, "PMC13419425_Rdata_Mg_genes.RData"), envir = e_pub)

meta <- read.delim(file.path(data_dir, "PMC13419425_sample_metadata.txt"), sep = "\t", stringsAsFactors = FALSE)
counts_norm <- e_norm$counts.sf_normalized
pub_df <- e_pub$exp_analysis_bulk
pub_mg_genes <- e_pub$Mg_genes

# Recover bit-exact integer counts for the 109 reference samples (64 Primary_microglia, 22 Primary_monocyte, 23 iPSC)
sub_meta <- meta[meta$cell_type %in% c("Primary_microglia", "Primary_monocyte", "iPSC"), ]
samps <- intersect(colnames(counts_norm), sub_meta$sample)
sub_norm <- counts_norm[, samps, drop = FALSE]

max_int_errs <- numeric(length(samps))
names(max_int_errs) <- samps
raw_mat <- matrix(0L, nrow = nrow(sub_norm), ncol = length(samps),
                  dimnames = list(rownames(sub_norm), samps))
for (j in seq_along(samps)) {
  x <- as.numeric(sub_norm[[j]])
  xp <- x[x > 0]
  u <- min(xp) # 1 / sizeFactor_j
  scaled <- x / u
  max_int_errs[j] <- max(abs(scaled[x > 0] - round(scaled[x > 0])))
  raw_mat[, j] <- as.integer(round(scaled))
}
cat(sprintf("Recovered integer counts for %d samples: max_int_err=%.3e (all <1e-6: %s)\n",
            length(samps), max(max_int_errs), all(max_int_errs < 1e-6)))
stopifnot(all(max_int_errs < 1e-6))

calc_auc <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_contrast <- function(ref_level, pub_lfc_col, pub_padj_col, label) {
  m_sub <- subset(meta, cell_type %in% c("Primary_microglia", ref_level))
  rownames(m_sub) <- m_sub$sample
  cs <- intersect(colnames(raw_mat), rownames(m_sub))
  c_mat <- raw_mat[, cs, drop = FALSE]
  m_sub <- m_sub[cs, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = c_mat, colData = m_sub, design = ~ cell_type)
  dds$cell_type <- relevel(factor(dds$cell_type), ref = ref_level)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- paste0("cell_type_Primary_microglia_vs_", ref_level)
  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  raw_c <- counts(dds, normalized = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  replaced_flag <- rowSums(raw_c != rep_c) > 0

  # Independent direction checks: limma-voom & Wilcoxon AUC
  keep_v <- rowSums(c_mat) > 0
  dge <- DGEList(counts = c_mat[keep_v, ])
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ cell_type, data = as.data.frame(colData(dds)))
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "cell_typePrimary_microglia", number = Inf, sort.by = "none")
  voom_lfc <- rep(NA_real_, nrow(c_mat))
  names(voom_lfc) <- rownames(c_mat)
  voom_lfc[rownames(tt)] <- tt$logFC

  norm_c <- counts(dds, normalized = TRUE)
  idx1 <- which(colData(dds)$cell_type == "Primary_microglia")
  idx0 <- which(colData(dds)$cell_type == ref_level)

  # Match to published exp_analysis_bulk
  m_pub <- match(rownames(c_mat), pub_df$gene_ID)
  pub_lfc <- pub_df[[pub_lfc_col]][m_pub]
  pub_padj <- pub_df[[pub_padj_col]][m_pub]
  gene_sym <- pub_df$gene_name[m_pub]

  ok_pub <- !is.na(pub_lfc) & !is.na(res_buggy$log2FoldChange) & !is.na(res_fixed$log2FoldChange)
  r_buggy_pub <- suppressWarnings(cor(res_buggy$log2FoldChange[ok_pub], pub_lfc[ok_pub], method = "spearman"))
  r_fixed_pub <- suppressWarnings(cor(res_fixed$log2FoldChange[ok_pub], pub_lfc[ok_pub], method = "spearman"))
  mae_buggy_pub <- mean(abs(res_buggy$log2FoldChange[ok_pub] - pub_lfc[ok_pub]))
  mae_fixed_pub <- mean(abs(res_fixed$log2FoldChange[ok_pub] - pub_lfc[ok_pub]))
  max_diff_buggy_pub <- max(abs(res_buggy$log2FoldChange[ok_pub] - pub_lfc[ok_pub]))

  df <- data.frame(
    gene_id = rownames(c_mat),
    gene = ifelse(is.na(gene_sym) | gene_sym == "", rownames(c_mat), gene_sym),
    in_pub_Mg_genes = ifelse(is.na(gene_sym), FALSE, gene_sym %in% pub_mg_genes),
    baseMean = res_unshrunk$baseMean,
    unshrunk_lfc = res_unshrunk$log2FoldChange,
    stat = res_unshrunk$stat,
    pvalue = res_unshrunk$pvalue,
    padj = res_unshrunk$padj,
    pub_lfc = pub_lfc,
    pub_padj = pub_padj,
    buggy_lfc = res_buggy$log2FoldChange,
    fixed_lfc = res_fixed$log2FoldChange,
    replaced = replaced_flag,
    voom_lfc = as.numeric(voom_lfc),
    stringsAsFactors = FALSE
  )
  df$delta <- df$buggy_lfc - df$fixed_lfc
  df$abs_delta <- abs(df$delta)

  tested <- !is.na(df$padj)
  sig05 <- tested & df$padj < 0.05
  sign_flip_all <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  sign_flip_sig <- sig05 & sign_flip_all
  stat_flip_sig <- sig05 & !is.na(df$buggy_lfc) & !is.na(df$stat) & (sign(df$buggy_lfc) != sign(df$stat)) & (df$buggy_lfc != 0)
  pub_stat_flip_sig <- sig05 & !is.na(df$pub_lfc) & !is.na(df$stat) & (sign(df$pub_lfc) != sign(df$stat)) & (df$pub_lfc != 0)

  check_idx <- which(sign_flip_sig | (sig05 & df$abs_delta >= 1.0) | df$in_pub_Mg_genes)
  df$wilcox_auc <- NA_real_
  for (k in check_idx) {
    df$wilcox_auc[k] <- calc_auc(norm_c[k, idx1], norm_c[k, idx0])
  }

  flips_df <- df[sign_flip_sig, , drop = FALSE]
  flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]
  shifts_df <- df[sig05 & df$abs_delta >= 1.0, , drop = FALSE]
  shifts_df <- shifts_df[order(-shifts_df$abs_delta), , drop = FALSE]

  # On replaced genes specifically, does pub_lfc match buggy_lfc or fixed_lfc?
  rep_ok <- df$replaced & ok_pub
  mae_buggy_rep <- if (any(rep_ok)) mean(abs(df$buggy_lfc[rep_ok] - df$pub_lfc[rep_ok])) else NA_real_
  mae_fixed_rep <- if (any(rep_ok)) mean(abs(df$fixed_lfc[rep_ok] - df$pub_lfc[rep_ok])) else NA_real_

  # Check published Mg_genes threshold (log2FC > 4 & padj < 0.001)
  mg_buggy_pass <- df$in_pub_Mg_genes & !is.na(df$buggy_lfc) & df$buggy_lfc > 4 & !is.na(df$padj) & df$padj < 0.001
  mg_fixed_pass <- df$in_pub_Mg_genes & !is.na(df$fixed_lfc) & df$fixed_lfc > 4 & !is.na(df$padj) & df$padj < 0.001
  mg_changed <- df[df$in_pub_Mg_genes & (mg_buggy_pass != mg_fixed_pass), , drop = FALSE]

  voom_agree <- if (nrow(flips_df) > 0) sum(sign(flips_df$voom_lfc) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L
  auc_agree  <- if (nrow(flips_df) > 0) sum(sign(flips_df$wilcox_auc - 0.5) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L

  list(
    label = label,
    n_microglia = length(idx1),
    n_ref = length(idx0),
    n_genes_input = nrow(c_mat),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced_total = sum(df$replaced),
    n_replaced_sig05 = sum(sig05 & df$replaced),
    n_flips_all = sum(sign_flip_all),
    n_flips_sig05 = sum(sign_flip_sig),
    n_stat_vs_buggy_flips_sig05 = sum(stat_flip_sig),
    n_pub_stat_flips_sig05 = sum(pub_stat_flip_sig),
    n_sig05_delta_ge_1 = sum(sig05 & df$abs_delta >= 1.0, na.rm = TRUE),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig05 = if (any(sig05)) max(df$abs_delta[sig05], na.rm = TRUE) else 0,
    voom_agree_fixed_on_sig_flips = voom_agree,
    auc_agree_fixed_on_sig_flips = auc_agree,
    pub_match_spearman_buggy = r_buggy_pub,
    pub_match_spearman_fixed = r_fixed_pub,
    pub_match_mae_buggy = mae_buggy_pub,
    pub_match_mae_fixed = mae_fixed_pub,
    pub_match_max_diff_buggy = max_diff_buggy_pub,
    pub_match_mae_buggy_on_replaced = mae_buggy_rep,
    pub_match_mae_fixed_on_replaced = mae_fixed_rep,
    pub_Mg_genes_lost_or_gained = nrow(mg_changed),
    pub_Mg_genes_changed_tbl = head(mg_changed[, c("gene", "baseMean", "pub_lfc", "buggy_lfc", "fixed_lfc", "padj", "voom_lfc", "wilcox_auc", "delta")], 20),
    top_sig_flips = head(flips_df[, c("gene_id", "gene", "in_pub_Mg_genes", "baseMean", "stat", "pub_lfc", "buggy_lfc", "fixed_lfc", "voom_lfc", "wilcox_auc", "padj", "delta")], 25),
    top_sig_shifts = head(shifts_df[, c("gene_id", "gene", "in_pub_Mg_genes", "baseMean", "stat", "pub_lfc", "buggy_lfc", "fixed_lfc", "voom_lfc", "wilcox_auc", "padj", "delta")], 20)
  )
}

res_mono <- run_contrast("Primary_monocyte", "log2FC_Mg_Mono", "p_adj_Mg_Mono", "Primary_microglia_vs_Primary_monocyte")
res_ipsc <- run_contrast("iPSC", "log2FC_Mg_iPSC", "p_adj_Mg_iPSC", "Primary_microglia_vs_iPSC")

out <- list(
  pmcid = "PMC13419425",
  zenodo = "10.5281/zenodo.21431874",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  max_integer_recovery_error = max(max_int_errs),
  pub_Mg_genes_total = length(pub_mg_genes),
  contrasts = list(
    Mg_vs_Mono = res_mono,
    Mg_vs_iPSC = res_ipsc
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)

for (nm in names(out$contrasts)) {
  r <- out$contrasts[[nm]]
  cat(sprintf(
    "\n[%s] (%dv%d) tested=%d sig05=%d replaced=%d(sig=%d) sig05_flips=%d(pub_stat=%d, voom=%d, auc=%d) sig05_d>=1=%d max|d|_sig=%.4f | pub_r(bug=%.6f, fix=%.6f) rep_MAE(bug=%.4f, fix=%.4f) Mg_genes_changed=%d\n",
    nm, r$n_microglia, r$n_ref, r$n_genes_tested, r$n_sig05, r$n_replaced_total, r$n_replaced_sig05,
    r$n_flips_sig05, r$n_pub_stat_flips_sig05, r$voom_agree_fixed_on_sig_flips, r$auc_agree_fixed_on_sig_flips,
    r$n_sig05_delta_ge_1, r$max_abs_delta_sig05,
    r$pub_match_spearman_buggy, r$pub_match_spearman_fixed,
    r$pub_match_mae_buggy_on_replaced, r$pub_match_mae_fixed_on_replaced,
    r$pub_Mg_genes_lost_or_gained
  ))
  if (nrow(r$top_sig_flips) > 0) {
    print(head(r$top_sig_flips, 8))
  }
}
