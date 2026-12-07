#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13672103)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13672103
# ---------------------------------------------------------------------------
# Replay audit of PMC13672103 (Nat Struct Mol Biol 2026, 10.1038/s41594-026-01895-4)
# Exact GitHub dcpb0/Chromosome-domains/scripts/r_deseq.r on GSE83523 embryo pseudobulks
# design = ~ cell_range (0-1 [n=3], 2-4 [n=9], 5-8 [n=6], 9-40 [n=26], 41-80 [n=8], 81-140 [n=11], 141+ [n=17])

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
counts_tsv <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13672103", "pseudobulk_counts.tsv")
meta_tsv   <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13672103", "pseudobulk_metadata.tsv")
out_json   <- if (length(args) >= 3) args[3] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13672103", "replay_PMC13672103_out.json")

df_c <- read.delim(counts_tsv, check.names = FALSE, stringsAsFactors = FALSE)
genes <- df_c[[1]]
mat <- as.matrix(df_c[, -1])
rownames(mat) <- genes
storage.mode(mat) <- "integer"

meta <- read.delim(meta_tsv, check.names = FALSE, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample
meta <- meta[colnames(mat), , drop = FALSE]
meta$cell_range <- factor(meta$cell_range, levels = c("0-1", "2-4", "5-8", "9-40", "41-80", "81-140", "141+"))

calc_auc <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_model <- function(c_mat, m_df, model_label) {
  m_df$cell_range <- droplevels(m_df$cell_range)
  dds <- DESeqDataSetFromMatrix(countData = c_mat, colData = m_df, design = ~ cell_range)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)

  raw_c <- counts(dds, normalized = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  replaced_flag <- rowSums(raw_c != rep_c) > 0
  norm_c <- counts(dds, normalized = TRUE)

  # limma-voom model
  keep_v <- rowSums(c_mat) > 0
  dge <- DGEList(counts = c_mat[keep_v, ])
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ cell_range, data = m_df)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))

  # Run every contrast vs 0-1 baseline (exact r_deseq.r loop)
  rnames <- resultsNames(dds)
  coefs <- setdiff(rnames, "Intercept")
  contrast_summaries <- list()
  for (cf in coefs) {
    # Map coef back to level name
    lvl <- sub("^cell_range_", "", sub("_vs_0\\.1$", "", cf))
    lvl_orig <- gsub("\\.", "-", lvl)
    if (lvl_orig == "141-") lvl_orig <- "141+"
    if (!(lvl_orig %in% levels(m_df$cell_range))) {
      # match via make.names
      for (lv in levels(m_df$cell_range)) {
        if (paste0("cell_range_", make.names(lv), "_vs_0.1") == cf ||
            paste0("cell_range_", gsub("-", ".", gsub("\\+", ".", lv)), "_vs_0.1") == cf) {
          lvl_orig <- lv; break
        }
      }
    }

    res_u <- results(dds, name = cf)
    res_b <- lfcShrink(dds, coef = cf, type = "apeglm", quiet = TRUE)
    res_f <- lfcShrink(dds_rep, coef = cf, type = "apeglm", quiet = TRUE)

    v_coef <- paste0("cell_range", lvl_orig)
    tt <- topTable(fit, coef = v_coef, number = Inf, sort.by = "none")
    voom_lfc <- rep(NA_real_, nrow(c_mat))
    names(voom_lfc) <- rownames(c_mat)
    voom_lfc[rownames(tt)] <- tt$logFC

    idx1 <- which(m_df$cell_range == lvl_orig)
    idx0 <- which(m_df$cell_range == "0-1")

    df <- data.frame(
      gene = rownames(c_mat),
      baseMean = res_u$baseMean,
      unshrunk_lfc = res_u$log2FoldChange,
      stat = res_u$stat,
      pvalue = res_u$pvalue,
      padj = res_u$padj,
      buggy_lfc = res_b$log2FoldChange,
      fixed_lfc = res_f$log2FoldChange,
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

    check_idx <- which(sign_flip_sig | (sig05 & df$abs_delta >= 1.0))
    df$wilcox_auc <- NA_real_
    for (k in check_idx) {
      df$wilcox_auc[k] <- calc_auc(norm_c[k, idx1], norm_c[k, idx0])
    }

    flips_df <- df[sign_flip_sig, , drop = FALSE]
    flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]
    voom_agree <- if (nrow(flips_df) > 0) sum(sign(flips_df$voom_lfc) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L
    auc_agree  <- if (nrow(flips_df) > 0) sum(sign(flips_df$wilcox_auc - 0.5) == sign(flips_df$fixed_lfc), na.rm = TRUE) else 0L

    contrast_summaries[[lvl_orig]] <- list(
      coef = cf,
      n_target = length(idx1),
      n_baseline = length(idx0),
      n_genes_tested = sum(tested),
      n_sig05 = sum(sig05),
      n_replaced_total = sum(df$replaced),
      n_replaced_sig05 = sum(sig05 & df$replaced),
      n_flips_all = sum(sign_flip_all),
      n_flips_sig05 = sum(sign_flip_sig),
      n_stat_vs_buggy_flips_sig05 = sum(stat_flip_sig),
      n_sig05_delta_ge_1 = sum(sig05 & df$abs_delta >= 1.0, na.rm = TRUE),
      max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
      max_abs_delta_sig05 = if (any(sig05)) max(df$abs_delta[sig05], na.rm = TRUE) else 0,
      voom_agree_fixed_on_sig_flips = voom_agree,
      auc_agree_fixed_on_sig_flips = auc_agree,
      top_sig_flips = head(flips_df[, c("gene", "baseMean", "stat", "buggy_lfc", "fixed_lfc", "voom_lfc", "wilcox_auc", "padj", "delta")], 15)
    )
    cat(sprintf(
      "[%s | %s vs 0-1 (%dv%d)] tested=%d sig05=%d replaced=%d(sig=%d) sig05_flips=%d(voom=%d,auc=%d) sig05_d>=1=%d max|d|_sig=%.4f\n",
      model_label, lvl_orig, length(idx1), length(idx0), sum(tested), sum(sig05), sum(df$replaced), sum(sig05 & df$replaced),
      sum(sign_flip_sig), voom_agree, auc_agree, sum(sig05 & df$abs_delta >= 1.0, na.rm = TRUE),
      if (any(sig05)) max(df$abs_delta[sig05], na.rm = TRUE) else 0
    ))
  }

  list(
    model_label = model_label,
    cell_counts = as.list(table(m_df$cell_range)),
    n_replaced_total = sum(replaced_flag),
    contrasts = contrast_summaries
  )
}

# Primary: exact r_deseq.r (all 7 ranges including 141+, matching sc_rna_seq_figures.py L81 '# exclude 141+' post-DE)
m_all <- run_model(mat, meta, "all_7_ranges")

# Sensitivity: excluding 141+ before DESeq2 (6 ranges: 0-1 through 81-140)
keep6 <- meta$cell_range != "141+"
m_6 <- run_model(mat[, keep6], meta[keep6, , drop = FALSE], "six_ranges_excl_141plus")

out <- list(
  pmcid = "PMC13672103",
  gse = "GSE83523",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  n_genes_input = nrow(mat),
  models = list(
    primary_all_7_ranges = m_all,
    sens_6_ranges = m_6
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
