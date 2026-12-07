#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11603064)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11603064
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11603064")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11603064", "summary_PMC11603064.json")

cat("=== Replay PMC11603064 (Nature Communications 2024; GSE274102 P1 MYT1L pseudobulk) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

meta <- read.delim(file.path(data_dir, "p1_sample_meta.tsv"), stringsAsFactors = FALSE)
rownames(meta) <- meta$sample
meta$genotype <- factor(meta$genotype, levels = c("WT", "Het"))
cat("P1 sample counts:\n")
print(table(meta$genotype))

# Load published P1 DEGs (Supplementary Data 4 = MOESM6_ESM.txt)
pub_df <- read.delim(file.path(data_dir, "MOESM6_ESM.txt"), stringsAsFactors = FALSE)
cat("Published P1 DEGs (MOESM6_ESM.txt):", nrow(pub_df), "rows across", length(unique(pub_df$cluster)), "clusters\n")

# Load cluster cell counts
cl_cells <- read.delim(file.path(data_dir, "p1_cluster_cells.tsv"), check.names = FALSE, stringsAsFactors = FALSE)

pb_dir <- file.path(data_dir, "pb_clusters")
pb_files <- sort(list.files(pb_dir, pattern = "\\.tsv\\.gz$", full.names = TRUE))
cat("Cluster pseudobulk files:", length(pb_files), "\n")

cluster_results <- list()
all_flips_sig <- list()
all_shifts_sig <- list()
pub_matches <- list()

for (fp in pb_files) {
  cl_safe <- sub("\\.tsv\\.gz$", "", basename(fp))
  raw_df <- read.delim(gzfile(fp), check.names = FALSE, stringsAsFactors = FALSE)
  cts <- as.matrix(raw_df[, -1, drop = FALSE])
  rownames(cts) <- raw_df[[1]]
  storage.mode(cts) <- "integer"

  # Check samples with non-zero total counts in this cluster
  valid_samp <- colnames(cts)[colSums(cts) > 0]
  m_sub <- meta[valid_samp, , drop = FALSE]
  n_wt  <- sum(m_sub$genotype == "WT")
  n_het <- sum(m_sub$genotype == "Het")
  if (n_wt < 2 || n_het < 2) {
    cat(sprintf("  SKIP %s (WT=%d, Het=%d)\n", cl_safe, n_wt, n_het))
    next
  }
  c_sub <- cts[, valid_samp, drop = FALSE]
  keep <- rowSums(c_sub >= 10) >= 3
  if (sum(keep) < 50) keep <- rowSums(c_sub) >= 10
  c_sub <- c_sub[keep, , drop = FALSE]

  res_try <- tryCatch({
    dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = m_sub, design = ~ genotype)
    dds <- DESeq(dds, quiet = TRUE)
    res_wald <- results(dds, name = "genotype_Het_vs_WT")
    res_buggy <- lfcShrink(dds, coef = "genotype_Het_vs_WT", type = "apeglm", res = res_wald, quiet = TRUE)

    dds_rep <- dds
    counts(dds_rep) <- counts(dds, replaced = TRUE)
    res_fixed <- lfcShrink(dds_rep, coef = "genotype_Het_vs_WT", type = "apeglm", res = res_wald, quiet = TRUE)

    replaced_flag <- mcols(dds)$replace
    if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
    replaced_flag[is.na(replaced_flag)] <- FALSE

    # limma-voom
    dge <- DGEList(counts = c_sub)
    dge <- calcNormFactors(dge)
    mm <- model.matrix(~ genotype, data = m_sub)
    v <- voom(dge, mm, plot = FALSE)
    fit <- eBayes(lmFit(v, mm))
    voom_lfc <- fit$coefficients[, "genotypeHet"]

    # Wilcoxon AUC
    cpm_mat <- cpm(dge)
    i_het <- which(m_sub$genotype == "Het")
    i_wt  <- which(m_sub$genotype == "WT")
    calc_auc <- function(g) {
      x <- cpm_mat[g, i_het]
      y <- cpm_mat[g, i_wt]
      r <- rank(c(x, y))
      (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
    }

    df <- data.frame(
      cluster = cl_safe,
      gene = rownames(res_wald),
      baseMean = res_wald$baseMean,
      wald_lfc = res_wald$log2FoldChange,
      wald_stat = res_wald$stat,
      pvalue = res_wald$pvalue,
      padj = res_wald$padj,
      buggy_lfc = res_buggy$log2FoldChange,
      fixed_lfc = res_fixed$log2FoldChange,
      replaced = replaced_flag,
      voom_lfc = voom_lfc[rownames(res_wald)],
      stringsAsFactors = FALSE
    )
    df$delta <- df$fixed_lfc - df$buggy_lfc
    df$abs_delta <- abs(df$delta)
    df$sig05 <- !is.na(df$padj) & df$padj < 0.05
    df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
    df$flip_sig05 <- df$sig05 & df$flip

    flips_sig <- df[df$flip_sig05, , drop = FALSE]
    if (nrow(flips_sig) > 0) {
      flips_sig$wilcox_auc <- sapply(flips_sig$gene, calc_auc)
      flips_sig$voom_agree_fixed <- sign(flips_sig$voom_lfc) == sign(flips_sig$fixed_lfc)
      flips_sig$auc_agree_fixed  <- ifelse(flips_sig$fixed_lfc > 0, flips_sig$wilcox_auc > 0.5, flips_sig$wilcox_auc < 0.5)
      all_flips_sig[[cl_safe]] <- flips_sig
    }
    shifts_sig <- df[df$sig05 & df$abs_delta >= 0.5, , drop = FALSE]
    if (nrow(shifts_sig) > 0) {
      shifts_sig$wilcox_auc <- sapply(shifts_sig$gene, calc_auc)
      all_shifts_sig[[cl_safe]] <- shifts_sig
    }

    # Cross-check against MOESM6_ESM.txt where cluster matches
    pub_cl_norm <- gsub("[ /]", "_", pub_df$cluster)
    pub_sub <- pub_df[pub_cl_norm == cl_safe, , drop = FALSE]
    cor_buggy <- NA_real_; cor_fixed <- NA_real_; n_pub_ov <- 0L
    if (nrow(pub_sub) > 0) {
      m_pub <- merge(pub_sub, df, by = "gene")
      n_pub_ov <- nrow(m_pub)
      if (n_pub_ov >= 3) {
        cor_buggy <- cor(m_pub$log2FoldChange, m_pub$buggy_lfc, method = "spearman", use = "complete.obs")
        cor_fixed <- cor(m_pub$log2FoldChange, m_pub$fixed_lfc, method = "spearman", use = "complete.obs")
      }
      pub_matches[[cl_safe]] <- m_pub[, c("cluster.x", "gene", "baseMean.x", "baseMean.y", "log2FoldChange", "wald_lfc", "buggy_lfc", "fixed_lfc", "padj.x", "padj.y", "replaced")]
    }

    sig_df <- df[df$sig05, , drop = FALSE]
    cat(sprintf("  %-18s | WT=%d Het=%d | tested=%5d | repl=%3d | sig05=%3d | flips_all=%2d | flips_sig05=%2d | sh>=1=%2d | max|d|_sig=%.4f | pub_ov=%d (r=%.4f)\n",
        cl_safe, n_wt, n_het, nrow(df), sum(df$replaced), sum(df$sig05), sum(df$flip),
        nrow(flips_sig), sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
        if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
        n_pub_ov, ifelse(is.na(cor_buggy), 0, cor_buggy)))

    list(
      cluster = cl_safe,
      n_wt = n_wt,
      n_het = n_het,
      n_replaceable = if (n_wt >= 7) n_wt else 0L,
      n_tested = nrow(df),
      n_replaced = sum(df$replaced),
      n_sig05 = sum(df$sig05),
      n_flips_all = sum(df$flip),
      n_flips_sig05 = nrow(flips_sig),
      n_shift1_sig05 = sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
      max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
      max_abs_delta_sig05 = if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0,
      voom_agree_n = if (nrow(flips_sig) > 0) sum(flips_sig$voom_agree_fixed, na.rm = TRUE) else 0L,
      auc_agree_n  = if (nrow(flips_sig) > 0) sum(flips_sig$auc_agree_fixed, na.rm = TRUE) else 0L,
      pub_overlap = n_pub_ov,
      pub_spearman_buggy = cor_buggy,
      pub_spearman_fixed = cor_fixed
    )
  }, error = function(e) {
    cat(sprintf("  ERR %s: %s\n", cl_safe, conditionMessage(e)))
    NULL
  })
  if (!is.null(res_try)) cluster_results[[cl_safe]] <- res_try
}

flips_all_df <- if (length(all_flips_sig) > 0) do.call(rbind, all_flips_sig) else data.frame()
shifts_all_df <- if (length(all_shifts_sig) > 0) do.call(rbind, all_shifts_sig) else data.frame()
pub_all_df <- if (length(pub_matches) > 0) do.call(rbind, pub_matches) else data.frame()

cat("\n=== AGGREGATE ACROSS ALL", length(cluster_results), "P1 CLUSTERS ===\n")
tot_tested <- sum(sapply(cluster_results, `[[`, "n_tested"))
tot_repl   <- sum(sapply(cluster_results, `[[`, "n_replaced"))
tot_sig05  <- sum(sapply(cluster_results, `[[`, "n_sig05"))
tot_flips_all <- sum(sapply(cluster_results, `[[`, "n_flips_all"))
tot_flips_sig <- sum(sapply(cluster_results, `[[`, "n_flips_sig05"))
tot_sh1_sig   <- sum(sapply(cluster_results, `[[`, "n_shift1_sig05"))
max_d_sig     <- max(sapply(cluster_results, `[[`, "max_abs_delta_sig05"))
max_d_all     <- max(sapply(cluster_results, `[[`, "max_abs_delta_all"))
tot_voom      <- sum(sapply(cluster_results, `[[`, "voom_agree_n"))
tot_auc       <- sum(sapply(cluster_results, `[[`, "auc_agree_n"))
cat(sprintf("clusters=%d | tot_tested=%d | tot_replaced=%d | tot_sig05=%d | tot_flips_all=%d | tot_flips_sig05=%d (voom=%d, auc=%d) | tot_shift>=1_sig05=%d | max|d|_sig=%.4f | max|d|_all=%.4f\n",
    length(cluster_results), tot_tested, tot_repl, tot_sig05, tot_flips_all, tot_flips_sig, tot_voom, tot_auc, tot_sh1_sig, max_d_sig, max_d_all))

if (nrow(flips_all_df) > 0) {
  flips_all_df <- flips_all_df[order(-flips_all_df$abs_delta), ]
  cat("\nAll flipped padj<0.05 genes:\n")
  print(head(flips_all_df[, c("cluster", "gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "voom_agree_fixed", "wilcox_auc", "auc_agree_fixed")], 30))
}
if (nrow(shifts_all_df) > 0) {
  shifts_all_df <- shifts_all_df[order(-shifts_all_df$abs_delta), ]
  cat("\nTop shifted padj<0.05 genes (|delta| >= 0.5):\n")
  print(head(shifts_all_df[, c("cluster", "gene", "padj", "wald_stat", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "wilcox_auc")], 20))
}
if (nrow(pub_all_df) > 0) {
  cat(sprintf("\nPublished MOESM6_ESM.txt cross-check: %d/%d matched | Spearman(pub, wald)=%.5f | Spearman(pub, buggy)=%.5f | Spearman(pub, fixed)=%.5f | med|pub-buggy|=%.5f | med|pub-wald|=%.5f\n",
      nrow(pub_all_df), nrow(pub_df),
      cor(pub_all_df$log2FoldChange, pub_all_df$wald_lfc, method = "spearman", use = "complete.obs"),
      cor(pub_all_df$log2FoldChange, pub_all_df$buggy_lfc, method = "spearman", use = "complete.obs"),
      cor(pub_all_df$log2FoldChange, pub_all_df$fixed_lfc, method = "spearman", use = "complete.obs"),
      median(abs(pub_all_df$log2FoldChange - pub_all_df$buggy_lfc), na.rm = TRUE),
      median(abs(pub_all_df$log2FoldChange - pub_all_df$wald_lfc), na.rm = TRUE)))
}

out <- list(
  pmcid = "PMC11603064",
  accession = "GSE274102 (SubSeries of GSE262368)",
  aggregate = list(
    n_clusters = length(cluster_results),
    tot_tested = tot_tested,
    tot_replaced = tot_repl,
    tot_sig05 = tot_sig05,
    tot_flips_all = tot_flips_all,
    tot_flips_sig05 = tot_flips_sig,
    tot_shift1_sig05 = tot_sh1_sig,
    max_abs_delta_sig05 = max_d_sig,
    max_abs_delta_all = max_d_all,
    voom_agree_n = tot_voom,
    auc_agree_n = tot_auc
  ),
  pub_crosscheck = if (nrow(pub_all_df) > 0) list(
    n_matched = nrow(pub_all_df),
    n_published = nrow(pub_df),
    spearman_wald = cor(pub_all_df$log2FoldChange, pub_all_df$wald_lfc, method = "spearman", use = "complete.obs"),
    spearman_buggy = cor(pub_all_df$log2FoldChange, pub_all_df$buggy_lfc, method = "spearman", use = "complete.obs"),
    spearman_fixed = cor(pub_all_df$log2FoldChange, pub_all_df$fixed_lfc, method = "spearman", use = "complete.obs"),
    med_abs_diff_buggy = median(abs(pub_all_df$log2FoldChange - pub_all_df$buggy_lfc), na.rm = TRUE),
    med_abs_diff_wald = median(abs(pub_all_df$log2FoldChange - pub_all_df$wald_lfc), na.rm = TRUE)
  ) else NULL,
  flipped_sig05_genes = flips_all_df,
  shifted_sig05_genes = head(shifts_all_df, 30),
  clusters = cluster_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved:", out_json, "\n")
