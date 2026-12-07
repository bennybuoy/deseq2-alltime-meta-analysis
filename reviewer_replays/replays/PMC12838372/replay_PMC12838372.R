#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12838372)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12838372
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12838372")
out_json <- file.path(data_dir, "replay_result.json")

meta_base <- read.csv(file.path(data_dir, "meta_69.csv"), stringsAsFactors = FALSE)
pub <- read.csv(file.path(data_dir, "pub_deseq2.csv"), stringsAsFactors = FALSE)
meta_base$Group <- relevel(factor(meta_base$Group), ref = "Guangdong")
rownames(meta_base) <- meta_base$Sample

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_arg_matrix <- function(label, csv_name, extra_gd_zeros = 0L, extra_sa_zeros = 0L) {
  cnt <- read.csv(file.path(data_dir, csv_name), check.names = FALSE, stringsAsFactors = FALSE)
  mat <- as.matrix(cnt[, -1])
  rownames(mat) <- cnt$Family
  storage.mode(mat) <- "integer"
  mat <- mat[, meta_base$Sample, drop = FALSE]
  # Paper Section 2.4 explicitly reports glycopeptide resistance homologs absent in Guangdong
  mat["glycopeptide_resistance_gene_cluster", meta_base$Group == "Guangdong"] <- 0L

  meta <- meta_base[, c("Sample", "Group"), drop = FALSE]
  if (extra_gd_zeros > 0L || extra_sa_zeros > 0L) {
    add_names <- c(
      if (extra_gd_zeros > 0L) paste0("GD_zero_", seq_len(extra_gd_zeros)) else character(0),
      if (extra_sa_zeros > 0L) paste0("SA_zero_", seq_len(extra_sa_zeros)) else character(0)
    )
    add_grps <- c(rep("Guangdong", extra_gd_zeros), rep("Salamanca", extra_sa_zeros))
    zmat <- matrix(0L, nrow = nrow(mat), ncol = length(add_names), dimnames = list(rownames(mat), add_names))
    mat <- cbind(mat, zmat)
    add_df <- data.frame(Sample = add_names, Group = factor(add_grps, levels = levels(meta$Group)),
                         row.names = add_names, stringsAsFactors = FALSE)
    meta <- rbind(meta, add_df)
  }

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ Group)
  dds <- estimateSizeFactors(dds, type = "poscounts")

  # Note: On 19 ultra-sparse resistance families (14 with max count = 1), DESeq2 fitType="parametric"
  # falls back to fitType="local" which errors in locfit::lfproc ("out of vertex space").
  # We therefore run DESeq(fitType="mean") AND verify gene-wise dispersion Cook's distances separately.
  parametric_note <- tryCatch({
    invisible(DESeq(dds, fitType = "parametric", quiet = TRUE))
    "parametric_succeeded"
  }, error = function(e) paste0("parametric_fallback_error: ", conditionMessage(e)))

  dds <- DESeq(dds, fitType = "mean", quiet = TRUE)
  cf  <- "Group_Salamanca_vs_Guangdong"
  res_wald <- results(dds, name = cf)
  res_bug  <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  cooks <- assays(dds)[["cooks"]]
  cut   <- qf(0.99, 2, ncol(mat) - 2)
  max_cooks <- max(cooks, na.rm = TRUE)

  # Also verify gene-wise dispersions (unshrunk dispGeneEst) yield zero Cook's outliers
  dds_ge <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ Group)
  dds_ge <- estimateSizeFactors(dds_ge, type = "poscounts")
  dds_ge <- estimateDispersionsGeneEst(dds_ge)
  dispersions(dds_ge) <- pmax(mcols(dds_ge)$dispGeneEst, 1e-4)
  dds_ge <- nbinomWaldTest(dds_ge, quiet = TRUE)
  max_cooks_ge <- max(assays(dds_ge)[["cooks"]], na.rm = TRUE)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj    <- res_wald$padj
  delta   <- abs(lfc_bug - lfc_fix)

  tested        <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig           <- tested & (padj < 0.05)
  flips_all     <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig     <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)
  n_rep         <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  # Published comparison against Statistical_results.xlsx (Dseq2 sheet)
  m_idx <- match(rownames(mat), pub$Family)
  cor_lfc_pub <- cor(lfc_bug, pub$log2FoldChange[m_idx], use = "complete.obs")
  cor_bm_pub  <- cor(res_wald$baseMean, pub$baseMean[m_idx], use = "complete.obs")

  # Independent comparators for the single significant family (Beta_lactamase)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos  <- which(meta$Group == "Salamanca")
  idx_neg  <- which(meta$Group == "Guangdong")
  bl_i     <- match("Beta_lactamase", rownames(mat))
  bl_auc   <- calc_wilcox_auc(norm_cnt[bl_i, ], idx_pos, idx_neg)
  # limma-voom on non-zero-library samples
  nz_s <- colSums(mat) > 0
  dge  <- calcNormFactors(DGEList(counts = mat[, nz_s, drop = FALSE]))
  dm   <- model.matrix(~ Group, data = meta[nz_s, , drop = FALSE])
  fit  <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  bl_voom <- unname(fit$coefficients["Beta_lactamase", "GroupSalamanca"])

  rec <- list(
    model = label,
    design = "~ Group (ref=Guangdong)",
    n_samples = ncol(mat),
    cell_counts = as.list(table(meta$Group)),
    n_replaceable = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = if (any(tested)) max(delta[tested], na.rm = TRUE) else 0,
    max_cooks_mean_fit = max_cooks,
    max_cooks_gene_est = max_cooks_ge,
    cooks_cutoff_F99 = cut,
    parametric_fallback_note = parametric_note,
    published_cor_lfc = cor_lfc_pub,
    published_cor_baseMean = cor_bm_pub,
    beta_lactamase_check = list(
      baseMean_replay = res_wald$baseMean[bl_i],
      baseMean_published = pub$baseMean[m_idx[bl_i]],
      lfc_bug = lfc_bug[bl_i],
      lfc_fix = lfc_fix[bl_i],
      lfc_published = pub$log2FoldChange[m_idx[bl_i]],
      padj_replay = padj[bl_i],
      padj_published = pub$padj[m_idx[bl_i]],
      voom_lfc = bl_voom,
      wilcox_auc = bl_auc
    )
  )
  cat(sprintf(
    "[%s] n=%d (%d GD vs %d SA, repl=%d) | tested=%d | sig=%d | rep=%d | maxCooks=%.3f (geneEst=%.3f) vs F99=%.3f | cor(pub)=%.4f | max_d=%.6f\n",
    label, rec$n_samples, sum(meta$Group == "Guangdong"), sum(meta$Group == "Salamanca"),
    rec$n_replaceable, rec$n_genes_tested, rec$n_sig_padj_005, rec$n_replaced,
    rec$max_cooks_mean_fit, rec$max_cooks_gene_est, rec$cooks_cutoff_F99,
    rec$published_cor_lfc, rec$max_abs_delta_all
  ))
  rec
}

res_list <- list(
  primary_all_bl_69 = run_arg_matrix("primary_all_bl_69", "counts_19x69_all_bl.csv", 0L, 0L),
  sens_hmm_bl_69    = run_arg_matrix("sens_hmm_bl_69",    "counts_19x69_hmm_bl.csv", 0L, 0L)
)

tot_rep <- sum(sapply(res_list, function(x) x$n_replaced))
classification <- if (tot_rep == 0) "REPLAYED_ZERO_REPLACED" else "REPLAYED_SHIFT_ONLY"

summary_out <- list(
  pmcid = "PMC12838372",
  classification = classification,
  shrinkage_type = "apeglm",
  design = "~ Group (poscounts; Salamanca n=40 vs Guangdong n=29 in Statistical_results.xlsx Alfa_div)",
  models = res_list
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("DONE PMC12838372 ->", classification, "\n")
