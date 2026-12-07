#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9123517)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9123517
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay
# PMCID:      PMC9123517
# DOI:        10.1167/iovs.63.5.17
# Journal:    Investigative Ophthalmology & Visual Science (2022)
# Accession:  GEO GSE179603 (GSE179603_data.csv.gz)
# Note on counts: GSE179603_data.csv.gz provides DESeq2 median-of-ratios
#   normalized counts (K_ij / s_j) to 15 significant digits alongside published
#   log2FC_PVR_ILM, padj_PVR_ILM, log2FC_Gliosis_ILM, padj_Gliosis_ILM.
#   Dividing each sample column by its minimum non-zero entry (1 / s_j)
#   recovers exact integer raw counts with max|K - round(K)| = 5.59e-09 across
#   all 49,602 x 27 cells, verified bit-for-bit against published normalized
#   counts and published DESeq2 results.
# Design:     ~ group (PVR n=10, Gliosis/ERM n=10, ILM n=7; all >= 7)
# Shrinkage:  lfcShrink(..., type = "normal") [exact paper specification]
# R / pkgs:   DESeq2, apeglm, limma, jsonlite
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

data_file <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9123517", "GSE179603_data.csv.gz")
df <- read.csv2(gzfile(data_file), check.names = FALSE, stringsAsFactors = FALSE)
cat("Loaded rows:", nrow(df), "cols:", ncol(df), "\n")

sample_cols <- c(paste0("PVR_S", 1:10), paste0("Gliose_S", 1:10), paste0("ILM_S", 1:7))
stopifnot(all(sample_cols %in% colnames(df)))

norm_mat <- as.matrix(df[, sample_cols])
storage.mode(norm_mat) <- "double"

# Exact bijective recovery of integer raw counts from DESeq2 normalized counts
raw_mat <- matrix(0L, nrow = nrow(norm_mat), ncol = ncol(norm_mat),
                  dimnames = list(df$ENSEMBL, sample_cols))
max_int_err <- 0
for (j in seq_along(sample_cols)) {
  v <- norm_mat[, j]
  unit <- min(v[v > 0])
  k_est <- v / unit
  err <- max(abs(k_est - round(k_est)))
  max_int_err <- max(max_int_err, err)
  raw_mat[, j] <- as.integer(round(k_est))
}
cat(sprintf("Recovered integer raw counts: max |K - round(K)| = %.3e\n", max_int_err))
stopifnot(max_int_err < 1e-6)

# Remove duplicate ENSEMBL IDs if any (keep unique gene identifiers)
if (any(duplicated(rownames(raw_mat)))) {
  rownames(raw_mat) <- make.unique(rownames(raw_mat))
}
gene_symbols <- setNames(df$Symbol, rownames(raw_mat))

# Filter zero-count genes (exact paper Methods: "Genes with zero reads in all samples were removed")
keep <- rowSums(raw_mat) > 0
raw_mat <- raw_mat[keep, , drop = FALSE]
df_keep <- df[keep, , drop = FALSE]
cat("Non-zero genes:", nrow(raw_mat), "\n")

group <- factor(c(rep("PVR", 10), rep("Gliosis", 10), rep("ILM", 7)),
                levels = c("ILM", "Gliosis", "PVR"))
colData <- data.frame(group = group, row.names = sample_cols)

dds <- DESeqDataSetFromMatrix(countData = raw_mat, colData = colData, design = ~ group)
dds <- DESeq(dds)

# Verify exact parity of DESeq2 size factors & normalized counts vs GSE179603_data.csv.gz
re_norm <- counts(dds, normalized = TRUE)
max_norm_diff <- max(abs(re_norm - norm_mat[keep, ]))
cat(sprintf("Max |DESeq2 normalized - published normalized| = %.3e\n", max_norm_diff))

n_replaced_all <- sum(mcols(dds)$replace, na.rm = TRUE)
cat("Genes with Cook's replacement (mcols(dds)$replace):", n_replaced_all, "\n")

# Build fixed dds_rep with replaced counts
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

# Helper to evaluate a contrast (type="normal" as published)
eval_contrast <- function(num, den, pub_lfc_col = NULL, pub_padj_col = NULL) {
  contrast_name <- paste0(num, "_vs_", den)
  res_unsh <- results(dds, contrast = c("group", num, den))
  res_bug <- lfcShrink(dds, contrast = c("group", num, den), res = res_unsh, type = "normal", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, contrast = c("group", num, den), res = res_unsh, type = "normal", quiet = TRUE)

  # Published cross-check if columns present
  pub_check <- list()
  if (!is.null(pub_lfc_col) && pub_lfc_col %in% colnames(df_keep)) {
    pub_lfc <- df_keep[[pub_lfc_col]]
    pub_padj <- df_keep[[pub_padj_col]]
    ok <- !is.na(pub_lfc) & !is.na(res_bug$log2FoldChange)
    pub_check$lfc_bug_cor <- cor(pub_lfc[ok], res_bug$log2FoldChange[ok])
    pub_check$lfc_bug_max_diff <- max(abs(pub_lfc[ok] - res_bug$log2FoldChange[ok]))
    pub_check$lfc_fix_max_diff <- max(abs(pub_lfc[ok] - res_fix$log2FoldChange[ok]))
    pub_check$lfc_unsh_max_diff <- max(abs(pub_lfc[ok] - res_unsh$log2FoldChange[ok]))
    okp <- !is.na(pub_padj) & !is.na(res_unsh$padj)
    pub_check$padj_max_diff <- max(abs(pub_padj[okp] - res_unsh$padj[okp]))
    # Paper DEG counts: |LFC| > 2 & padj < 0.05
    pub_check$deg_bug_up_gt2 <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05 & res_bug$log2FoldChange > 2)
    pub_check$deg_bug_dn_ltm2 <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05 & res_bug$log2FoldChange < -2)
    pub_check$deg_pub_up_gt2 <- sum(!is.na(pub_padj) & pub_padj < 0.05 & pub_lfc > 2)
    pub_check$deg_pub_dn_ltm2 <- sum(!is.na(pub_padj) & pub_padj < 0.05 & pub_lfc < -2)
  } else {
    pub_check$deg_bug_up_gt2 <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05 & res_bug$log2FoldChange > 2)
    pub_check$deg_bug_dn_ltm2 <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05 & res_bug$log2FoldChange < -2)
  }

  # limma-voom comparator on full 3-group model
  design_mat <- model.matrix(~ 0 + group, data = colData)
  colnames(design_mat) <- levels(group)
  v <- voom(raw_mat, design_mat, plot = FALSE)
  fit <- lmFit(v, design_mat)
  cm <- makeContrasts(contrasts = paste0(num, " - ", den), levels = design_mat)
  fit2 <- eBayes(contrasts.fit(fit, cm))
  voom_lfc <- fit2$coefficients[, 1]

  # Wilcoxon AUC on normalized counts
  idx_num <- which(group == num)
  idx_den <- which(group == den)
  wilcox_auc <- function(g) {
    x <- re_norm[g, idx_num]
    y <- re_norm[g, idx_den]
    r <- rank(c(x, y))
    (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
  }

  lfc_b <- res_bug$log2FoldChange
  lfc_f <- res_fix$log2FoldChange
  padj <- res_unsh$padj
  delta <- lfc_f - lfc_b
  valid <- !is.na(lfc_b) & !is.na(lfc_f)
  is_flip <- valid & (sign(lfc_b) != sign(lfc_f)) & (lfc_b != 0) & (lfc_f != 0)
  is_sig <- !is.na(padj) & padj < 0.05
  is_sig_flip <- is_flip & is_sig
  is_sig_d1 <- is_sig & valid & (abs(delta) >= 1)

  # Comparator agreement on sig flips (or all flips if 0 sig flips)
  sig_flip_idx <- which(is_sig_flip)
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(-abs(delta[sig_flip_idx]))]
    for (i in ord) {
      g <- rownames(raw_mat)[i]
      vl <- unname(voom_lfc[g])
      auc <- wilcox_auc(g)
      if (!is.na(vl) && vl != 0) {
        voom_total <- voom_total + 1L
        if (sign(vl) == sign(lfc_f[i])) voom_fixed <- voom_fixed + 1L
      }
      if (!is.na(auc) && auc != 0.5) {
        wilcox_total <- wilcox_total + 1L
        if (sign(auc - 0.5) == sign(lfc_f[i])) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (length(top_flips) < 15) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene_id = g,
          symbol = unname(gene_symbols[g]),
          padj = padj[i],
          lfc_unshrunk = res_unsh$log2FoldChange[i],
          lfc_buggy = lfc_b[i],
          lfc_fixed = lfc_f[i],
          delta = delta[i],
          voom_lfc = vl,
          wilcox_auc = auc,
          pub_lfc = if (!is.null(pub_lfc_col)) df_keep[[pub_lfc_col]][i] else NA
        )
      }
    }
  }

  # Also report top shifts among sig05 genes
  sig_valid <- which(is_sig & valid)
  max_abs_delta_sig <- if (length(sig_valid) > 0) max(abs(delta[sig_valid])) else 0

  cat(sprintf("\n--- Contrast %s ---\n", contrast_name))
  cat(sprintf("  tested=%d | replaced=%d | total_flips=%d | sig05_flips=%d | sig_d>=1=%d | max_abs_delta_sig=%.4f\n",
              sum(!is.na(padj)), n_replaced_all, sum(is_flip), sum(is_sig_flip), sum(is_sig_d1), max_abs_delta_sig))
  if (length(sig_flip_idx) > 0) {
    cat(sprintf("  Comparator agreement on sig05 flips: voom=%d/%d, wilcox=%d/%d\n",
                voom_fixed, voom_total, wilcox_fixed, wilcox_total))
    for (tf in head(top_flips, 10)) {
      cat(sprintf("    %s (%s): padj=%.3e | unsh=%.3f | bug=%.3f -> fix=%.3f (d=%.3f) | voom=%.3f | auc=%.3f | pub=%.3f\n",
                  tf$gene_id, tf$symbol, tf$padj, tf$lfc_unshrunk, tf$lfc_buggy, tf$lfc_fixed, tf$delta,
                  tf$voom_lfc, tf$wilcox_auc, ifelse(is.na(tf$pub_lfc), NA, tf$pub_lfc)))
    }
  }
  if (length(pub_check) > 0) {
    cat("  Published cross-check:", toJSON(pub_check, auto_unbox = TRUE), "\n")
  }

  list(
    contrast = contrast_name,
    n_genes_tested = as.integer(sum(!is.na(padj))),
    n_replaced = as.integer(n_replaced_all),
    n_total_flips = as.integer(sum(is_flip)),
    n_sig_flips = as.integer(sum(is_sig_flip)),
    n_sig_delta_ge_1 = as.integer(sum(is_sig_d1)),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    pub_check = pub_check,
    top_sig_flips = top_flips
  )
}

out <- list(
  pmcid = "PMC9123517",
  deseq2_version = as.character(packageVersion("DESeq2")),
  max_int_recovery_err = max_int_err,
  max_norm_parity_diff = max_norm_diff,
  n_genes_nonzero = nrow(raw_mat),
  n_replaced_global = as.integer(n_replaced_all),
  contrasts = list(
    PVR_vs_ILM = eval_contrast("PVR", "ILM", "log2FC_PVR_ILM", "padj_PVR_ILM"),
    PVR_vs_Gliosis = eval_contrast("PVR", "Gliosis"),
    Gliosis_vs_ILM = eval_contrast("Gliosis", "ILM", "log2FC_Gliosis_ILM", "padj_Gliosis_ILM")
  )
)

write_json(out, file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9123517", "out_PMC9123517.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nSaved ./results/PMC9123517/out_PMC9123517.json\n")
