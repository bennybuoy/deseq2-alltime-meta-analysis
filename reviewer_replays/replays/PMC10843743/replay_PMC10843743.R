#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10843743)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10843743
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC10843743
# Title:   Multi-omic analysis of human kidney tissue identified medulla-specific
#          gene expression patterns
# Authors: Akilesh et al., Kidney International (2023)
# DOI:     10.1016/j.kint.2023.06.030 | PMCID: PMC10843743
# Accessions: GTEx v8 Kidney gene read counts (SMTS == "Kidney" & SMAFRZE == "RNASEQ":
#             85 Cortex + 4 Medulla original; 80 Cortex + 9 Medulla after PCA reassignment)
# Design:  ~ tissue (Medulla vs Cortex, ref = "Cortex")
# Filter:  >= 5 counts in >= 2 samples (verbatim from Methods)
# Shrinkage: lfcShrink(..., coef = "tissue_Medulla_vs_Cortex", type = "apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("=== Replay PMC10843743 (GTEx v8 Kidney Medulla vs Cortex) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "| apeglm:", as.character(packageVersion("apeglm")),
    "| limma:", as.character(packageVersion("limma")), "\n")

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10843743")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10843743", "replay_PMC10843743.json")

read_gct <- function(path) {
  df <- read.delim(gzfile(path), skip = 2, check.names = FALSE, stringsAsFactors = FALSE)
  # GTEx tissue GCT v1.3 exported from portal has columns: id, Name, Description, sample1, ...
  if (colnames(df)[2] == "Name" && colnames(df)[3] == "Description") {
    gids <- df$Name
    gsym <- df$Description
    mat  <- as.matrix(df[, 4:ncol(df), drop = FALSE])
  } else {
    gids <- df[[1]]
    gsym <- df[[2]]
    mat  <- as.matrix(df[, 3:ncol(df), drop = FALSE])
  }
  rownames(mat) <- gids
  storage.mode(mat) <- "integer"
  list(mat = mat, symbols = setNames(gsym, gids))
}

ctx <- read_gct(file.path(data_dir, "gtex_v8_kidney_cortex.gct.gz"))
med <- read_gct(file.path(data_dir, "gtex_v8_kidney_medulla.gct.gz"))
stopifnot(identical(rownames(ctx$mat), rownames(med$mat)))

cts_all <- cbind(ctx$mat, med$mat)
sym_map <- ctx$symbols
orig_tissue <- c(rep("Cortex", ncol(ctx$mat)), rep("Medulla", ncol(med$mat)))
md_orig <- data.frame(
  sample_id = colnames(cts_all),
  tissue = factor(orig_tissue, levels = c("Cortex", "Medulla")),
  row.names = colnames(cts_all),
  stringsAsFactors = FALSE
)

cat("Original GTEx v8 kidney samples:\n")
print(table(md_orig$tissue))

# Verbatim paper filter: >= 5 counts in >= 2 samples
keep_genes <- rowSums(cts_all >= 5) >= 2
cts_filt <- cts_all[keep_genes, , drop = FALSE]
cat("Genes passing >=5 in >=2 samples:", nrow(cts_filt), "of", nrow(cts_all), "\n")

# Step 1: Perform exact paper VST + plotPCA (default top 500 variable genes) to identify the 5 reassigned cortex->medulla samples
dds_pca <- DESeqDataSetFromMatrix(countData = cts_filt, colData = md_orig, design = ~ tissue)
vsd <- vst(dds_pca, blind = TRUE)
pca_df <- plotPCA(vsd, intgroup = "tissue", returnData = TRUE)
med_pc1_mean <- mean(pca_df$PC1[pca_df$tissue == "Medulla"])
ctx_pc1_mean <- mean(pca_df$PC1[pca_df$tissue == "Cortex"])
# Order cortex samples closest to medulla along PC1
ctx_rows <- pca_df[pca_df$tissue == "Cortex", ]
if (med_pc1_mean > ctx_pc1_mean) {
  ctx_ord <- ctx_rows[order(ctx_rows$PC1, decreasing = TRUE), ]
} else {
  ctx_ord <- ctx_rows[order(ctx_rows$PC1, decreasing = FALSE), ]
}
cat("Medulla PC1 values:", paste(round(pca_df$PC1[pca_df$tissue == "Medulla"], 2), collapse = ", "), "\n")
cat("Top 10 Cortex samples closest to Medulla on PC1:\n")
print(head(ctx_ord[, c("PC1", "PC2", "tissue")], 10))

reassigned_ids <- rownames(ctx_ord)[1:5]
md_reass <- md_orig
md_reass$tissue <- as.character(md_reass$tissue)
md_reass[reassigned_ids, "tissue"] <- "Medulla"
md_reass$tissue <- factor(md_reass$tissue, levels = c("Cortex", "Medulla"))
cat("Reassigned GTEx v8 kidney samples (paper reports 80 Cortex vs 9 Medulla):\n")
print(table(md_reass$tissue))

run_gtex <- function(md, label) {
  cat(sprintf("\n--- Running %s ---\n", label))
  dds <- DESeqDataSetFromMatrix(countData = cts_filt, colData = md, design = ~ tissue)
  dds <- DESeq(dds)

  coef_name <- "tissue_Medulla_vs_Cortex"
  stopifnot(coef_name %in% resultsNames(dds))

  res_uns <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm")

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm")

  rep_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  rep_flag[is.na(rep_flag)] <- FALSE

  tested <- !is.na(res_bug$padj)
  sig05  <- tested & (res_bug$padj < 0.05)
  sig01_lfc1_bug <- tested & (res_bug$padj < 0.01) & (abs(res_bug$log2FoldChange) > 1.0)
  sig01_lfc1_fix <- tested & (res_fix$padj < 0.01) & (abs(res_fix$log2FoldChange) > 1.0)

  lb <- res_bug$log2FoldChange
  lf <- res_fix$log2FoldChange
  lu <- res_uns$log2FoldChange
  dl <- lb - lf

  flip_all <- !is.na(lb) & !is.na(lf) & (sign(lb) * sign(lf) < 0)
  flip_sig <- sig05 & flip_all
  d_ge1_sig <- sig05 & !is.na(dl) & (abs(dl) >= 1.0)
  max_d_sig <- if (any(sig05 & !is.na(dl))) max(abs(dl[sig05]), na.rm = TRUE) else 0.0

  cat(sprintf("[%s] tested=%d | replaced=%d | total_flips=%d | sig_flips(padj<0.05)=%d | sig_d>=1=%d | max_d_sig=%.6f | DEGs(padj<0.01,|LFC|>1): bug=%d vs fix=%d\n",
              label, sum(tested), sum(rep_flag), sum(flip_all), sum(flip_sig), sum(d_ge1_sig), max_d_sig,
              sum(sig01_lfc1_bug, na.rm = TRUE), sum(sig01_lfc1_fix, na.rm = TRUE)))

  # Orthogonal limma-voom & Wilcoxon AUC
  norm_cts <- counts(dds, normalized = TRUE)
  design_m <- model.matrix(~ tissue, data = md)
  v <- limma::voom(cts_filt, design_m, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design_m))
  voom_lfc <- setNames(rep(NA_real_, nrow(cts_filt)), rownames(cts_filt))
  voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, 2]

  i_med <- which(md$tissue == "Medulla")
  i_ctx <- which(md$tissue == "Cortex")

  idx <- which(flip_sig)
  vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
  top_flips <- list()
  if (length(idx) > 0) {
    ord <- idx[order(abs(dl[idx]), decreasing = TRUE)]
    for (k in seq_along(ord)) {
      g <- ord[k]
      gid <- rownames(dds)[g]
      x1 <- as.numeric(norm_cts[g, i_med])
      x0 <- as.numeric(norm_cts[g, i_ctx])
      auc <- as.numeric(suppressWarnings(wilcox.test(x1, x0))$statistic) / (length(x1) * length(x0))
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      vv <- unname(voom_lfc[gid])
      vs <- if (!is.na(vv) && vv != 0) sign(vv) else 0
      fs <- sign(lf[g])
      if (vs != 0) { vt <- vt + 1L; if (vs == fs) vf <- vf + 1L }
      if (ws != 0) { wt <- wt + 1L; if (ws == fs) wf <- wf + 1L }
      if (k <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gid,
          symbol = unname(sym_map[gid]),
          lfc_buggy = lb[g],
          lfc_fixed = lf[g],
          lfc_unshrunk = lu[g],
          delta = dl[g],
          abs_delta = abs(dl[g]),
          padj = res_bug$padj[g],
          baseMean = res_bug$baseMean[g],
          voom_lfc = vv,
          wilcox_auc = auc
        )
      }
    }
  }
  cat(sprintf("[%s] voom_fixed=%d/%d | wilcox_fixed=%d/%d\n", label, vf, vt, wf, wt))
  if (length(top_flips) > 0) {
    for (f in top_flips[seq_len(min(10, length(top_flips)))]) {
      cat(sprintf("  %s (%s): buggy=%.4f -> fixed=%.4f (uns=%.4f, padj=%.3e, voom=%.4f, AUC=%.3f)\n",
                  f$gene, f$symbol, f$lfc_buggy, f$lfc_fixed, f$lfc_unshrunk, f$padj, f$voom_lfc, f$wilcox_auc))
    }
  }

  list(
    label = label,
    sample_sizes = as.list(table(md$tissue)),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(d_ge1_sig)),
    max_abs_delta_sig = max_d_sig,
    n_deg_padj01_lfc1_buggy = as.integer(sum(sig01_lfc1_bug, na.rm = TRUE)),
    n_deg_padj01_lfc1_fixed = as.integer(sum(sig01_lfc1_fix, na.rm = TRUE)),
    voom_fixed = vf,
    voom_total = vt,
    wilcox_fixed = wf,
    wilcox_total = wt,
    top_sig_flips = top_flips
  )
}

res_reass <- run_gtex(md_reass, "gtex_v8_kidney_reassigned_9med_vs_80ctx")
res_orig  <- run_gtex(md_orig,  "gtex_v8_kidney_original_4med_vs_85ctx")

out <- list(
  pmcid = "PMC10843743",
  primary_contrast = "Medulla_vs_Cortex_GTEx_v8_reassigned_9v80",
  design = "~ tissue",
  shrinkage_type = "apeglm",
  reassigned_sample_ids = reassigned_ids,
  reassigned_9v80 = res_reass,
  original_4v85 = res_orig
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
