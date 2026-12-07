#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10510514)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10510514
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC10510514 (DOI: 10.1021/acsmaterialsau.3c00014)
# Journal:  ACS Materials Au (2023-07-06)
# Title:    Biomimetic Hydrogels to Model Glioblastoma Invasion and Identify
#           Invasion-Associated Therapeutic Targets
# Data:     Pre-staged GDC TCGA-GBM raw integer counts (GBM_clean.rds) +
#           cBioPortal PanCanAtlas TCGA-GBM IDH1-mutant patient exclusion list
#           (matching paper's 148 TCGA-GBM IDH1-wildtype tumors vs nontumor)
# Design:   ~ condition (tumor vs normal; rowSums >= 10 per Methods)
# Shrink:   DESeq2::lfcShrink(dds, coef="condition_tumor_vs_normal", type="apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

cat(sprintf("DESeq2=%s apeglm=%s limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

rds_path <- Sys.getenv("TCGA_GBM_RDS", file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "GBM_clean.rds"))
data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10510514"))
idh_file <- file.path(data_dir, "tcga_gbm_idh1_mut_patients.txt")

se <- readRDS(rds_path)
cts_all <- se$counts
sm <- se$sample_meta
gene_info <- se$gene_info
rownames(gene_info) <- rownames(cts_all)

idh1_mut <- if (file.exists(idh_file)) trimws(readLines(idh_file)) else character(0)

# Primary: primary_tumour (IDH1-wt) vs matched_normal
is_norm <- sm$stratum == "matched_normal"
is_prim <- sm$stratum == "primary_tumour"
is_prim_wt <- is_prim & !(sm$patient_id %in% idh1_mut)

cat(sprintf("GBM_clean.rds: %d primary_tumour (%d IDH1-wt, %d IDH1-mut), %d matched_normal\n",
            sum(is_prim), sum(is_prim_wt), sum(is_prim & !is_prim_wt), sum(is_norm)))

run_gbm <- function(keep_mask, label) {
  sub_sm <- sm[keep_mask, , drop = FALSE]
  sub_cts <- cts_all[, keep_mask, drop = FALSE]
  storage.mode(sub_cts) <- "integer"

  # Methods: "Low count numbers (<10) were discarded."
  keep_g <- rowSums(sub_cts) >= 10
  sub_cts <- sub_cts[keep_g, , drop = FALSE]

  coldata <- data.frame(
    sample = colnames(sub_cts),
    condition = factor(ifelse(sub_sm$stratum == "matched_normal", "normal", "tumor"),
                       levels = c("normal", "tumor")),
    row.names = colnames(sub_cts)
  )
  cat(sprintf("\n=== %s: %d genes x %d samples ===\n", label, nrow(sub_cts), ncol(sub_cts)))
  print(table(coldata$condition))

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = coldata, design = ~ condition)
  dds <- DESeq(dds)
  coef_name <- "condition_tumor_vs_normal"
  res_unshrunk <- results(dds, name = coef_name)

  # Buggy default lfcShrink (reads unreplaced counts)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Fixed lfcShrink (reads Cook's-replaced counts)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced <- sum(replaced_flag)

  # Comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
  dge <- DGEList(counts = sub_cts)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ condition, data = coldata)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "conditiontumor"]

  norm_cts <- counts(dds, normalized = TRUE)
  idx_hi <- which(coldata$condition == "tumor")
  idx_lo <- which(coldata$condition == "normal")
  wilcox_auc_sign <- function(g) {
    x <- norm_cts[g, idx_hi]; y <- norm_cts[g, idx_lo]
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    sign(u / (length(x) * length(y)) - 0.5)
  }

  padj <- res_unshrunk$padj
  lfc_bug <- res_buggy$log2FoldChange
  lfc_fix <- res_fixed$log2FoldChange
  delta <- lfc_fix - lfc_bug

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj < 0.05)
  sig_paper <- tested & (padj < 0.001)
  total_flips <- tested & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  sig_flips <- sig & total_flips
  sig_delta_ge_1 <- sig & (abs(delta) >= 1)

  sig_flip_idx <- which(sig_flips)
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(-abs(delta[sig_flip_idx]))]
    for (i in ord) {
      vs <- sign(voom_lfc[i])
      if (!is.na(vs) && vs != 0) {
        voom_total <- voom_total + 1L
        if (vs == sign(lfc_fix[i])) voom_fixed <- voom_fixed + 1L
      }
      ws <- wilcox_auc_sign(i)
      if (!is.na(ws) && ws != 0) {
        wilcox_total <- wilcox_total + 1L
        if (ws == sign(lfc_fix[i])) wilcox_fixed <- wilcox_fixed + 1L
      }
    }
    for (i in head(ord, 15)) {
      gid <- rownames(sub_cts)[i]
      sym <- if ("gene_name" %in% colnames(gene_info)) as.character(gene_info[gid, "gene_name"]) else gid
      top_flips[[length(top_flips) + 1]] <- list(
        gene = gid,
        symbol = sym,
        baseMean = unname(res_unshrunk$baseMean[i]),
        padj = unname(padj[i]),
        unshrunk_lfc = unname(res_unshrunk$log2FoldChange[i]),
        buggy_lfc = unname(lfc_bug[i]),
        fixed_lfc = unname(lfc_fix[i]),
        delta_lfc = unname(delta[i]),
        voom_lfc = unname(voom_lfc[i]),
        wilcox_sign = wilcox_auc_sign(i)
      )
    }
  }

  list(
    label = label,
    n_tumor = sum(coldata$condition == "tumor"),
    n_normal = sum(coldata$condition == "normal"),
    n_genes_input = nrow(sub_cts),
    n_genes_tested = sum(tested),
    n_replaced = n_replaced,
    n_total_flips = sum(total_flips),
    n_sig_flips = sum(sig_flips),
    n_sig_flips_padj001 = sum(sig_paper & total_flips),
    n_sig_delta_ge_1 = sum(sig_delta_ge_1),
    max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
    max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips
  )
}

res_wt <- run_gbm(is_prim_wt | is_norm, "TCGA_GBM_IDH1wt_primary_vs_normal")
res_all <- run_gbm(is_prim | is_norm, "TCGA_GBM_all_primary_vs_normal_sensitivity")

out <- list(
  pmcid = "PMC10510514",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    primary_idh1wt = res_wt,
    sensitivity_all_primary = res_all
  )
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(data_dir, "replay_summary.json"))
