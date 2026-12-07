#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13640461)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13640461
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement replay for PMC13640461
# Paper: "Blood eosinophils as predictors of asthma exacerbations in adults:
#         converging evidence from mendelian randomization, single-cell transcriptomics,
#         and a two-center longitudinal cohort"
#        Frontiers in Immunology (Sep 2026), DOI: 10.3389/fimmu.2026.1927894
# Data:  GEO GSE248688 (GSM7918803, GSM7918804 control; GSM7918844, GSM7918845 asthma)
#        QC: 200 <= nFeature <= 5000, nCount <= 20000, pct_mt <= 20%; canonical marker
#        PBMC annotation; 4 random pseudo-replicates per GSM (seed = 42) => 8 vs 8 pseudo-donors.
# Design: ~ group (Asthma n=8 vs Control n=8 pseudo-donors per cell type)
# Methods: DESeq2 + lfcShrink(type = "apeglm"), |log2FC| > 1 & BH padj < 0.05.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13640461")
out_json <- file.path(data_dir, "replay_PMC13640461_results.json")

meta <- read.table(file.path(data_dir, "pseudobulk_meta.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(meta) <- meta$sample
meta$group <- factor(meta$group, levels = c("Control", "Asthma"))
case_mask <- meta$group == "Asthma"

# Paper's Tier 1 structural blacklist regex (IG/TCR, histones, HBB/HBA, MT-, RP[SL], XIST, MALAT1/NEAT1)
is_blacklisted <- function(genes) {
  grepl("^(MT-|RPL|RPS|IGH|IGK|IGL|TRAV|TRBV|TRGV|TRDV|HIST|H1-|H2A|H2B|H3C|H4C|HB[ABDEGMQZ]|XIST$|MALAT1$|NEAT1$|UTY$|DDX3Y$|USP9Y$|KDM5D$|RPS4Y1$|ZFY$|EIF1AY$)", genes)
}

compute_wilcox_auc <- function(norm_mat, grp_bool) {
  n1 <- sum(grp_bool)
  n0 <- sum(!grp_bool)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[grp_bool]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

cell_types <- c("CD14_Mono", "Naive_CD4_T", "Mem_CD4_T", "CD8_T", "cDC2", "CD16_Mono", "pDC", "NK", "Naive_B", "Platelet", "All_PBMC")

results_list <- list()

for (ct in cell_types) {
  tsv <- file.path(data_dir, paste0("pb_", ct, ".tsv"))
  dt <- fread(tsv, data.table = FALSE)
  genes <- dt[[1]]
  cnt <- as.matrix(dt[, -1, drop = FALSE])
  rownames(cnt) <- genes
  cnt <- cnt[, rownames(meta), drop = FALSE]
  storage.mode(cnt) <- "integer"

  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = meta, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "group_Asthma_vs_Control"
  res_unshrunk <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  # Orthogonal 1: limma-voom
  dge <- DGEList(counts = cnt)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ group, data = meta)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  limma_lfc <- fit$coefficients[, 2]

  # Orthogonal 2: Wilcoxon AUC on normalized counts
  norm_raw <- counts(dds, normalized = TRUE)
  auc_raw <- compute_wilcox_auc(norm_raw, case_mask)
  auc_sign <- ifelse(auc_raw > 0.5, 1, ifelse(auc_raw < 0.5, -1, 0))

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_raw <- res_unshrunk$log2FoldChange
  padj <- res_unshrunk$padj
  replaced <- if ("replace" %in% colnames(mcols(dds))) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(cnt))
  replaced[is.na(replaced)] <- FALSE

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- valid & !is.na(padj) & (padj < 0.05)
  delta <- abs(lfc_bug - lfc_fix)

  flip_all <- valid & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  flip_sig <- sig & flip_all
  bl <- is_blacklisted(rownames(cnt))
  flip_sig_nonbl <- flip_sig & (!bl)

  # Agreement on significant flips (and on all significant genes)
  limma_agree_bug_sig <- if (any(sig)) mean(sign(lfc_bug[sig]) == sign(limma_lfc[sig]), na.rm = TRUE) else NA
  limma_agree_fix_sig <- if (any(sig)) mean(sign(lfc_fix[sig]) == sign(limma_lfc[sig]), na.rm = TRUE) else NA
  auc_agree_bug_sig <- if (any(sig)) mean(sign(lfc_bug[sig]) == auc_sign[sig], na.rm = TRUE) else NA
  auc_agree_fix_sig <- if (any(sig)) mean(sign(lfc_fix[sig]) == auc_sign[sig], na.rm = TRUE) else NA

  limma_agree_fix_flips <- if (any(flip_sig)) mean(sign(lfc_fix[flip_sig]) == sign(limma_lfc[flip_sig]), na.rm = TRUE) else NA
  auc_agree_fix_flips <- if (any(flip_sig)) mean(sign(lfc_fix[flip_sig]) == auc_sign[flip_sig], na.rm = TRUE) else NA

  cat(sprintf("\n[%s] tested=%d | rep=%d | sig05=%d (deg_|lfc|>1=%d) | flips_all=%d | flips_sig=%d (non-BL=%d) | sig_d>=1=%d | maxD_sig=%.3f | maxD_all=%.3f | limma_fix_on_flips=%s | auc_fix_on_flips=%s\n",
              ct, nrow(cnt), sum(replaced), sum(sig), sum(sig & abs(lfc_bug) > 1),
              sum(flip_all), sum(flip_sig), sum(flip_sig_nonbl), sum(sig & delta >= 1.0),
              if (any(sig)) max(delta[sig]) else 0,
              if (any(valid)) max(delta[valid]) else 0,
              ifelse(is.na(limma_agree_fix_flips), "NA", sprintf("%.3f", limma_agree_fix_flips)),
              ifelse(is.na(auc_agree_fix_flips), "NA", sprintf("%.3f", auc_agree_fix_flips))))

  top_flips <- list()
  if (any(flip_sig)) {
    idx <- which(flip_sig)
    idx <- idx[order(-delta[idx])]
    for (i in head(idx, 10)) {
      g <- rownames(cnt)[i]
      cat(sprintf("   FLIP %s (BL=%s): padj=%.3g | bug=%+.3f ❌ vs fix=%+.3f ✅ (raw=%+.3f) | |Δ|=%.3f | limma=%+.3f | AUC=%.3f\n",
                  g, bl[i], padj[i], lfc_bug[i], lfc_fix[i], lfc_raw[i], delta[i], limma_lfc[i], auc_raw[i]))
      top_flips[[length(top_flips) + 1]] <- list(
        gene = g,
        blacklisted_tier1 = unname(bl[i]),
        baseMean = unname(res_unshrunk$baseMean[i]),
        padj = unname(padj[i]),
        lfc_unshrunk = unname(lfc_raw[i]),
        lfc_bug = unname(lfc_bug[i]),
        lfc_fix = unname(lfc_fix[i]),
        abs_delta = unname(delta[i]),
        direction_label = sprintf("bug=%+.3f ❌ vs fix=%+.3f ✅", lfc_bug[i], lfc_fix[i]),
        limma_voom_lfc = unname(limma_lfc[i]),
        limma_agrees_with = ifelse(sign(limma_lfc[i]) == sign(lfc_fix[i]), "fixed", "buggy"),
        wilcox_auc = unname(auc_raw[i]),
        wilcox_agrees_with = ifelse(auc_sign[i] == sign(lfc_fix[i]), "fixed", ifelse(auc_sign[i] == sign(lfc_bug[i]), "buggy", "tie")),
        raw_asthma_counts = unname(as.integer(cnt[i, case_mask])),
        raw_control_counts = unname(as.integer(cnt[i, !case_mask]))
      )
    }
  }

  results_list[[ct]] <- list(
    cell_type = ct,
    n_case = 8,
    n_ctrl = 8,
    n_genes_tested = nrow(cnt),
    n_replaceable_samples = sum(dds$replaceable),
    n_replaced = sum(replaced),
    n_sig_padj05 = sum(sig),
    n_sig_deg_lfc1_bug = sum(sig & abs(lfc_bug) > 1),
    n_sig_deg_lfc1_fix = sum(sig & abs(lfc_fix) > 1),
    n_total_flips = sum(flip_all),
    n_sig_flips = sum(flip_sig),
    n_sig_flips_non_blacklist = sum(flip_sig_nonbl),
    n_sig_delta_ge_1 = sum(sig & delta >= 1.0),
    max_abs_delta_sig = if (any(sig)) max(delta[sig]) else 0,
    max_abs_delta_all = if (any(valid)) max(delta[valid]) else 0,
    limma_voom_agree_bug_sig = limma_agree_bug_sig,
    limma_voom_agree_fix_sig = limma_agree_fix_sig,
    wilcox_auc_agree_bug_sig = auc_agree_bug_sig,
    wilcox_auc_agree_fix_sig = auc_agree_fix_sig,
    limma_agree_fix_on_sig_flips = limma_agree_fix_flips,
    wilcox_agree_fix_on_sig_flips = auc_agree_fix_flips,
    top_sig_flips = top_flips
  )
}

out <- list(
  pmcid = "PMC13640461",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  cell_types = results_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, pretty = TRUE, auto_unbox = TRUE)
cat("\nSaved results to:", out_json, "\n")
