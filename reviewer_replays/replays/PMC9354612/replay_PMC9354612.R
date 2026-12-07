#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9354612)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9354612
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC9354612 (DOI: 10.3389/fcimb.2022.922522)
# Journal:  Frontiers in Cellular and Infection Microbiology (2022-07-22)
# Title:    Host Transcriptome Changes in Multibacillary Leprosy Patients
#           Treated With Multidrug Therapy
# Data:     EMBL-EBI ArrayExpress E-MTAB-11605 (raw_counts.txt, E-MTAB-11605.sdrf.txt)
# SPECIAL:  Authors explicitly set sfType="poscounts" AND minReplicatesForReplace=3
#           in DESeq2 (v1.24.0), lowering Cook's replacement threshold from 7 to 3!
# Cohort:   CH batch between-individual comparisons:
#           (1) Before MDT: 3 responders vs 4 non-responders (N=7)
#           (2) After MDT:  3 responders vs 4 non-responders (N=7)
# Design:   ~ responder (minReplicatesForReplace=3, sfType="poscounts", rowSums>=60)
# Shrink:   DESeq2::lfcShrink(..., type="apeglm")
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

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9354612"))
cnt_df <- read.delim(file.path(data_dir, "raw_counts.txt"), row.names = 1, check.names = FALSE)
sdrf <- read.delim(file.path(data_dir, "E-MTAB-11605.sdrf.txt"), check.names = FALSE)

# Deduplicate SDRF by Source Name
meta <- unique(sdrf[, c("Source Name",
                        "Characteristics[batch]",
                        "Characteristics[sampling time point]",
                        "Characteristics[response to treatment]")])
colnames(meta) <- c("sample", "batch", "timepoint", "response")
rownames(meta) <- meta$sample
meta <- meta[colnames(cnt_df), , drop = FALSE]
stopifnot(all(rownames(meta) == colnames(cnt_df)))

cts_all <- as.matrix(cnt_df)
storage.mode(cts_all) <- "integer"

# Global prefilter per Methods: "after filtering out lowly expressed genes with less than 60 counts across all samples"
cts_filt <- cts_all[rowSums(cts_all) >= 60, , drop = FALSE]
cat(sprintf("Global genes after rowSums>=60: %d\n", nrow(cts_filt)))

run_contrast <- function(sub_meta, label, min_rep = 3) {
  sub_cts <- cts_filt[, rownames(sub_meta), drop = FALSE]
  # Drop zero-variance all-zero rows in subset if any
  sub_cts <- sub_cts[rowSums(sub_cts) > 0, , drop = FALSE]
  sub_meta$responder <- factor(ifelse(sub_meta$response == "responder", "R", "NR"), levels = c("NR", "R"))
  cat(sprintf("\n--- %s (minReplicatesForReplace=%d) ---\n", label, min_rep))
  print(table(sub_meta$responder))

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = sub_meta, design = ~ responder)
  dds <- DESeq(dds, sfType = "poscounts", minReplicatesForReplace = min_rep)
  coef_name <- "responder_R_vs_NR"
  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced <- sum(replaced_flag)

  # Comparators
  dge <- DGEList(counts = sub_cts)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ responder, data = sub_meta)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "responderR"]

  norm_cts <- counts(dds, normalized = TRUE)
  idx_hi <- which(sub_meta$responder == "R")
  idx_lo <- which(sub_meta$responder == "NR")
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
  sig01 <- tested & (padj < 0.1)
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
      top_flips[[length(top_flips) + 1]] <- list(
        gene = rownames(sub_cts)[i],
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
    minReplicatesForReplace = min_rep,
    n_samples = nrow(sub_meta),
    n_R = sum(sub_meta$responder == "R"),
    n_NR = sum(sub_meta$responder == "NR"),
    n_genes_tested = sum(tested),
    n_replaced = n_replaced,
    n_total_flips = sum(total_flips),
    n_sig_flips = sum(sig_flips),
    n_sig_flips_padj01 = sum(sig01 & total_flips),
    n_sig_delta_ge_1 = sum(sig_delta_ge_1),
    max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
    max_abs_delta_sig01 = if (any(sig01)) max(abs(delta[sig01])) else 0,
    max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips
  )
}

ch_before <- meta[meta$batch == "CH" & meta$timepoint == "before multi-drug therapy", ]
ch_after  <- meta[meta$batch == "CH" & meta$timepoint == "after multi-drug therapy", ]

res_before_min3 <- run_contrast(ch_before, "CH_before_MDT_R_vs_NR (minRep=3)", min_rep = 3)
res_after_min3  <- run_contrast(ch_after,  "CH_after_MDT_R_vs_NR (minRep=3)",  min_rep = 3)
# Control check under default minReplicatesForReplace=7 (confirming 0 replacements without custom threshold)
res_before_min7 <- run_contrast(ch_before, "CH_before_MDT_R_vs_NR (default minRep=7 counterfactual)", min_rep = 7)

out <- list(
  pmcid = "PMC9354612",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    before_mdt_min3 = res_before_min3,
    after_mdt_min3  = res_after_min3,
    before_mdt_min7_control = res_before_min7
  )
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(data_dir, "replay_summary.json"))
