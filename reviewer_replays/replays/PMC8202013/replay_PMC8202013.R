#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8202013)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8202013
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC8202013 (Frontiers in Immunology, 2021-05-31, doi:10.3389/fimmu.2021.666163)
# Title: Transcriptomic Signature Differences Between SARS-CoV-2 and Influenza Virus Infected Patients
# Dataset: Mendeley Data 10.17632/8wxhhykfnh.2 (rawcnt.txt: 16,670 genes x 152 samples; samples.txt)
# Design: ~ group (separate pairwise DESeq() per group pair; all 6 groups have n >= 15:
#         HLTY=27, OXY0=23, OXY1=40, TUBE.early=15, TUBE.late=25, INFL=22)
# Shrinkage: lfcShrink(dds, coef = ..., type = "apeglm") — exact published shrinkage estimator!
# R environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv(
  "DESEQ2_DATA_DIR",
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8202013")
)
cnt_path <- file.path(data_dir, "rawcnt.txt")
smp_path <- file.path(data_dir, "samples.txt")
out_json <- file.path(data_dir, "replay_result.json")

smp <- read.delim(smp_path, stringsAsFactors = FALSE, check.names = FALSE)
rownames(smp) <- smp$sample
df <- read.delim(cnt_path, stringsAsFactors = FALSE, check.names = FALSE)
genes <- as.character(df[[1]])
cnt_all <- as.matrix(df[, -1, drop = FALSE])
rownames(cnt_all) <- genes
stopifnot(all(colnames(cnt_all) %in% rownames(smp)))
smp <- smp[colnames(cnt_all), , drop = FALSE]
is_exact_int <- all(abs(cnt_all - round(cnt_all)) < 1e-6, na.rm = TRUE)
cnt_all <- round(cnt_all)
storage.mode(cnt_all) <- "integer"

cat(sprintf(
  "Loaded PMC8202013 (Mendeley 8wxhhykfnh.2): %d genes x %d samples | exact_int=%s\n",
  nrow(cnt_all), ncol(cnt_all), is_exact_int
))
print(table(smp$group))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_pairwise <- function(num_grp, ref_grp) {
  lbl <- paste0(num_grp, "_vs_", ref_grp)
  keep <- smp$group %in% c(ref_grp, num_grp)
  csub <- cnt_all[, keep, drop = FALSE]
  g <- factor(smp$group[keep], levels = c(ref_grp, num_grp))
  coldata <- data.frame(group = g, row.names = colnames(csub))

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  cf <- resultsNames(dds)[2]

  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  lfc_wald <- res_wald$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)

  rep_flag <- if ("replaceCounts" %in% assayNames(dds)) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(csub))
  }

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- tested & (padj < 0.05)
  sig01 <- tested & (padj <= 0.01)
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & (lfc_bug * lfc_fix < 0)
  flips_sig01 <- sig01 & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig05 & (delta >= 1)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ group, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, 2]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(g == num_grp)
  idx_neg <- which(g == ref_grp)

  flip_records <- list()
  lm_agree <- 0L; wc_agree <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[gi]))
      if (isTRUE(lm_ag)) lm_agree <- lm_agree + 1L
      if (isTRUE(wc_ag)) wc_agree <- wc_agree + 1L
      if (length(flip_records) < 25L) {
        flip_records[[length(flip_records) + 1L]] <- list(
          gene = rownames(csub)[gi],
          baseMean = res_wald$baseMean[gi],
          padj = padj[gi],
          lfc_wald = lfc_wald[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          abs_delta = delta[gi],
          replaced = isTRUE(rep_flag[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = isTRUE(lm_ag),
          wilcox_auc = auc,
          wilcox_agrees_fix = isTRUE(wc_ag)
        )
      }
    }
  }

  # Published cross-check (paper uses padj <= 0.01)
  pub_up01 <- sum(sig01 & lfc_bug > 0)
  pub_dn01 <- sum(sig01 & lfc_bug < 0)

  rec <- list(
    contrast = lbl,
    coef = cf,
    n_num = as.integer(sum(g == num_grp)),
    n_ref = as.integer(sum(g == ref_grp)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    n_sig_padj_001_up_bug = as.integer(pub_up01),
    n_sig_padj_001_dn_bug = as.integer(pub_dn01),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig01_flips = as.integer(sum(flips_sig01)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    voom_fixed = as.integer(lm_agree),
    voom_total = as.integer(sum(flips_sig)),
    wilcox_fixed = as.integer(wc_agree),
    wilcox_total = as.integer(sum(flips_sig)),
    top_sig_flips = flip_records
  )

  cat(sprintf(
    "%-22s | n=%2dv%2d | tested=%5d | sig01=%4d↑/%4d↓ | sig05=%5d | rep=%4d | tot_fl=%3d | sig_fl=%2d | d>=1=%2d | maxd_sig=%.4f | voom=%d/%d | auc=%d/%d\n",
    lbl, rec$n_num, rec$n_ref, rec$n_genes_tested, rec$n_sig_padj_001_up_bug, rec$n_sig_padj_001_dn_bug,
    rec$n_sig_padj_005, rec$n_replaced, rec$n_total_flips, rec$n_sig_flips,
    rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$voom_fixed, rec$voom_total,
    rec$wilcox_fixed, rec$wilcox_total
  ))
  rec
}

cat("\n=== PMC8202013 Live DESeq2 + apeglm Pairwise Replays ===\n")
pairs <- list(
  c("TUBE.early", "HLTY"),
  c("OXY1", "HLTY"),
  c("OXY0", "HLTY"),
  c("INFL", "HLTY"),
  c("TUBE.early", "INFL"),
  c("OXY1", "INFL"),
  c("OXY0", "INFL")
)

res_list <- list()
for (pr in pairs) {
  nm <- paste0(pr[1], "_vs_", pr[2])
  res_list[[nm]] <- run_pairwise(pr[1], pr[2])
}

tot_sig_flips <- sum(sapply(res_list, function(x) x$n_sig_flips))
tot_rep <- sum(sapply(res_list, function(x) x$n_replaced))
classification <- if (tot_rep == 0L) "REPLAYED_ZERO_REPLACED" else if (tot_sig_flips > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"
cat("\nOverall Classification:", classification, "| total sig05 flips across 7 contrasts:", tot_sig_flips, "\n")

out <- list(
  pmcid = "PMC8202013",
  doi = "10.3389/fimmu.2021.666163",
  dataset = "Mendeley 10.17632/8wxhhykfnh.2",
  shrinkage_type = "apeglm",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  edgeR_version = as.character(packageVersion("edgeR")),
  counts_exact_integer = is_exact_int,
  cell_counts = as.list(table(smp$group)),
  contrasts = res_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
