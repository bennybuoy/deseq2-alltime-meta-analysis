#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7612252)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7612252
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC7612252 (Leukemia, 2020-06-26, doi:10.1038/s41375-020-0943-5)
# Title: Requirement for LIM kinases in acute myeloid leukemia
# Dataset: TCGA-LAML raw integer gene counts (LAML_clean.rds: 60,660 genes x 151 primary AML tumors)
#          + GDC TCGA-LAML survival metadata (gdc_laml_clinical.json)
# Design: ~ LIMK1 (ref = "low"; top 10% LIMK1-high [n=13] vs bottom 10% LIMK1-low [n=13] among
#         survival-annotated AML patients, matching exact R script in Suppl_Methods_and_Figures.pdf)
# Shrinkage: lfcShrink(dds, coef = "LIMK1_high_vs_low", type = "apeglm") — exact published estimator!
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
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7612252")
)
tcga_rds <- Sys.getenv(
  "TCGA_LAML_RDS",
  unset = file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "LAML_clean.rds")
)
clin_json <- file.path(data_dir, "gdc_laml_clinical.json")
out_json <- file.path(data_dir, "replay_result.json")

obj <- readRDS(tcga_rds)
cnt_all <- obj$counts
smeta <- obj$sample_meta
ginfo <- obj$gene_info
stopifnot(nrow(cnt_all) == nrow(ginfo), ncol(cnt_all) == nrow(smeta))
storage.mode(cnt_all) <- "integer"

# Map LIMK1 (ENSG00000106683) and key paper validation genes
limk1_idx <- which(ginfo$gene_name == "LIMK1")[1]
stopifnot(!is.na(limk1_idx))
cat(sprintf("Loaded TCGA-LAML: %d genes x %d samples | LIMK1=%s\n",
            nrow(cnt_all), ncol(cnt_all), ginfo$gene_id[limk1_idx]))

# Compute CPM across all 151 samples for LIMK1 ranking & expression filter
cpm_all <- edgeR::cpm(cnt_all)
limk1_expr <- cpm_all[limk1_idx, ]

# Identify survival-annotated patients from GDC clinical JSON (paper had n=132 with survival)
surv_pids <- character(0)
if (file.exists(clin_json)) {
  cj <- fromJSON(clin_json, simplifyVector = FALSE)
  for (h in cj$data$hits) {
    pid <- h$submitter_id
    dtd <- if (!is.null(h$demographic)) h$demographic$days_to_death else NULL
    dtf <- if (!is.null(h$diagnoses) && length(h$diagnoses) > 0) h$diagnoses[[1]]$days_to_last_follow_up else NULL
    has_t <- (!is.null(dtd) && is.numeric(dtd) && dtd >= 0) || (!is.null(dtf) && is.numeric(dtf) && dtf >= 0)
    if (isTRUE(has_t)) surv_pids <- c(surv_pids, pid)
  }
}
idx_surv <- which(smeta$patient_id %in% surv_pids)
cat(sprintf("Survival-annotated patients in LAML_clean.rds: %d / %d (paper reports n=132)\n",
            length(idx_surv), nrow(smeta)))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_limk1_split <- function(pool_idx, n_per_tail, label) {
  ord <- pool_idx[order(limk1_expr[pool_idx])]
  low_idx <- head(ord, n_per_tail)
  high_idx <- tail(ord, n_per_tail)
  sel <- c(low_idx, high_idx)

  csub <- cnt_all[, sel, drop = FALSE]
  # Paper filter: mean expression > 0.41 TPM (approximated by mean CPM > 0.41 on the 26 samples)
  keep_g <- rowMeans(edgeR::cpm(csub)) > 0.41
  csub <- csub[keep_g, , drop = FALSE]
  gnames <- ginfo$gene_name[keep_g]
  names(gnames) <- rownames(csub)

  coldata <- data.frame(
    LIMK1 = factor(c(rep("low", n_per_tail), rep("high", n_per_tail)), levels = c("low", "high")),
    row.names = colnames(csub)
  )

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ LIMK1)
  dds$LIMK1 <- relevel(dds$LIMK1, ref = "low")
  dds <- DESeq(dds, quiet = TRUE)
  cf <- "LIMK1_high_vs_low"
  stopifnot(cf %in% resultsNames(dds))

  res_wald <- results(dds, name = cf, alpha = 0.01)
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
  sig01 <- tested & (padj < 0.01)
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & (lfc_bug * lfc_fix < 0)
  flips_sig01 <- sig01 & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig05 & (delta >= 1)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ LIMK1, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, "LIMK1high"]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(coldata$LIMK1 == "high")
  idx_neg <- which(coldata$LIMK1 == "low")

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
          gene_id = rownames(csub)[gi],
          gene = unname(gnames[gi]),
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

  # Published marker genes check (HOXA9, HOXA10, HOXB2, LSP1, PAQR8, LIMK1)
  marker_check <- list()
  for (mk in c("LIMK1", "HOXA9", "HOXA10", "HOXB2", "LSP1", "PAQR8")) {
    gi <- which(gnames == mk)[1]
    if (!is.na(gi)) {
      marker_check[[mk]] <- list(
        padj = padj[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi])
      )
    }
  }

  rec <- list(
    label = label,
    contrast = cf,
    n_pool = as.integer(length(pool_idx)),
    n_high = as.integer(n_per_tail),
    n_low = as.integer(n_per_tail),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(csub)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    n_sig_padj_001 = as.integer(sum(sig01)),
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
    top_sig_flips = flip_records,
    marker_check = marker_check
  )
  cat(sprintf(
    "%-28s | n=%2dv%2d | tested=%5d | sig05=%4d (sig01=%4d) | rep=%4d | tot_fl=%3d | sig_fl=%2d | d>=1=%3d | maxd_sig=%.4f | voom=%d/%d | auc=%d/%d\n",
    label, n_per_tail, n_per_tail, rec$n_genes_tested, rec$n_sig_padj_005, rec$n_sig_padj_001,
    rec$n_replaced, rec$n_total_flips, rec$n_sig_flips, rec$n_sig_delta_ge_1,
    rec$max_abs_delta_sig, rec$voom_fixed, rec$voom_total, rec$wilcox_fixed, rec$wilcox_total
  ))
  rec
}

cat("\n=== PMC7612252 (TCGA-LAML) Live DESeq2 + apeglm Replay ===\n")
r_surv13 <- run_limk1_split(idx_surv, 13L, "primary_surv_top10pct_13v13")
r_all15 <- run_limk1_split(seq_len(ncol(cnt_all)), 15L, "sensitivity_all151_top10pct_15v15")

models <- list(
  primary_surv_top10pct_13v13 = r_surv13,
  sensitivity_all151_top10pct_15v15 = r_all15
)

classification <- if (r_surv13$n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (r_surv13$n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else {
  "REPLAYED_SHIFT_ONLY"
}
cat("\nPrimary Classification:", classification, "\n")

out <- list(
  pmcid = "PMC7612252",
  doi = "10.1038/s41375-020-0943-5",
  dataset = "TCGA-LAML (LAML_clean.rds)",
  shrinkage_type = "apeglm",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  edgeR_version = as.character(packageVersion("edgeR")),
  models = models
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
