#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9038541)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9038541
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC9038541 (iScience, 2022-04-01, doi:10.1016/j.isci.2022.104184)
# Title: Combined metabolomic and transcriptomic profiling approaches reveal the cardiac response to high-fat diet
# Dataset: GEO GSE198546 (GSE198546_RAW.tar: 20 mouse ventricular heart samples, exon-level featureCounts summed to 48,005 genes)
# Design: ~ diet (primary HFD [PA, n=8 excl. PCA outliers PA-F4 & PA-F5] vs Chow [n=10]; plus sensitivity all-20 & ~ sex + diet)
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
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9038541")
)
tar_path <- file.path(data_dir, "GSE198546_RAW.tar")
ext_dir <- file.path(data_dir, "raw_extracted")
out_json <- file.path(data_dir, "replay_result.json")

if (!dir.exists(ext_dir) || length(list.files(ext_dir, pattern = "\\.counts\\.txt\\.gz$")) < 20L) {
  dir.create(ext_dir, showWarnings = FALSE, recursive = TRUE)
  untar(tar_path, exdir = ext_dir)
}

files <- sort(list.files(ext_dir, pattern = "\\.counts\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(files) == 20L)

# Aggregate exon-level featureCounts rows to gene-level integer counts
# Note: 19 files are exon-level (48,005 IDs incl. '+' merged overlapping exons) while
# Chow-M4 is gene-level (49,315 single Ensembl IDs); take exact 46,465 shared single-gene IDs.
cnt_list <- list()
for (i in seq_along(files)) {
  df <- read.delim(gzfile(files[i]), stringsAsFactors = FALSE, check.names = FALSE)
  sname <- colnames(df)[7]
  agg <- tapply(as.integer(df[[7]]), df[[1]], sum)
  cnt_list[[sname]] <- agg
}
gene_ids <- sort(Reduce(intersect, lapply(cnt_list, names)))
cnt_all <- do.call(cbind, lapply(cnt_list, function(v) as.integer(v[gene_ids])))
rownames(cnt_all) <- gene_ids
stopifnot(!any(is.na(cnt_all)))
storage.mode(cnt_all) <- "integer"

meta_all <- data.frame(
  sample = colnames(cnt_all),
  diet = factor(ifelse(grepl("^PA-", colnames(cnt_all)), "HFD", "Chow"), levels = c("Chow", "HFD")),
  sex = factor(ifelse(grepl("-(F)[0-9]+$", colnames(cnt_all)), "F", "M"), levels = c("M", "F")),
  stringsAsFactors = FALSE,
  row.names = colnames(cnt_all)
)

cat(sprintf("Loaded GSE198546: %d genes x %d samples\n", nrow(cnt_all), ncol(cnt_all)))
print(table(meta_all$diet, meta_all$sex))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_model <- function(keep_samples, design_formula, label) {
  csub <- cnt_all[, keep_samples, drop = FALSE]
  m <- meta_all[keep_samples, , drop = FALSE]
  # Paper filter: genes with > 10 counts
  csub <- csub[rowSums(csub) > 10L, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = m, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  cf <- "diet_HFD_vs_Chow"
  stopifnot(cf %in% resultsNames(dds))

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
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig05 & (delta >= 1)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(design_formula, data = m)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, "dietHFD"]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(m$diet == "HFD")
  idx_neg <- which(m$diet == "Chow")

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

  # Top shifted padj<0.05 genes
  top_shifts <- list()
  si <- which(sig05 & delta > 0.1)
  si <- si[order(-delta[si])]
  for (gi in head(si, 10)) {
    auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
    top_shifts[[length(top_shifts) + 1L]] <- list(
      gene = rownames(csub)[gi],
      padj = padj[gi],
      lfc_wald = lfc_wald[gi],
      lfc_bug = lfc_bug[gi],
      lfc_fix = lfc_fix[gi],
      abs_delta = delta[gi],
      replaced = isTRUE(rep_flag[gi]),
      limma_lfc = unname(lm_lfc[gi]),
      wilcox_auc = auc,
      sign_flip = isTRUE(lfc_bug[gi] * lfc_fix[gi] < 0)
    )
  }

  rec <- list(
    label = label,
    design = paste(deparse(design_formula), collapse = ""),
    contrast = cf,
    n_hfd = as.integer(sum(m$diet == "HFD")),
    n_chow = as.integer(sum(m$diet == "Chow")),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(csub)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    n_sig_padj_005_up_bug = as.integer(sum(sig05 & lfc_bug > 0)),
    n_sig_padj_005_dn_bug = as.integer(sum(sig05 & lfc_bug < 0)),
    n_deg_lfc1_padj005_up = as.integer(sum(sig05 & lfc_bug >= 1)),
    n_deg_lfc1_padj005_dn = as.integer(sum(sig05 & lfc_bug <= -1)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    voom_fixed = as.integer(lm_agree),
    voom_total = as.integer(sum(flips_sig)),
    wilcox_fixed = as.integer(wc_agree),
    wilcox_total = as.integer(sum(flips_sig)),
    top_sig_flips = flip_records,
    top_shifted_sig_genes = top_shifts
  )
  cat(sprintf(
    "%-26s | n=%2dv%2d | repl=%2d | tested=%5d | sig05=%3d (%3d↑/%3d↓) | rep=%3d | tot_fl=%2d | sig_fl=%2d | d>=1=%2d | maxd_sig=%.4f | maxd_all=%.4f | voom=%d/%d | auc=%d/%d\n",
    label, rec$n_hfd, rec$n_chow, rec$n_replaceable_samples, rec$n_genes_tested,
    rec$n_sig_padj_005, rec$n_sig_padj_005_up_bug, rec$n_sig_padj_005_dn_bug,
    rec$n_replaced, rec$n_total_flips, rec$n_sig_flips, rec$n_sig_delta_ge_1,
    rec$max_abs_delta_sig, rec$max_abs_delta_all, rec$voom_fixed, rec$voom_total,
    rec$wilcox_fixed, rec$wilcox_total
  ))
  rec
}

cat("\n=== PMC9038541 (GSE198546) Live DESeq2 + apeglm Replay ===\n")
keep_18 <- setdiff(colnames(cnt_all), c("PA-F4", "PA-F5"))
r_prim <- run_model(keep_18, ~ diet, "primary_18_HFD_vs_Chow")
r_all20 <- run_model(colnames(cnt_all), ~ diet, "sensitivity_20_HFD_vs_Chow")
r_sex18 <- run_model(keep_18, ~ sex + diet, "sensitivity_18_sex_plus_diet")

res_list <- list(
  primary_18_HFD_vs_Chow = r_prim,
  sensitivity_20_HFD_vs_Chow = r_all20,
  sensitivity_18_sex_plus_diet = r_sex18
)

classification <- if (r_prim$n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (r_prim$n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else {
  "REPLAYED_SHIFT_ONLY"
}
cat("\nPrimary Classification (18 samples ~ diet):", classification, "\n")

out <- list(
  pmcid = "PMC9038541",
  doi = "10.1016/j.isci.2022.104184",
  gse = "GSE198546",
  shrinkage_type = "apeglm",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  edgeR_version = as.character(packageVersion("edgeR")),
  models = res_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
