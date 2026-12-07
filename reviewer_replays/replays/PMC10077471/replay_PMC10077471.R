#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10077471)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10077471
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-Replacement Replay Script
# Paper:   PMC10077471 (JCI Insight, 2023-03-08)
# DOI:     10.1172/jci.insight.156657
# Title:   mTOR inhibition overcomes RSK3-mediated resistance to BET inhibitors
#          in small cell lung cancer
# Data:    GEO GSE155923 (25 featureCounts raw integer count files, SCLC PDX)
# Arms:    Vehicle (n=7), NHWD870+Everolimus (n=7), Everolimus (n=6), NHWD870 (n=5)
# Design:  ~ treatment (ref = "Vehicle"), 14/25 samples in n>=7 cells
# Filter:  rowSums(counts(dds)) >= 1 (lcdb-wf default); sensitivity >= 10
# Shrink:  lfcShrink(dds, coef = ..., type = "apeglm") for all 3 arms vs Vehicle
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10077471")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10077471_out.json")

# 1. Parse metadata from GSE155923 series matrix
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE155923_sm.txt.gz")))
parse_sm <- function(prefix) {
  line <- sm_lines[grep(paste0("^", prefix, "\t"), sm_lines)[1]]
  gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
}
gsms <- parse_sm("!Sample_geo_accession")
titles <- parse_sm("!Sample_title")
treat_line <- sm_lines[grep('^!Sample_characteristics_ch1\t"treatment type:', sm_lines)[1]]
treats_raw <- gsub('^"treatment type: |"$', "", strsplit(treat_line, "\t")[[1]][-1])
treats <- gsub("\\+", "_", treats_raw)

meta <- data.frame(
  GSM = gsms,
  title = titles,
  treatment_raw = treats_raw,
  treatment = factor(treats, levels = c("Vehicle", "NHWD870", "Everolimus", "NHWD870_Everolimus")),
  stringsAsFactors = FALSE
)
rownames(meta) <- meta$GSM

# 2. Load 25 featureCounts raw count files
raw_files <- list.files(file.path(data_dir, "raw"), pattern = "_raw_counts\\.txt\\.gz$", full.names = TRUE)
file_gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(raw_files))
names(raw_files) <- file_gsm
stopifnot(all(meta$GSM %in% names(raw_files)))

cnt_list <- lapply(meta$GSM, function(g) {
  df <- read.delim(gzfile(raw_files[[g]]), comment.char = "#", header = TRUE,
                   check.names = FALSE, stringsAsFactors = FALSE)
  v <- as.integer(df[[7]])
  names(v) <- df[[1]]
  v
})
genes <- names(cnt_list[[1]])
stopifnot(all(vapply(cnt_list, function(v) identical(names(v), genes), logical(1))))
count_mat <- do.call(cbind, cnt_list)
colnames(count_mat) <- meta$GSM

cat(sprintf("PMC10077471 loaded: %d genes x %d samples (%s)\n",
            nrow(count_mat), ncol(count_mat),
            paste(names(table(meta$treatment)), as.integer(table(meta$treatment)), sep = "=", collapse = ", ")))

# Helper to audit one fitted dds across all 3 contrasts vs Vehicle
run_audit <- function(cmat, mdf, min_rowsum = 1L) {
  dds <- DESeqDataSetFromMatrix(countData = cmat, colData = mdf, design = ~ treatment)
  dds <- dds[rowSums(counts(dds)) >= min_rowsum, ]
  dds <- DESeq(dds)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replaced <- sum(replaced_flag)

  design_mat <- model.matrix(~ treatment, data = mdf)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  norm_cnt <- counts(dds, normalized = TRUE)

  coef_names <- resultsNames(dds)[-1]
  contrasts_out <- list()

  for (cname in coef_names) {
    arm <- sub("^treatment_(.*)_vs_Vehicle$", "\\1", cname)
    res_unsh <- results(dds, name = cname)
    res_bug <- lfcShrink(dds, coef = cname, type = "apeglm", quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = cname, type = "apeglm", quiet = TRUE)

    lfc_bug <- res_bug$log2FoldChange
    lfc_fix <- res_fix$log2FoldChange
    lfc_unsh <- res_unsh$log2FoldChange
    padj_v <- res_unsh$padj
    bmean_v <- res_unsh$baseMean
    gnames <- rownames(dds)

    valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
    sig05 <- !is.na(padj_v) & padj_v < 0.05
    is_flip <- valid & (lfc_bug * lfc_fix < 0)
    sig_flip_idx <- which(is_flip & sig05)
    delta <- abs(lfc_fix - lfc_bug)

    vcol <- paste0("treatment", arm)
    voom_lfc <- fit$coefficients[, vcol]
    idx_treat <- which(mdf$treatment == arm)
    idx_ref <- which(mdf$treatment == "Vehicle")

    calc_auc <- function(g) {
      x <- norm_cnt[g, idx_treat]
      y <- norm_cnt[g, idx_ref]
      r <- rank(c(x, y))
      u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
      u / (length(x) * length(y))
    }

    top_flips <- list()
    voom_fixed <- 0L
    voom_total <- 0L
    wilcox_fixed <- 0L
    wilcox_total <- 0L

    if (length(sig_flip_idx) > 0) {
      ord <- sig_flip_idx[order(delta[sig_flip_idx], decreasing = TRUE)]
      for (i in ord) {
        g <- gnames[i]
        vl <- unname(voom_lfc[g])
        auc <- calc_auc(g)
        ag_voom <- !is.na(vl) && (sign(vl) == sign(lfc_fix[i]))
        ag_wilcox <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[i]))
        voom_total <- voom_total + 1L
        if (ag_voom) voom_fixed <- voom_fixed + 1L
        if (auc != 0.5) {
          wilcox_total <- wilcox_total + 1L
          if (ag_wilcox) wilcox_fixed <- wilcox_fixed + 1L
        }
        if (length(top_flips) < 25) {
          top_flips[[length(top_flips) + 1]] <- list(
            gene = g,
            baseMean = round(bmean_v[i], 2),
            padj = signif(padj_v[i], 4),
            lfc_unshrunk = round(lfc_unsh[i], 4),
            lfc_buggy = round(lfc_bug[i], 4),
            lfc_fixed = round(lfc_fix[i], 4),
            delta_lfc = round(delta[i], 4),
            voom_lfc = round(vl, 4),
            wilcox_auc = round(auc, 4),
            agrees_voom = ag_voom,
            agrees_wilcox = ag_wilcox,
            replaced = isTRUE(replaced_flag[i])
          )
        }
      }
    }

    contrasts_out[[cname]] <- list(
      contrast = cname,
      arm = arm,
      n_arm = length(idx_treat),
      n_vehicle = length(idx_ref),
      n_genes_filtered = nrow(dds),
      n_genes_tested = sum(valid),
      n_replaced = n_replaced,
      n_deg_padj05 = sum(sig05),
      n_total_flips = sum(is_flip),
      n_sig_flips = length(sig_flip_idx),
      n_sig_delta_ge_1 = sum(sig05 & valid & delta >= 1.0),
      max_abs_delta_sig = round(max(c(0, delta[sig05 & valid])), 4),
      max_abs_delta_all = round(max(c(0, delta[valid])), 4),
      voom_fixed = voom_fixed,
      voom_total = voom_total,
      wilcox_fixed = wilcox_fixed,
      wilcox_total = wilcox_total,
      top_sig_flips = top_flips
    )
    cat(sprintf("  [minSum=%d] %s: tested=%d replaced=%d deg05=%d flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
                min_rowsum, cname, sum(valid), n_replaced, sum(sig05), sum(is_flip), length(sig_flip_idx),
                sum(sig05 & valid & delta >= 1.0), max(c(0, delta[sig05 & valid])),
                voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  }
  contrasts_out
}

primary_res <- run_audit(count_mat, meta, min_rowsum = 1L)
sens10_res <- run_audit(count_mat, meta, min_rowsum = 10L)

out <- list(
  pmcid = "PMC10077471",
  doi = "10.1172/jci.insight.156657",
  accession = "GSE155923",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ treatment",
  n_samples = ncol(count_mat),
  group_sizes = as.list(as.integer(table(meta$treatment))),
  group_names = names(table(meta$treatment)),
  primary_minSum1 = primary_res,
  sensitivity_minSum10 = sens10_res
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("PMC10077471 DONE.\n")
