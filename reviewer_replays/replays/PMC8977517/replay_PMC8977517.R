#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8977517)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8977517
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 Cook's-Replacement Split-Brain Audit — Standalone Replay
# PMCID:      PMC8977517
# DOI:        10.1016/j.celrep.2022.110714
# Journal:    Cell Reports (2022-04-04)
# Title:      Humanized mice reveal a macrophage-enriched gene signature defining
#             human lung tissue protection during SARS-CoV-2 infection (Kenney et al., 2022)
# Accession:  GEO GSE180908 (GSE180908_counts-20210727.csv.gz, 20 samples:
#             Naive n=5, 2DPI n=4, 7DPI n=8, Contralateral n=3)
# Design:     ~ group (ref = Naive); Methods: "Significantly up- and downregulated
#             genes were identified with DESeq2 v1.23.10 in R v3.6.0. Three
#             treatment groups were compared to non-inoculated samples in turn:
#             2DPI, 7DPI and 7DPI contralateral. p-values were FDR-adjusted, and
#             log2 fold change was shrunk with the apeglm method."
#             Note: 7DPI has n = 8 >= 7 samples in GSE180908 (crosses
#             minReplicatesForReplace = 7). We also test human+mouse full table
#             and human-only subset.
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("R %s | DESeq2 %s | apeglm %s | limma %s\n",
            R.version.string,
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

args <- commandArgs(trailingOnly = TRUE)
cnt_file <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8977517", "GSE180908_counts-20210727.csv.gz")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8977517", "replay_PMC8977517.json")

raw <- read.csv(cnt_file, row.names = 1, check.names = FALSE)
cat("Raw matrix dim:", nrow(raw), "x", ncol(raw), "\n")
stopifnot(all(colnames(raw) == sprintf("sample%02d", 1:20)))

# Exact GEO GSE180908 GSM metadata (GSM5474858..GSM5474877 -> sample01..sample20)
coldata <- data.frame(
  sample = sprintf("sample%02d", 1:20),
  group = factor(c(
    rep("Naive", 5),          # sample01..05 (mouse302 R1/R2, mouse713 R1/R2, mouse654 PBS)
    rep("2DPI", 4),           # sample06..09 (mouse061, 059, 062, 514)
    rep("7DPI", 8),           # sample10..17 (mouse052 L/R, 054 L/R, 042 R/L, 063 R, 316 R)
    rep("Contralateral", 3)   # sample18..20 (mouse059 L, 062 R, 514 L)
  ), levels = c("Naive", "2DPI", "7DPI", "Contralateral")),
  row.names = sprintf("sample%02d", 1:20)
)
print(table(coldata$group))

cnt_mat <- as.matrix(raw)
storage.mode(cnt_mat) <- "integer"

dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = coldata, design = ~ group)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds, quiet = TRUE)

run_contrast <- function(dds_obj, coef_name, lvl_num, lvl_den) {
  res_u <- results(dds_obj, name = coef_name)
  res_bug <- lfcShrink(dds_obj, coef = coef_name, type = "apeglm", quiet = TRUE)
  dds_rep <- dds_obj
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds_obj, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  rep_flag <- mcols(dds_obj)$replace
  if (is.null(rep_flag)) rep_flag <- rep(FALSE, nrow(dds_obj))
  rep_flag[is.na(rep_flag)] <- FALSE

  norm_cnt <- counts(dds_obj, normalized = TRUE)
  dm <- model.matrix(~ group, data = as.data.frame(colData(dds_obj)))
  v <- voom(counts(dds_obj), design = dm, plot = FALSE)
  fit <- eBayes(lmFit(v, dm))
  voom_col <- paste0("group", lvl_num)
  voom_lfc <- fit$coefficients[, voom_col]

  gv <- as.character(colData(dds_obj)$group)
  idx1 <- which(gv == lvl_num); idx0 <- which(gv == lvl_den)
  calc_w <- function(g) {
    x <- norm_cnt[g, idx1]; y <- norm_cnt[g, idx0]
    w <- suppressWarnings(wilcox.test(x, y)$statistic)
    auc <- as.numeric(w) / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  }

  lb <- res_bug$log2FoldChange; lf <- res_fix$log2FoldChange; padj <- res_u$padj
  delta <- abs(lb - lf)
  valid <- !is.na(lb) & !is.na(lf)
  flip_all <- valid & (sign(lb) != sign(lf)) & (lb != 0) & (lf != 0)
  sig_m <- valid & !is.na(padj) & (padj < 0.05)
  flip_sig <- flip_all & sig_m
  delta_ge1_sig <- sig_m & (delta >= 1.0)
  max_delta_sig <- if (any(sig_m)) max(delta[sig_m], na.rm = TRUE) else 0

  vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
  top_flips <- list()
  sidx <- which(flip_sig)
  if (length(sidx) > 0) {
    ord <- sidx[order(delta[sidx], decreasing = TRUE)]
    for (ii in ord) {
      g <- rownames(dds_obj)[ii]
      vs <- sign(voom_lfc[g])
      if (!is.na(vs) && vs != 0) { vt <- vt + 1L; if (vs == sign(lf[ii])) vf <- vf + 1L }
      ws <- calc_w(g)
      if (!is.na(ws) && ws != 0) { wt <- wt + 1L; if (ws == sign(lf[ii])) wf <- wf + 1L }
      top_flips[[length(top_flips) + 1]] <- list(
        gene_id = g,
        baseMean = round(res_u$baseMean[ii], 2),
        padj = signif(padj[ii], 4),
        lfc_unshrunk = round(res_u$log2FoldChange[ii], 4),
        lfc_buggy = round(lb[ii], 4),
        lfc_fixed = round(lf[ii], 4),
        abs_delta = round(delta[ii], 4),
        voom_lfc = round(as.numeric(voom_lfc[g]), 4),
        wilcox_sign = ws,
        replaced = isTRUE(rep_flag[ii])
      )
    }
  }
  cat(sprintf("[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
              coef_name, sum(valid), sum(rep_flag), sum(flip_all), sum(flip_sig),
              sum(delta_ge1_sig), max_delta_sig, vf, vt, wf, wt))
  if (length(top_flips) > 0) {
    for (x in head(top_flips, 10)) {
      cat(sprintf("  %s: baseMean=%.1f padj=%.3g unsh=%.3f bug=%.3f fix=%.3f |d|=%.3f voom=%.3f wilcox=%d\n",
                  x$gene_id, x$baseMean, x$padj, x$lfc_unshrunk, x$lfc_buggy, x$lfc_fixed, x$abs_delta, x$voom_lfc, x$wilcox_sign))
    }
  }
  list(
    primary_contrast = coef_name,
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = round(max_delta_sig, 4),
    voom_fixed = as.integer(vf),
    voom_total = as.integer(vt),
    wilcox_fixed = as.integer(wf),
    wilcox_total = as.integer(wt),
    top_sig_flips = head(top_flips, 15)
  )
}

r_7dpi <- run_contrast(dds, "group_7DPI_vs_Naive", "7DPI", "Naive")
r_2dpi <- run_contrast(dds, "group_2DPI_vs_Naive", "2DPI", "Naive")
r_cl   <- run_contrast(dds, "group_Contralateral_vs_Naive", "Contralateral", "Naive")

out <- list(
  pmcid = "PMC8977517",
  n_samples = ncol(dds),
  group_counts = as.list(table(colData(dds)$group)),
  primary_7DPI_vs_Naive = r_7dpi,
  secondary_2DPI_vs_Naive = r_2dpi,
  secondary_CL_vs_Naive = r_cl
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, pretty = TRUE, auto_unbox = TRUE)
cat("Saved JSON:", out_json, "\n")
