#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10330240)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10330240
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-Replacement Replay Script
# Paper:   PMC10330240 (Glia, 2023-04-17)
# DOI:     10.1002/glia.24377
# Title:   Translatome analysis reveals microglia and astrocytes to be distinct
#          regulators of inflammation in the hyperacute and acute phases after
#          stroke
# Data:    GEO GSE225110 (RSEM *.genes.results.gz, RiboTag IP samples)
# Cohorts: 4 primary Stroke vs Sham IP cohorts:
#          - Astrocyte_4h: 20 Stroke (10F,10M) vs 12 Sham (4F,8M)
#          - Astrocyte_3d: 16 Stroke (8F,8M)  vs 16 Sham (8F,8M)
#          - Microglia_4h: 11 Stroke (6F,5M)  vs  9 Sham (4F,5M)
#          - Microglia_3d: 12 Stroke (6F,6M)  vs 10 Sham (5F,5M)
# Design:  Primary: ~ treatment (ref = "Sham"); Sensitivity: ~ Sex + treatment
# Filter:  Primary: max(count) >= 10 (excludes transcripts <10 in all samples);
#          Sensitivity: min(count) >= 10 (strict literal "<10 for any sample");
#          Gm- pseudogenes & -Rik RIKEN transcripts removed downstream per Methods
# Shrink:  lfcShrink(dds, coef = "treatment_Stroke_vs_Sham", type = "apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10330240")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10330240_out.json")

# 1. Parse GSE225110 series matrix metadata
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE225110_sm.txt.gz")))
parse_char <- function(key) {
  line <- sm_lines[grep(paste0('^!Sample_characteristics_ch1\t"', key, ':'), sm_lines)[1]]
  gsub(paste0('^"', key, ': |"$'), "", strsplit(line, "\t")[[1]][-1])
}
gsms <- gsub('^"|"$', "", strsplit(sm_lines[grep("^!Sample_geo_accession\t", sm_lines)[1]], "\t")[[1]][-1])
meta_all <- data.frame(
  GSM = gsms,
  Sex = parse_char("Sex"),
  cell_type = parse_char("cell type"),
  treatment = parse_char("treatment"),
  time = parse_char("time"),
  fraction = parse_char("fraction"),
  stringsAsFactors = FALSE
)
rownames(meta_all) <- meta_all$GSM

# Keep IP samples only (primary translatome analysis)
meta_ip <- meta_all[meta_all$fraction == "IP", , drop = FALSE]

# Map GSM -> RSEM file
raw_files <- list.files(file.path(data_dir, "raw"), pattern = "\\.genes\\.results\\.gz$", full.names = TRUE)
file_gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(raw_files))
names(raw_files) <- file_gsm
stopifnot(all(meta_ip$GSM %in% names(raw_files)))

# Load all IP RSEM expected_count columns into one matrix, transparently logging any GEO-truncated files
cat(sprintf("Loading %d IP RSEM gene count files...\n", nrow(meta_ip)))
cnt_list <- list()
truncated_gsms <- character(0)
for (g in meta_ip$GSM) {
  df <- read.delim(gzfile(raw_files[[g]]), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  if (!("expected_count" %in% colnames(df))) {
    cat(sprintf("  WARNING: GEO file for %s (%s, %s, %s, %s) lacks expected_count column (cols: %s) — excluding\n",
                g, basename(raw_files[[g]]),
                meta_ip[g, "cell_type"], meta_ip[g, "time"], meta_ip[g, "treatment"],
                paste(colnames(df), collapse = ",")))
    truncated_gsms <- c(truncated_gsms, g)
    next
  }
  v <- as.integer(round(as.numeric(df[["expected_count"]])))
  names(v) <- df[["gene_id"]]
  cnt_list[[g]] <- v
}
meta_ip <- meta_ip[names(cnt_list), , drop = FALSE]
genes_all <- names(cnt_list[[1]])
stopifnot(all(vapply(cnt_list, function(v) identical(names(v), genes_all), logical(1))))
count_ip <- do.call(cbind, cnt_list)
colnames(count_ip) <- meta_ip$GSM

# Remove predicted pseudogenes (Gm-) and RIKEN cDNA (-Rik) downstream per XML Methods
# gene_id format: ENSMUSG00000000001_Gnai3
gene_sym <- sub("^ENSMUSG[0-9]+\\.?[0-9]*_", "", genes_all)
is_gm_rik <- grepl("^Gm[0-9]", gene_sym) | grepl("Rik$", gene_sym)

audit_cohort <- function(cmat, mdf, label, design_formula = ~ treatment, filter_mode = "max_ge10") {
  mdf$treatment <- relevel(factor(mdf$treatment), ref = "Sham")
  mdf$Sex <- factor(mdf$Sex)

  if (filter_mode == "max_ge10") {
    keep <- apply(cmat, 1, max) >= 10
  } else if (filter_mode == "min_ge10") {
    keep <- apply(cmat, 1, min) >= 10
  } else {
    keep <- rowSums(cmat) >= 10
  }
  c_sub <- cmat[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = mdf, design = design_formula)
  dds <- DESeq(dds)

  coef_name <- "treatment_Stroke_vs_Sham"
  res_unsh <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replaced <- sum(replaced_flag)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_unsh <- res_unsh$log2FoldChange
  padj_v <- res_unsh$padj
  bmean_v <- res_unsh$baseMean
  gnames <- rownames(dds)
  gsym <- sub("^ENSMUSG[0-9]+\\.?[0-9]*_", "", gnames)
  non_gm_rik <- !(grepl("^Gm[0-9]", gsym) | grepl("Rik$", gsym))

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- !is.na(padj_v) & padj_v < 0.05
  is_flip <- valid & (lfc_bug * lfc_fix < 0)
  sig_flip_idx <- which(is_flip & sig05)
  delta <- abs(lfc_fix - lfc_bug)

  # limma-voom comparator (exact same design)
  design_mat <- model.matrix(design_formula, data = mdf)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  voom_lfc <- fit$coefficients[, "treatmentStroke"]

  # Wilcoxon AUC comparator on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_treat <- which(mdf$treatment == "Stroke")
  idx_ref <- which(mdf$treatment == "Sham")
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
          symbol = gsym[i],
          non_gm_rik = isTRUE(non_gm_rik[i]),
          baseMean = round(bmean_v[i], 2),
          padj = signif(padj_v[i], 4),
          lfc_unshrunk = signif(lfc_unsh[i], 6),
          lfc_buggy = signif(lfc_bug[i], 6),
          lfc_fixed = signif(lfc_fix[i], 6),
          delta_lfc = signif(delta[i], 6),
          voom_lfc = signif(vl, 6),
          wilcox_auc = round(auc, 4),
          agrees_voom = ag_voom,
          agrees_wilcox = ag_wilcox,
          replaced = isTRUE(replaced_flag[i])
        )
      }
    }
  }

  # Published threshold: padj < 0.05 & |apeglm LFC| > 1 (excluding Gm- & -Rik)
  n_deg_pub_bug <- sum(sig05 & valid & abs(lfc_bug) > 1 & non_gm_rik)
  n_deg_pub_fix <- sum(sig05 & valid & abs(lfc_fix) > 1 & non_gm_rik)
  n_sig_flips_clean <- sum(is_flip & sig05 & non_gm_rik)
  n_sig_flips_fc2 <- sum(is_flip & sig05 & non_gm_rik & (abs(lfc_bug) > 1 | abs(lfc_fix) > 1))

  cat(sprintf("  [%s | %s | %s] N=%d (%d vs %d) tested=%d replaced=%d deg05=%d deg_fc2_clean(bug/fix)=%d/%d flips=%d sig_flips=%d (clean=%d, fc2=%d) sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
              label, deparse(design_formula), filter_mode, ncol(dds), length(idx_treat), length(idx_ref),
              sum(valid), n_replaced, sum(sig05), n_deg_pub_bug, n_deg_pub_fix,
              sum(is_flip), length(sig_flip_idx), n_sig_flips_clean, n_sig_flips_fc2,
              sum(sig05 & valid & delta >= 1.0), max(c(0, delta[sig05 & valid])),
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    cohort = label,
    design = deparse(design_formula),
    filter_mode = filter_mode,
    n_stroke = length(idx_treat),
    n_sham = length(idx_ref),
    n_genes_filtered = nrow(dds),
    n_genes_tested = sum(valid),
    n_replaced = n_replaced,
    n_deg_padj05 = sum(sig05),
    n_deg_padj05_lfc1_clean_buggy = n_deg_pub_bug,
    n_deg_padj05_lfc1_clean_fixed = n_deg_pub_fix,
    n_total_flips = sum(is_flip),
    n_sig_flips = length(sig_flip_idx),
    n_sig_flips_non_gm_rik = n_sig_flips_clean,
    n_sig_flips_fc2_clean = n_sig_flips_fc2,
    n_sig_delta_ge_1 = sum(sig05 & valid & delta >= 1.0),
    max_abs_delta_sig = round(max(c(0, delta[sig05 & valid])), 4),
    max_abs_delta_all = round(max(c(0, delta[valid])), 4),
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips
  )
}

cohorts <- list(
  Astrocyte_4h = list(cell = "Astrocyte", time = "4 hours"),
  Astrocyte_3d = list(cell = "Astrocyte", time = "3 days"),
  Microglia_4h = list(cell = "Microglia", time = "4 hours"),
  Microglia_3d = list(cell = "Microglia", time = "3 days")
)

primary_out <- list()
sens_min10_out <- list()
sens_sex_out <- list()

for (nm in names(cohorts)) {
  spec <- cohorts[[nm]]
  idx <- which(meta_ip$cell_type == spec$cell & meta_ip$time == spec$time)
  mdf <- meta_ip[idx, , drop = FALSE]
  cmat <- count_ip[, mdf$GSM, drop = FALSE]

  primary_out[[nm]] <- audit_cohort(cmat, mdf, nm, ~ treatment, "max_ge10")
  sens_min10_out[[nm]] <- audit_cohort(cmat, mdf, nm, ~ treatment, "min_ge10")
  sens_sex_out[[nm]] <- audit_cohort(cmat, mdf, nm, ~ Sex + treatment, "max_ge10")
}

out <- list(
  pmcid = "PMC10330240",
  doi = "10.1002/glia.24377",
  accession = "GSE225110",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  primary_treatment_max_ge10 = primary_out,
  sensitivity_treatment_min_ge10 = sens_min10_out,
  sensitivity_sex_plus_treatment_max_ge10 = sens_sex_out,
  truncated_geo_files = truncated_gsms
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("PMC10330240 DONE.\n")
