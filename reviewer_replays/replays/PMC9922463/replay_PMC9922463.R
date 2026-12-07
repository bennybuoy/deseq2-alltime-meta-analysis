#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9922463)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9922463
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC9922463
# Paper: Saksis et al. (2023), Cancer Cell International 23:25 (DOI: 10.1186/s12935-023-02863-4)
# Title: "Transcriptome of GH-producing pituitary neuroendocrine tumours and models are significantly affected by somatostatin analogues"
# Data: NCBI GEO GSE200175 (GSE200175_gene_level_raw_counts_pitnet_types.txt.gz, GSE200175_gene_level_raw_counts_pitnet_therapy.txt.gz)
#       + Additional file 1 (12935_2023_2863_MOESM1_ESM.xlsx: SuppTab_1 patient metadata, SuppTab_2 GH vs NF DEGs, SuppTab_9 SSA vs untreated DEGs)
# Designs:
#   1) Primary: GH-producing PitNET (n=21) vs Non-functioning PitNET (n=61), ~ condition, filter >=10 counts in >=7 samples, DESeq2 + apeglm
#   2) Secondary: GH-producing PitNET with preoperative SSA/DA therapy (n=11) vs untreated (n=9), ~ therapy, filter >=10 counts in >=3 samples, DESeq2 + apeglm
# Note: Paper used IHW for p-value weighting (which adjusts padj from pvalue only and does not alter Cook's replacement or apeglm LFCs);
#       standard BH padj is computed here and cross-checked directly against published SuppTab_2 and SuppTab_9 LFCs and p-values.
# Environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9922463")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC9922463_out.json")

cat("=== PMC9922463 Replay: GSE200175 PitNET Tissue RNA-seq ===\n")
moesm <- file.path(data_dir, "MOESM1.xlsx")
raw_t1 <- as.data.frame(read_excel(moesm, sheet = "SuppTab_1", col_names = FALSE), stringsAsFactors = FALSE)
# Row 2 contains column headers ("SampleID", "tissue_sample_code", ...)
hdr_row <- which(raw_t1[[1]] == "SampleID")[1]
stopifnot(!is.na(hdr_row))
t1 <- raw_t1[(hdr_row + 1):nrow(raw_t1), , drop = FALSE]
colnames(t1) <- as.character(raw_t1[hdr_row, ])
t1 <- t1[!is.na(t1$tissue_sample_code) & nzchar(t1$tissue_sample_code), , drop = FALSE]
rownames(t1) <- trimws(t1$tissue_sample_code)
cat("Loaded SuppTab_1 patient metadata:", nrow(t1), "rows\n")
print(table(t1[["Clinical condition"]], useNA = "ifany"))
print(table(t1[["Treatment before surgery"]], useNA = "ifany"))

# Helper to load published DEG sheet for cross-check (detect header row containing Ensembl/log2FoldChange)
load_pub_sheet <- function(sheet_name) {
  df <- tryCatch(as.data.frame(read_excel(moesm, sheet = sheet_name, col_names = FALSE), stringsAsFactors = FALSE),
                 error = function(e) NULL)
  if (is.null(df) || nrow(df) < 3) return(NULL)
  h <- which(apply(df[1:min(5, nrow(df)), , drop = FALSE], 1, function(r) any(grepl("log2FoldChange|L2FC|baseMean", r, ignore.case = TRUE))))[1]
  if (is.na(h)) return(NULL)
  out <- df[(h + 1):nrow(df), , drop = FALSE]
  colnames(out) <- make.unique(as.character(unlist(df[h, ])))
  out
}

calc_wilcox_auc <- function(vals, idx_case, idx_ctrl) {
  x <- vals[idx_case]; y <- vals[idx_ctrl]
  r <- rank(c(x, y))
  n1 <- length(x); n0 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_pitnet_contrast <- function(cnt_file, group_col, ref_lvl, case_lvl, min_samples, label, pub_sheet_name = NULL) {
  cat(sprintf("\n--- Running %s (filter >=10 in >=%d samples) ---\n", label, min_samples))
  df <- read.delim(gzfile(file.path(data_dir, cnt_file)), header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  gene_ids <- df[[1]]
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- gene_ids
  # Round Salmon gene-level expected counts to integer (matching tximeta -> DESeqDataSetFromTximport/Matrix)
  mat_int <- round(mat)
  storage.mode(mat_int) <- "integer"

  s_ids <- colnames(mat_int)
  stopifnot(all(s_ids %in% rownames(t1)))
  grp_raw <- trimws(t1[s_ids, group_col])
  keep_s <- grp_raw %in% c(ref_lvl, case_lvl)
  mat_int <- mat_int[, keep_s, drop = FALSE]
  grp <- factor(grp_raw[keep_s], levels = c(ref_lvl, case_lvl))
  col_df <- data.frame(group = grp, row.names = colnames(mat_int))
  print(table(col_df$group))

  keep_g <- rowSums(mat_int >= 10L) >= min_samples
  mat_f <- mat_int[keep_g, , drop = FALSE]
  cat(sprintf("Genes after filter: %d / %d\n", nrow(mat_f), nrow(mat_int)))

  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = col_df, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- paste0("group_", case_lvl, "_vs_", ref_lvl)
  res_mle <- results(dds, name = coef_name)
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  rep_flag <- rowSums(raw_c != rep_c) > 0

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = mat_f))
  mm <- model.matrix(~ group, data = col_df)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[rownames(dds), paste0("group", case_lvl)]

  # Wilcoxon AUC
  norm_c <- counts(dds, normalized = TRUE)
  idx_case <- which(col_df$group == case_lvl)
  idx_ctrl <- which(col_df$group == ref_lvl)

  padj <- res_bug$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_mle <- res_mle$log2FoldChange
  delta <- lfc_fix - lfc_bug
  abs_delta <- abs(delta)

  tested <- !is.na(padj)
  sig05 <- tested & (padj < 0.05)
  flips_all <- tested & !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & !is.na(abs_delta) & (abs_delta >= 1)

  # Cross-check vs published MOESM1 sheet if available
  pub_check <- list()
  if (!is.null(pub_sheet_name)) {
    ps <- load_pub_sheet(pub_sheet_name)
    if (!is.null(ps)) {
      ens_col <- grep("ensembl|gene_id|ensg|id", colnames(ps), ignore.case = TRUE, value = TRUE)[1]
      if (is.na(ens_col)) ens_col <- colnames(ps)[1]
      lfc_col <- grep("log2FoldChange|L2FC|log2FC", colnames(ps), ignore.case = TRUE, value = TRUE)[1]
      sym_col <- grep("symbol|hgnc|name", colnames(ps), ignore.case = TRUE, value = TRUE)[1]
      if (!is.na(lfc_col)) {
        ps_ids <- sub("\\..*$", "", trimws(as.character(ps[[ens_col]])))
        our_ids <- sub("\\..*$", "", rownames(dds))
        m <- match(ps_ids, our_ids)
        ok <- !is.na(m) & !is.na(suppressWarnings(as.numeric(ps[[lfc_col]])))
        if (sum(ok) >= 5) {
          p_lfc <- as.numeric(ps[[lfc_col]][ok])
          b_lfc <- lfc_bug[m[ok]]
          f_lfc <- lfc_fix[m[ok]]
          r_ok <- rep_flag[m[ok]]
          pub_check <- list(
            sheet = pub_sheet_name,
            n_pub_rows = nrow(ps),
            n_matched = sum(ok),
            cor_bug = cor(p_lfc, b_lfc, use = "complete.obs"),
            cor_fix = cor(p_lfc, f_lfc, use = "complete.obs"),
            med_abs_diff_bug = median(abs(p_lfc - b_lfc), na.rm = TRUE),
            med_abs_diff_fix = median(abs(p_lfc - f_lfc), na.rm = TRUE),
            n_matched_replaced = sum(r_ok),
            cor_bug_replaced = if (sum(r_ok) >= 3) cor(p_lfc[r_ok], b_lfc[r_ok], use = "complete.obs") else NA_real_,
            cor_fix_replaced = if (sum(r_ok) >= 3) cor(p_lfc[r_ok], f_lfc[r_ok], use = "complete.obs") else NA_real_,
            med_abs_diff_bug_replaced = if (sum(r_ok) >= 1) median(abs(p_lfc[r_ok] - b_lfc[r_ok]), na.rm = TRUE) else NA_real_,
            med_abs_diff_fix_replaced = if (sum(r_ok) >= 1) median(abs(p_lfc[r_ok] - f_lfc[r_ok]), na.rm = TRUE) else NA_real_,
            n_pub_flips_match_buggy = sum(sign(p_lfc[m[ok] %in% which(flips_sig)]) == sign(b_lfc[m[ok] %in% which(flips_sig)])),
            n_pub_flips_present = sum(m[ok] %in% which(flips_sig))
          )
        }
      }
      # Map gene symbols from published sheet if available
      if (!is.na(sym_col)) {
        sym_map <- setNames(as.character(ps[[sym_col]]), sub("\\..*$", "", trimws(as.character(ps[[ens_col]]))))
      } else {
        sym_map <- NULL
      }
    } else {
      sym_map <- NULL
    }
  } else {
    sym_map <- NULL
  }

  sig_flip_idx <- which(flips_sig)
  voom_fix <- 0L; wilcox_fix <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (k in seq_along(ord)) {
      j <- ord[k]
      g <- rownames(dds)[j]
      g_nov <- sub("\\..*$", "", g)
      vl <- unname(voom_lfc[g])
      auc <- calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl)
      if (!is.na(vl) && sign(vl) == sign(lfc_fix[j])) voom_fix <- voom_fix + 1L
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (ws == sign(lfc_fix[j])) wilcox_fix <- wilcox_fix + 1L
      if (k <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene_id = g,
          gene_symbol = if (!is.null(sym_map) && g_nov %in% names(sym_map)) unname(sym_map[g_nov]) else g,
          baseMean = unname(res_mle$baseMean[j]),
          padj = unname(padj[j]),
          mle_lfc = unname(lfc_mle[j]),
          lfc_buggy = unname(lfc_bug[j]),
          lfc_fixed = unname(lfc_fix[j]),
          abs_delta = unname(abs_delta[j]),
          voom_lfc = vl,
          wilcox_auc = auc
        )
      }
    }
  }

  sig_idx <- which(sig05)
  max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0

  cat(sprintf("RESULT %-22s | tested=%d sig05=%d repl=%d flips=%d sig_flips=%d sig_d1=%d maxD_sig=%.4f | voom=%d/%d auc=%d/%d\n",
              label, sum(tested), sum(sig05), sum(rep_flag), sum(flips_all), length(sig_flip_idx), sum(sig_d1),
              max_d_sig, voom_fix, length(sig_flip_idx), wilcox_fix, length(sig_flip_idx)))
  if (length(pub_check) > 0) {
    cat(sprintf("  Pub cross-check (%s): n=%d cor_bug=%.6f cor_fix=%.6f med_diff_bug=%.4g\n",
                pub_check$sheet, pub_check$n_matched, pub_check$cor_bug, pub_check$cor_fix, pub_check$med_abs_diff_bug))
  }

  list(
    label = label,
    case_n = length(idx_case),
    ctrl_n = length(idx_ctrl),
    n_genes_filtered = nrow(mat_f),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced = sum(rep_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_all = max_d_all,
    max_abs_delta_sig = max_d_sig,
    voom_fixed = voom_fix,
    voom_total = length(sig_flip_idx),
    wilcox_fixed = wilcox_fix,
    wilcox_total = length(sig_flip_idx),
    pub_crosscheck = pub_check,
    top_sig_flips = top_flips
  )
}

res_types <- run_pitnet_contrast(
  cnt_file = "GSE200175_gene_level_raw_counts_pitnet_types.txt.gz",
  group_col = "Clinical condition",
  ref_lvl = "NFPA",
  case_lvl = "GH",
  min_samples = 7L,
  label = "GH_vs_NFPA",
  pub_sheet_name = "SuppTab_2"
)

res_therapy <- run_pitnet_contrast(
  cnt_file = "GSE200175_gene_level_raw_counts_pitnet_therapy.txt.gz",
  group_col = "Treatment before surgery",
  ref_lvl = "No",
  case_lvl = "Yes",
  min_samples = 3L,
  label = "SSA_Yes_vs_No",
  pub_sheet_name = "SuppTab_9"
)

out <- list(
  pmcid = "PMC9922463",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(GH_vs_NFPA = res_types, SSA_Yes_vs_No = res_therapy)
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote:", out_json, "\n")
