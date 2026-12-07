#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10682470)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10682470
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10682470
# Paper: Duda et al., Scientific Reports 2023 (DOI: 10.1038/s41598-023-47057-0)
# Title: "Benefit of using interaction effects for the analysis of high-dimensional time-response
#         or dose-response data for two-group comparisons"
# Accession / Repo: PRJNA953810; GitHub https://github.com/jcduda/gene_expression_interaction
# Data: 01_data/010_gse.RData (gse_without_weeks: 64 mouse liver samples across 6 weeks x 2 diets)
#   Cell counts (diet x weeks):
#     SD:  wk3=7, wk6=5, wk30=5, wk36=7, wk42=3, wk48=5  (total 32)
#     HFD: wk3=5, wk6=5, wk30=5, wk36=5, wk42=4, wk48=8  (total 32)
#   Cells >= minReplicatesForReplace (7): SD wk3 (n=7), SD wk36 (n=7), HFD wk48 (n=8) -> 22/64 replaceable
# Author pipeline (02_code/00_functions.R & 02_code/01_code_main.R L569-570, L246-254):
#   - Model 2 (interaction): ~ diet + weeks + diet:weeks, pre-filter <=50% zeros, DESeq(),
#     lfcShrink(dds_method2, coef = "diet_HFD_vs_SD" | "dietHFD.weeks6" | ..., type = "apeglm")
#   - Model 1 (per-week): ~ diet on each week (wk3 7v5, wk36 7v5, wk48 5v8), <=50% zeros, DESeq(),
#     lfcShrink(dds, coef = "diet_HFD_vs_SD", type = "apeglm")
# Cross-checked bit-for-bit against authors' saved 02_code/070_res_mod2_shrink.RData!

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10682470", "repo")
}
out_json <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(dirname(data_dir), "replay_PMC10682470_out.json")
}

cat("=== PMC10682470 Replay (Duda et al., Sci Rep 2023) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load authors' raw RangedSummarizedExperiment
e_gse <- new.env()
load(file.path(data_dir, "01_data/010_gse.RData"), envir = e_gse)
gse <- e_gse$gse_without_weeks
cat("Loaded gse_without_weeks:", nrow(gse), "genes x", ncol(gse), "samples\n")
print(table(gse$diet, gse$weeks))

# Load authors' saved shrunken results for bit-for-bit verification
e_sh <- new.env()
saved_sh_path <- file.path(data_dir, "02_code/070_res_mod2_shrink.RData")
has_saved_sh <- file.exists(saved_sh_path)
if (has_saved_sh) load(saved_sh_path, envir = e_sh)

# Helper: Wilcoxon AUC (positive when group1 > group2 -> AUC > 0.5)
calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# Helper: analyze one coef on a DESeqDataSet
eval_contrast <- function(dds, dds_rep, coef_name, label, voom_lfc_vec,
                          norm_mat, idx1 = NULL, idx2 = NULL,
                          saved_res = NULL) {
  res_raw <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    rf <- mcols(dds)$replace
    !is.na(rf) & rf
  } else rep(FALSE, nrow(dds))

  tested <- !is.na(res_raw$padj)
  sig <- tested & (res_raw$padj < 0.05)

  bug <- res_bug$log2FoldChange
  fix <- res_fix$log2FoldChange
  valid <- !is.na(bug) & !is.na(fix)
  abs_delta <- abs(bug - fix)
  flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
  flips_sig <- sig & flips_all
  sig_d1 <- sig & valid & (abs_delta >= 1.0)

  # Cross-check vs authors' saved 070_res_mod2_shrink.RData if supplied
  pub_check <- NULL
  if (!is.null(saved_res)) {
    common <- intersect(rownames(res_bug), rownames(saved_res))
    ok <- !is.na(res_bug[common, "log2FoldChange"]) & !is.na(saved_res[common, "log2FoldChange"])
    pub_check <- list(
      n_matched = sum(ok),
      pearson_r_buggy_vs_saved = cor(res_bug[common[ok], "log2FoldChange"], saved_res[common[ok], "log2FoldChange"]),
      max_diff_buggy_vs_saved = max(abs(res_bug[common[ok], "log2FoldChange"] - saved_res[common[ok], "log2FoldChange"])),
      pearson_r_fixed_vs_saved = cor(res_fix[common[ok], "log2FoldChange"], saved_res[common[ok], "log2FoldChange"]),
      max_diff_fixed_vs_saved = max(abs(res_fix[common[ok], "log2FoldChange"] - saved_res[common[ok], "log2FoldChange"]))
    )
    cat(sprintf("  [%s] Saved RData check (n=%d): buggy maxDiff=%.3e (r=%.8f) vs fixed maxDiff=%.3e (r=%.8f)\n",
                label, pub_check$n_matched,
                pub_check$max_diff_buggy_vs_saved, pub_check$pearson_r_buggy_vs_saved,
                pub_check$max_diff_fixed_vs_saved, pub_check$pearson_r_fixed_vs_saved))
  }

  # Evaluate comparators on sig flips (or top shifted sig genes)
  sf_idx <- which(flips_sig)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- if (!is.null(voom_lfc_vec) && gid %in% names(voom_lfc_vec)) unname(voom_lfc_vec[gid]) else NA_real_
    au <- if (!is.null(idx1) && !is.null(idx2)) calc_auc(norm_mat[gid, ], idx1, idx2) else NA_real_
    if (!is.na(vl) && vl != 0) {
      voom_total <- voom_total + 1L
      if (sign(vl) == sign(fix[gi])) voom_fixed <- voom_fixed + 1L
    }
    if (!is.na(au) && au != 0.5) {
      wilcox_total <- wilcox_total + 1L
      if (sign(au - 0.5) == sign(fix[gi])) wilcox_fixed <- wilcox_fixed + 1L
    }
    if (k <= 20) {
      sym <- if ("symbol" %in% colnames(rowData(dds))) as.character(rowData(dds)$symbol[gi]) else gid
      top_flips[[k]] <- list(
        gene_id = gid,
        gene_symbol = sym,
        baseMean = res_raw$baseMean[gi],
        padj = res_raw$padj[gi],
        wald_lfc = res_raw$log2FoldChange[gi],
        buggy_lfc = bug[gi],
        fixed_lfc = fix[gi],
        abs_delta = abs_delta[gi],
        direction_buggy = ifelse(bug[gi] > 0, "UP (❌)", "DOWN (❌)"),
        direction_fixed = ifelse(fix[gi] > 0, "UP (✅)", "DOWN (✅)"),
        voom_lfc = vl,
        wilcox_auc = au
      )
    }
  }

  # Also report top 5 shifted sig genes
  ss_idx <- which(sig & replaced & valid)
  ss_idx <- head(ss_idx[order(abs_delta[ss_idx], decreasing = TRUE)], 5)
  top_shifts <- lapply(ss_idx, function(gi) {
    gid <- rownames(dds)[gi]
    sym <- if ("symbol" %in% colnames(rowData(dds))) as.character(rowData(dds)$symbol[gi]) else gid
    list(
      gene_id = gid, gene_symbol = sym, padj = res_raw$padj[gi],
      wald_lfc = res_raw$log2FoldChange[gi], buggy_lfc = bug[gi], fixed_lfc = fix[gi],
      abs_delta = abs_delta[gi], is_sig_flip = isTRUE(flips_sig[gi]),
      voom_lfc = if (!is.null(voom_lfc_vec) && gid %in% names(voom_lfc_vec)) unname(voom_lfc_vec[gid]) else NA_real_,
      wilcox_auc = if (!is.null(idx1) && !is.null(idx2)) calc_auc(norm_mat[gid, ], idx1, idx2) else NA_real_
    )
  })

  cat(sprintf("  [%s] tested=%d sig=%d replaced=%d (sig=%d) flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f max_d_all=%.4f | voom=%d/%d auc=%d/%d\n",
              label, sum(tested), sum(sig), sum(replaced), sum(replaced & sig),
              sum(flips_all), sum(flips_sig), sum(sig_d1),
              if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
              if (any(valid)) max(abs_delta[valid]) else 0,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    label = label,
    coef = coef_name,
    n_genes_tested = sum(tested),
    n_sig_padj_005 = sum(sig),
    n_replaced = sum(replaced),
    n_replaced_sig = sum(replaced & sig),
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
    max_abs_delta_all = if (any(valid)) max(abs_delta[valid]) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    saved_rdata_check = pub_check,
    top_sig_flips = top_flips,
    top_shifted_sig = top_shifts
  )
}

# 2. MODEL 2 (Interaction model: ~ diet + weeks + diet:weeks, authors' exact deseq_obj(gse, model=2, filter=T))
cat("\n--- Running Model 2: ~ diet + weeks + diet:weeks (<=50% zeros filter) ---\n")
dds_m2 <- DESeqDataSet(gse, design = ~ diet + weeks + diet:weeks)
dds_m2 <- dds_m2[which(rowSums(counts(dds_m2) == 0) / ncol(dds_m2) <= 0.5), ]
dds_m2 <- suppressMessages(DESeq(dds_m2))
dds_m2_rep <- dds_m2
if ("replaceCounts" %in% assayNames(dds_m2_rep)) {
  counts(dds_m2_rep) <- counts(dds_m2, replaced = TRUE)
}
cat("Model 2 dim:", dim(dds_m2), "| replaceable:", sum(dds_m2$replaceable, na.rm = TRUE),
    "| replaced:", sum(mcols(dds_m2)$replace, na.rm = TRUE), "\n")

# limma-voom for Model 2
cnt_m2 <- counts(dds_m2)
cd_m2 <- as.data.frame(colData(dds_m2))
des_m2 <- model.matrix(~ diet + weeks + diet:weeks, data = cd_m2)
v_m2 <- voom(calcNormFactors(DGEList(counts = cnt_m2)), des_m2, plot = FALSE)
fit_m2 <- eBayes(lmFit(v_m2, des_m2))
norm_m2 <- counts(dds_m2, normalized = TRUE)

idx_wk3_hfd <- which(cd_m2$weeks == "3" & cd_m2$diet == "HFD")
idx_wk3_sd  <- which(cd_m2$weeks == "3" & cd_m2$diet == "SD")

m2_results <- list()
m2_results[["mod2_diet_HFD_vs_SD"]] <- eval_contrast(
  dds_m2, dds_m2_rep, "diet_HFD_vs_SD", "Model2_diet_HFD_vs_SD_wk3",
  setNames(fit_m2$coefficients[, "dietHFD"], rownames(cnt_m2)),
  norm_m2, idx_wk3_hfd, idx_wk3_sd,
  saved_res = if (has_saved_sh) e_sh$res_mod2_main_shrink else NULL
)
m2_results[["mod2_dietHFD_weeks6"]] <- eval_contrast(
  dds_m2, dds_m2_rep, "dietHFD.weeks6", "Model2_interaction_wk6_vs_wk3",
  setNames(fit_m2$coefficients[, "dietHFD:weeks6"], rownames(cnt_m2)),
  norm_m2, NULL, NULL,
  saved_res = if (has_saved_sh) e_sh$res_mod2_ia_shrink else NULL
)
for (wk in c("30", "36", "42", "48")) {
  cn <- paste0("dietHFD.weeks", wk)
  vcn <- paste0("dietHFD:weeks", wk)
  m2_results[[paste0("mod2_", cn)]] <- eval_contrast(
    dds_m2, dds_m2_rep, cn, paste0("Model2_interaction_wk", wk, "_vs_wk3"),
    setNames(fit_m2$coefficients[, vcn], rownames(cnt_m2)),
    norm_m2, NULL, NULL, NULL
  )
}

# 3. MODEL 1 (Per-week ~ diet for weeks crossing n>=7: week 3 [7v5], week 36 [7v5], week 48 [5v8])
cat("\n--- Running Model 1 (per-week ~ diet) on n>=7 weeks (wk3, wk36, wk48) ---\n")
m1_results <- list()
for (wk in c("3", "36", "48")) {
  sub_gse <- gse[, which(gse$weeks == wk)]
  sub_gse$weeks <- droplevels(sub_gse$weeks)
  dds_w <- DESeqDataSet(sub_gse, design = ~ diet)
  dds_w <- dds_w[which(rowSums(counts(dds_w) == 0) / ncol(dds_w) <= 0.5), ]
  dds_w <- suppressMessages(DESeq(dds_w))
  dds_w_rep <- dds_w
  if ("replaceCounts" %in% assayNames(dds_w_rep)) {
    counts(dds_w_rep) <- counts(dds_w, replaced = TRUE)
  }
  cw <- counts(dds_w)
  cdw <- as.data.frame(colData(dds_w))
  des_w <- model.matrix(~ diet, data = cdw)
  vw <- voom(calcNormFactors(DGEList(counts = cw)), des_w, plot = FALSE)
  fit_w <- eBayes(lmFit(vw, des_w))
  nw <- counts(dds_w, normalized = TRUE)
  m1_results[[paste0("mod1_week", wk)]] <- eval_contrast(
    dds_w, dds_w_rep, "diet_HFD_vs_SD", paste0("Model1_week", wk, "_HFD_vs_SD"),
    setNames(fit_w$coefficients[, "dietHFD"], rownames(cw)),
    nw, which(cdw$diet == "HFD"), which(cdw$diet == "SD"), NULL
  )
}

out <- list(
  pmcid = "PMC10682470",
  doi = "10.1038/s41598-023-47057-0",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_samples = ncol(gse),
  cell_counts_diet_x_weeks = as.data.frame.matrix(table(gse$diet, gse$weeks)),
  model2_results = m2_results,
  model1_per_week_results = m1_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved:", out_json, "\n")
