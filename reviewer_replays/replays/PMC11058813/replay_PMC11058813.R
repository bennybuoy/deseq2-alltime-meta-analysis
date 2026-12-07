#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11058813)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11058813
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

# Standalone replay for PMC11058813 (Peng et al., Nature Communications 2024, 10.1038/s41467-024-47348-8)
# Data source: Figshare 10.6084/m9.figshare.25396525 (asv_fa/ff, asv_ga/gg, asv_wa/ww)
# Published Source Data: 41467_2024_47348_MOESM4_ESM.xlsx (Fig. 2B, Fig. S6a-b, Fig. S7B, Fig. S7E)
# Exact reproduction of published DESeq2 pipeline: mat[rowSums(mat) > 0, ] + 1L, ~ ecosystem (ref = Cropland)
# Forensic finding: Methods state DESeq2 + apeglm shrinkage, but all 22 DESeq2 sheets in published Source Data
# exported unshrunk results(dds) (log2FoldChange / lfcSE == stat to ~1e-14). This script reproduces the exact
# published unshrunk table AND evaluates the counterfactual buggy vs fixed lfcShrink(type="apeglm").

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11058813", "figshare")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11058813", "PMC11058813_replay_raw.json")

calc_wilcox_auc <- function(norm_mat, grp_num, grp_den) {
  n1 <- length(grp_num)
  n0 <- length(grp_den)
  vapply(seq_len(nrow(norm_mat)), function(i) {
    x <- norm_mat[i, grp_num]
    y <- norm_mat[i, grp_den]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
}

run_contrast <- function(name, file_crop, file_nat, nat_label) {
  t0 <- proc.time()[3]
  cat(sprintf("\n[%s] Loading %s & %s...\n", name, file_crop, file_nat)); flush.console()
  mc <- read.csv(file.path(data_dir, file_crop), row.names = 1, check.names = FALSE)
  mn <- read.csv(file.path(data_dir, file_nat), row.names = 1, check.names = FALSE)
  stopifnot(identical(rownames(mc), rownames(mn)))

  mat <- as.matrix(cbind(mc, mn))
  storage.mode(mat) <- "integer"
  nz <- rowSums(mat) > 0L
  mat_nz <- mat[nz, , drop = FALSE]
  n_crop <- ncol(mc)
  n_nat <- ncol(mn)

  # Published Source Data (Fig. S6a-b / Fig. 2B) uses Cropland as reference -> Natural vs Cropland
  # (alphabetical factor levels in R: AU < F, AU < G, AU < W)
  eco <- factor(c(rep("Cropland", n_crop), rep(nat_label, n_nat)), levels = c("Cropland", nat_label))
  coldata <- data.frame(eco = eco, row.names = colnames(mat_nz))

  cat(sprintf("[%s] Running DESeq2 on %d non-zero ASVs (%d Cropland vs %d %s) with +1L pseudocount...\n",
              name, nrow(mat_nz), n_crop, n_nat, nat_label)); flush.console()
  dds <- DESeqDataSetFromMatrix(countData = mat_nz + 1L, colData = coldata, design = ~ eco)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2]
  res_wald <- results(dds, name = coef_name)

  # Identify Cook's replaced features
  has_rep_assay <- "replaceCounts" %in% assayNames(dds)
  mcols_rep <- if ("replace" %in% colnames(mcols(dds))) which(isTRUE_vec <- !is.na(mcols(dds)$replace) & mcols(dds)$replace) else integer(0)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if (has_rep_assay) counts(dds, replaced = TRUE) else raw_c
  diff_mat <- (rep_c != raw_c)
  n_cells_replaced <- sum(diff_mat)
  n_replaced_modified <- sum(rowSums(diff_mat) > 0L)
  n_replaced_mcols <- length(mcols_rep)

  cat(sprintf("[%s] DESeq finished in %.1fs | coef=%s | n_replaced_mcols=%d | n_replaced_modified=%d | n_cells_replaced=%d\n",
              name, proc.time()[3] - t0, coef_name, n_replaced_mcols, n_replaced_modified, n_cells_replaced)); flush.console()

  # Default buggy lfcShrink (reads unreplaced counts(dds))
  t1 <- proc.time()[3]
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  cat(sprintf("[%s] Buggy apeglm finished in %.1fs\n", name, proc.time()[3] - t1)); flush.console()

  # Fixed lfcShrink (explicitly swaps in Cook-replaced counts)
  t2 <- proc.time()[3]
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  cat(sprintf("[%s] Fixed apeglm finished in %.1fs\n", name, proc.time()[3] - t2)); flush.console()

  # Align metrics
  bug_lfc <- res_buggy$log2FoldChange
  fix_lfc <- res_fixed$log2FoldChange
  wald_lfc <- res_wald$log2FoldChange
  padj <- res_wald$padj
  baseMean <- res_wald$baseMean
  genes <- rownames(res_wald)

  delta <- abs(bug_lfc - fix_lfc)
  valid <- !is.na(bug_lfc) & !is.na(fix_lfc)
  sig05 <- !is.na(padj) & padj < 0.05
  rep_flag <- rowSums(diff_mat) > 0L

  flips_all <- valid & (sign(bug_lfc) != sign(fix_lfc)) & (bug_lfc != 0) & (fix_lfc != 0)
  flips_sig <- flips_all & sig05
  sig_delta_ge_1 <- valid & sig05 & (delta >= 1.0)
  sig_delta_ge_05 <- valid & sig05 & (delta >= 0.5)

  # Ground truth on sig flips: limma-voom + Wilcoxon AUC on normalized counts
  flip_idx <- which(flips_sig)
  voom_agree <- 0L
  voom_total <- length(flip_idx)
  auc_agree <- 0L
  auc_total <- length(flip_idx)
  wald_agree <- 0L

  voom_lfc_all <- rep(NA_real_, length(genes))
  auc_flips <- rep(NA_real_, length(flip_idx))

  if (length(flip_idx) > 0L) {
    design_v <- model.matrix(~ eco)
    v <- voom(mat_nz + 1L, design_v, plot = FALSE)
    fit <- eBayes(lmFit(v, design_v))
    voom_lfc_all <- fit$coefficients[, 2]

    norm_c <- counts(dds, normalized = TRUE)
    idx_nat <- which(eco == nat_label)
    idx_crop <- which(eco == "Cropland")
    auc_flips <- calc_wilcox_auc(norm_c[flip_idx, , drop = FALSE], idx_nat, idx_crop)

    voom_sub <- voom_lfc_all[flip_idx]
    fix_sub <- fix_lfc[flip_idx]
    wald_sub <- wald_lfc[flip_idx]

    voom_agree <- sum(sign(voom_sub) == sign(fix_sub), na.rm = TRUE)
    auc_agree <- sum(sign(auc_flips - 0.5) == sign(fix_sub), na.rm = TRUE)
    wald_agree <- sum(sign(wald_sub) == sign(fix_sub), na.rm = TRUE)
  }

  # Top 15 sig flips ordered by abs_delta
  top_flips <- list()
  if (length(flip_idx) > 0L) {
    ord <- order(delta[flip_idx], decreasing = TRUE)
    keep <- head(ord, 15)
    for (k in keep) {
      gi <- flip_idx[k]
      top_flips[[length(top_flips) + 1L]] <- list(
        asv = genes[gi],
        baseMean = round(baseMean[gi], 6),
        padj = padj[gi],
        wald_lfc = round(wald_lfc[gi], 6),
        buggy_lfc = round(bug_lfc[gi], 6),
        fixed_lfc = round(fix_lfc[gi], 6),
        abs_delta = round(delta[gi], 6),
        voom_lfc = round(voom_lfc_all[gi], 6),
        wilcox_auc = round(auc_flips[k], 6)
      )
    }
  }

  # Also export key benchmark rows (ASV_1, ASV_332, ASV_100, ASV_105, ASV_290, ASV_36) for Source Data exact verification
  bench_genes <- intersect(c("ASV_1", "ASV_2", "ASV_332", "ASV_100", "ASV_105", "ASV_290", "ASV_36"), genes)
  bench_list <- list()
  for (g in bench_genes) {
    gi <- match(g, genes)
    bench_list[[g]] <- list(
      baseMean = baseMean[gi],
      wald_lfc = wald_lfc[gi],
      lfcSE = res_wald$lfcSE[gi],
      stat = res_wald$stat[gi],
      pvalue = res_wald$pvalue[gi],
      padj = padj[gi],
      buggy_apeglm_lfc = bug_lfc[gi],
      fixed_apeglm_lfc = fix_lfc[gi],
      replaced = rep_flag[gi]
    )
  }

  # Save full wald + buggy + fixed table for exact Source Data correlation check (Forest primary)
  if (name == "Forest_vs_Cropland") {
    df_out <- data.frame(
      asv = genes,
      baseMean = baseMean,
      wald_lfc = wald_lfc,
      lfcSE = res_wald$lfcSE,
      stat = res_wald$stat,
      pvalue = res_wald$pvalue,
      padj = padj,
      buggy_lfc = bug_lfc,
      fixed_lfc = fix_lfc,
      replaced = rep_flag,
      stringsAsFactors = FALSE
    )
    write.csv(df_out, sub("\\.json$", "_forest_table.csv", out_json), row.names = FALSE)
  }

  out <- list(
    contrast = name,
    coef_name = coef_name,
    n_cropland = n_crop,
    n_natural = n_nat,
    n_genes_tested = nrow(mat_nz),
    n_sig_padj05 = sum(sig05),
    n_replaced_mcols = n_replaced_mcols,
    n_replaced_counts_modified = n_replaced_modified,
    n_replaced_sig05 = sum(rep_flag & sig05),
    n_cells_replaced = n_cells_replaced,
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_delta_ge_1 = sum(sig_delta_ge_1),
    n_sig_delta_ge_05 = sum(sig_delta_ge_05),
    max_abs_delta_sig = if (any(valid & sig05)) round(max(delta[valid & sig05]), 6) else 0,
    max_abs_delta_all = if (any(valid)) round(max(delta[valid]), 6) else 0,
    limma_voom_agreement_on_sig_flips = list(agree = voom_agree, total = voom_total, pct = if (voom_total > 0) round(100 * voom_agree / voom_total, 2) else NA),
    wilcoxon_auc_agreement_on_sig_flips = list(agree = auc_agree, total = auc_total, pct = if (auc_total > 0) round(100 * auc_agree / auc_total, 2) else NA),
    wald_mle_agreement_on_sig_flips = list(agree = wald_agree, total = voom_total, pct = if (voom_total > 0) round(100 * wald_agree / voom_total, 2) else NA),
    benchmark_asvs = bench_list,
    top_sig_flips = top_flips
  )
  cat(sprintf("[%s] DONE: tested=%d, replaced=%d (sig=%d), total_flips=%d, sig05_flips=%d, sig_|d|>=1=%d, max|d|_sig=%.4f, voom=%d/%d, auc=%d/%d\n",
              name, out$n_genes_tested, out$n_replaced_counts_modified, out$n_replaced_sig05,
              out$n_total_flips, out$n_sig_flips, out$n_sig_delta_ge_1, out$max_abs_delta_sig,
              voom_agree, voom_total, auc_agree, auc_total)); flush.console()
  return(out)
}

results_all <- list(
  pmcid = "PMC11058813",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    Forest_vs_Cropland = run_contrast("Forest_vs_Cropland", "asv_fa.csv", "asv_ff.csv", "Forest"),
    Grassland_vs_Cropland = run_contrast("Grassland_vs_Cropland", "asv_ga.csv", "asv_gg.csv", "Grassland"),
    Wetland_vs_Cropland = run_contrast("Wetland_vs_Cropland", "asv_wa.csv", "asv_ww.csv", "Wetland")
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(results_all, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nSaved replay JSON to:", out_json, "\n")
