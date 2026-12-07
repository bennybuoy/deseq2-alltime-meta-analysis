#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13409904)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13409904
# ---------------------------------------------------------------------------
# Standalone replay for PMC13409904 (Int J Mol Sci 2026; DOI: 10.3390/ijms27146205)
# Paper: "Altered sncRNA Signatures in Semen Extracellular Vesicles Between Patients with
#         Benign and Malignant Prostate Disease as Potential Non-Invasive Biomarkers in
#         the PSA Grey Zone" (Larriba et al., 2026)
# Data: NCBI GEO GSE330457 (GSE330457_Normalized_count_matrices_SLarriba.xlsx)
#       3 biotype matrices (miRNA: 491, isomiR: 2,148, tRFs: 8,403) x 16 semen sEV samples:
#       BPH (n=4), PA (n=4), PB (n=4), PC (n=4).
# Exact integer count recovery:
#       GEO deposits DESeq2 median-of-ratios normalized counts (count / sizeFactor_j).
#       Every column of all 3 sheets is an exact integer multiple of 1/sf_j to <= 2.79e-9,
#       recovering exact raw integer counts and exact published size factors imp_sf.
# Models (Section 4.5):
#       DESeq2 v1.46.0 + lfcShrink(type = "apeglm"), simple categorical models:
#         (1) PCa (n=12) vs BPH (n=4)           [max cell n = 12 >= 7]
#         (2) PB.PC (n=8) vs BPH.PA (n=8)       [max cell n = 8 >= 7]
#       Paper DEG thresholds: initially padj < 0.05 & |FC| > 1.2 (0 DEGs); relaxed to
#       nominal p < 0.005 & |FC| > 1.5 (|log2FC| > log2(1.5) = 0.58496) in Tables 2-3.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13409904")
out_json <- file.path(base_dir, "replay_result.json")

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_contrast <- function(biotype, comp, fit_type = "parametric", use_published_sf = FALSE) {
  raw_df  <- read.delim(file.path(base_dir, paste0("raw_recovered_", biotype, ".tsv")), check.names = FALSE)
  norm_df <- read.delim(file.path(base_dir, paste0("norm_", biotype, ".tsv")), check.names = FALSE)
  mat  <- as.matrix(raw_df[, -1, drop = FALSE]);  rownames(mat)  <- raw_df[[1]]
  nmat <- as.matrix(norm_df[, -1, drop = FALSE]); rownames(nmat) <- norm_df[[1]]
  storage.mode(mat) <- "integer"

  # Verify exact integer reconstruction against GEO normalized counts
  imp_sf <- sapply(seq_len(ncol(mat)), function(j) {
    idx <- which(nmat[, j] > 0)[1]
    mat[idx, j] / nmat[idx, j]
  })
  names(imp_sf) <- colnames(mat)
  recon_norm <- sweep(mat, 2, imp_sf, "/")
  max_recon_err <- max(abs(recon_norm - nmat))
  stopifnot(max_recon_err < 1e-6)

  if (comp == "PCa_vs_BPH") {
    grp <- factor(ifelse(grepl("^BPH", colnames(mat)), "BPH", "PCa"), levels = c("BPH", "PCa"))
    pos_lvl <- "PCa"; neg_lvl <- "BPH"
  } else {
    grp <- factor(ifelse(grepl("^(BPH|PA)", colnames(mat)), "BPH_PA", "PB_PC"), levels = c("BPH_PA", "PB_PC"))
    pos_lvl <- "PB_PC"; neg_lvl <- "BPH_PA"
  }
  cd <- data.frame(group = grp, row.names = colnames(mat))

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ group)
  if (use_published_sf) {
    sizeFactors(dds) <- imp_sf
  }
  dds <- suppressMessages(DESeq(dds, fitType = fit_type, quiet = TRUE))

  coef_name <- resultsNames(dds)[2]
  res_wald  <- results(dds, name = coef_name)

  # Default buggy lfcShrink (reads original unreplaced counts)
  res_bug <- suppressWarnings(suppressMessages(
    lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE)
  ))

  # Fixed lfcShrink (passes Cook-replaced counts)
  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(suppressMessages(
    lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE)
  ))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Independent comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
  mm <- model.matrix(~ group, data = cd)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(cd$group == pos_lvl)
  idx_neg <- which(cd$group == neg_lvl)

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if (has_rep) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  df <- data.frame(
    feature_id  = rownames(dds),
    baseMean    = res_wald$baseMean,
    mle_lfc     = res_wald$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    fixed_lfc   = res_fix$log2FoldChange,
    pvalue      = res_wald$pvalue,
    padj        = res_wald$padj,
    is_replaced = is_rep,
    voom_lfc    = voom_tt[rownames(dds), "logFC"],
    voom_padj   = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$pvalue) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & !is.na(df$padj) & df$padj < 0.05
  df$p005      <- df$tested & df$pvalue < 0.005
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$p005_flip <- df$p005 & df$sign_flip
  lfc_cut      <- log2(1.5)
  df$paper_deg_bug <- df$p005 & abs(df$buggy_lfc) > lfc_cut
  df$paper_deg_fix <- df$p005 & abs(df$fixed_lfc) > lfc_cut

  annotate_sub <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$feature_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$feature_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.4f (❌) vs fixed=%.4f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  flips_df <- annotate_sub(df[df$sign_flip, , drop = FALSE])
  if (nrow(flips_df) > 0) flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]

  p005_affected <- annotate_sub(df[df$p005 & (df$abs_delta >= 0.5 | df$paper_deg_bug != df$paper_deg_fix), , drop = FALSE])
  if (nrow(p005_affected) > 0) p005_affected <- p005_affected[order(-p005_affected$abs_delta), , drop = FALSE]

  list(
    biotype = biotype,
    contrast = comp,
    fit_type = fit_type,
    use_published_sf = use_published_sf,
    max_norm_recon_err = max_recon_err,
    n_replaceable_samples = sum(dds$replaceable),
    n_genes_tested = sum(df$tested),
    n_sig05 = sum(df$sig05),
    n_p005 = sum(df$p005),
    n_replaced = sum(df$is_replaced),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = sum(df$sig_flip),
    n_p005_flips = sum(df$p005_flip),
    n_sig_delta_ge_1 = sum(df$sig05 & df$abs_delta >= 1.0),
    n_p005_delta_ge_1 = sum(df$p005 & df$abs_delta >= 1.0),
    max_abs_delta_sig = if (any(df$sig05)) max(df$abs_delta[df$sig05]) else 0,
    max_abs_delta_p005 = if (any(df$p005)) max(df$abs_delta[df$p005]) else 0,
    max_abs_delta_all = if (any(df$tested)) max(df$abs_delta[df$tested]) else 0,
    paper_deg_bug_n = sum(df$paper_deg_bug),
    paper_deg_fix_n = sum(df$paper_deg_fix),
    paper_deg_only_bug = sum(df$paper_deg_bug & !df$paper_deg_fix),
    paper_deg_only_fix = sum(!df$paper_deg_bug & df$paper_deg_fix),
    flips_voom_agree_fixed = if (nrow(flips_df) > 0) sum(flips_df$voom_agrees_fixed) else 0L,
    flips_wilcox_agree_fixed = if (nrow(flips_df) > 0) sum(flips_df$wilcox_agrees_fixed) else 0L,
    p005_affected_voom_agree_fixed = if (nrow(p005_affected) > 0) sum(p005_affected$voom_agrees_fixed) else 0L,
    p005_affected_wilcox_agree_fixed = if (nrow(p005_affected) > 0) sum(p005_affected$wilcox_agrees_fixed) else 0L,
    p005_affected_features = p005_affected,
    top_flips = head(flips_df, 10)
  )
}

# Verify published Table 2A & Table 3A normalized means directly from GEO matrices
norm_iso <- read.delim(file.path(base_dir, "norm_isomiR.tsv"), check.names = FALSE)
rownames(norm_iso) <- norm_iso[[1]]; norm_iso <- as.matrix(norm_iso[, -1])
pub_check <- data.frame(
  feature_id = c(
    "hsa-miR-100-5p&iso_add3p:1&iso-23-BRS28UEY0N",
    "hsa-miR-181a-2-3p&NA&iso-22-05X17UNLJ",
    "hsa-miR-187-3p&iso_add3p:1&iso-23-W4WY9YJ1DZ",
    "hsa-miR-193a-5p&NA&iso-22-93NYMJ5EL",
    "hsa-miR-221-3p&iso_add3p:1&iso-24-FXJYWV93K3"
  ),
  pub_BPH_mean = c(685.621, 145.437, 364.586, 321.182, 180.426),
  pub_PCa_mean = c(323.696,  57.259, 124.921, 195.952,  55.455),
  stringsAsFactors = FALSE
)
pub_check$calc_BPH_mean <- round(rowMeans(norm_iso[pub_check$feature_id, 1:4]), 3)
pub_check$calc_PCa_mean <- round(rowMeans(norm_iso[pub_check$feature_id, 5:16]), 3)
pub_check$exact_match   <- (pub_check$pub_BPH_mean == pub_check$calc_BPH_mean) &
                           (pub_check$pub_PCa_mean == pub_check$calc_PCa_mean)

cat("=== Published Table 2A Mean Verification ===\n")
print(pub_check)
stopifnot(all(pub_check$exact_match))

# Primary runs: standard DESeq2 estimateSizeFactors + parametric fit across all 3 biotypes x 2 primary contrasts
# Plus published-sizeFactor sensitivity on flagship tRFs PB.PC vs BPH.PA and tRFs PCa vs BPH
runs <- list(
  tRFs_PBPC_vs_BPHPA       = run_contrast("tRFs",   "PBPC_vs_BPHPA", "parametric", FALSE),
  tRFs_PBPC_vs_BPHPA_pubSF = run_contrast("tRFs",   "PBPC_vs_BPHPA", "parametric", TRUE),
  tRFs_PCa_vs_BPH          = run_contrast("tRFs",   "PCa_vs_BPH",    "parametric", FALSE),
  tRFs_PCa_vs_BPH_pubSF    = run_contrast("tRFs",   "PCa_vs_BPH",    "parametric", TRUE),
  isomiR_PBPC_vs_BPHPA     = run_contrast("isomiR", "PBPC_vs_BPHPA", "parametric", FALSE),
  isomiR_PCa_vs_BPH        = run_contrast("isomiR", "PCa_vs_BPH",    "parametric", FALSE),
  miRNA_PBPC_vs_BPHPA      = run_contrast("miRNA",  "PBPC_vs_BPHPA", "parametric", FALSE),
  miRNA_PCa_vs_BPH         = run_contrast("miRNA",  "PCa_vs_BPH",    "parametric", FALSE)
)

cat("\n=== PMC13409904 SUMMARY ACROSS BIOTYPES & CONTRASTS ===\n")
for (nm in names(runs)) {
  r <- runs[[nm]]
  cat(sprintf("%-26s | tested=%4d rep=%2d | padj<.05=%d | p<.005=%2d | tot_flip=%2d (voom=%2d, AUC=%2d) | sig05_flip=%d | p005_flip=%d | p005_d>=1=%d | max_d_sig=%.4f max_d_p005=%.4f max_d_all=%.4f | paper_DEGs(bug->fix)=%d->%d (FP=%d,FN=%d)\n",
              nm, r$n_genes_tested, r$n_replaced, r$n_sig05, r$n_p005,
              r$n_total_flips, r$flips_voom_agree_fixed, r$flips_wilcox_agree_fixed,
              r$n_sig_flips, r$n_p005_flips, r$n_p005_delta_ge_1,
              r$max_abs_delta_sig, r$max_abs_delta_p005, r$max_abs_delta_all,
              r$paper_deg_bug_n, r$paper_deg_fix_n, r$paper_deg_only_bug, r$paper_deg_only_fix))
}

cat("\n=== Paper-Threshold (p < 0.005) Affected Features in tRFs PB.PC vs BPH.PA ===\n")
print(runs$tRFs_PBPC_vs_BPHPA$p005_affected_features[, c(
  "feature_id", "pvalue", "padj", "mle_lfc", "buggy_lfc", "fixed_lfc", "abs_delta",
  "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "wilcox_agrees_fixed",
  "paper_deg_bug", "paper_deg_fix", "n_samples_replaced"
)])

out_payload <- list(
  pmcid = "PMC13409904",
  classification = "REPLAYED_SHIFT_ONLY",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version  = as.character(packageVersion("limma")),
  table2a_verification = pub_check,
  runs = runs
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_payload, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved replay JSON ->", out_json, "\n")
