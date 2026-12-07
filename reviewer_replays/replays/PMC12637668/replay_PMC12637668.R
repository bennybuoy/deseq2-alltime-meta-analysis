#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12637668)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12637668
# ---------------------------------------------------------------------------
# Standalone replay for PMC12637668 (bioRxiv, 2025-11-05; DOI: 10.1101/2025.11.03.686315)
# Paper: "Labile iron overload reprograms microglia and neurons for lipid droplet synthesis in the aging brain"
# Public dataset reanalyzed with DESeq2 + apeglm: GSE208386 (mouse hippocampal microglia, 3- vs 16-month, both sexes)
# Author-provided count matrix: GSE208386_all_bulk_RNAseq_data_after_combatseq_20220630.csv.gz (5,646 genes x 64 samples, raw integer ComBat-seq counts)
# Primary contrast: PBS 3-month (n=8: 4F+4M) vs PBS 16-month (n=9: 5F+4M), design = ~ age, Wald test + lfcShrink(type = "apeglm")
# Paper DEG cutoff: padj < 0.05 & |log2FC| > 1

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()
args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12637668")
}
out_json <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(data_dir, "replay_result.json")
}

csv_path <- file.path(data_dir, "GSE208386_all_bulk_RNAseq_data_after_combatseq_20220630.csv.gz")
raw_df <- read.csv(csv_path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
cnt_all <- as.matrix(raw_df)
storage.mode(cnt_all) <- "integer"

# Parse sample metadata from column names: e.g., F_03_PBS_1, M_16_PBS_4
parts <- strsplit(colnames(cnt_all), "_")
meta_all <- data.frame(
  sample    = colnames(cnt_all),
  sex       = sapply(parts, `[`, 1),
  age_mo    = as.integer(sapply(parts, `[`, 2)),
  treatment = sapply(parts, `[`, 3),
  rep       = sapply(parts, `[`, 4),
  stringsAsFactors = FALSE
)
rownames(meta_all) <- meta_all$sample

cat(sprintf("Loaded GSE208386 ComBat-seq count matrix: %d genes x %d samples (all integer=%s)\n",
            nrow(cnt_all), ncol(cnt_all), all(cnt_all == floor(cnt_all))))

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_audit <- function(label, cnt_sub, meta_sub, design_formula, coef_name, voom_coef, pos_idx, neg_idx,
                      paper_genes = c("Fth1", "Ftl1", "Slc40a1", "Tfrc", "Ncoa4", "Hmox1", "Gpx4", "Slc7a11", "Plin2", "Plin3")) {
  cat(sprintf("\n================ %s ================\n", label))
  keep <- rowSums(cnt_sub) >= 10L
  cnt_f <- cnt_sub[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta_sub, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  stopifnot(identical(res_bug$padj, res_fix$padj))

  # limma-voom comparator
  mm <- model.matrix(design_formula, data = meta_sub)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")

  raw_c  <- counts(dds, replaced = FALSE)
  rep_c  <- if (has_rep) counts(dds, replaced = TRUE) else raw_c
  norm_c <- counts(dds, normalized = TRUE)
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  df <- data.frame(
    gene_id     = rownames(dds),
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
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & (df$padj < 0.05)
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$deg_bug   <- df$sig05 & (abs(df$buggy_lfc) > 1.0)
  df$deg_fix   <- df$sig05 & (abs(df$fixed_lfc) > 1.0)

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_replaced        <- sum(df$is_replaced)
  n_total_flips     <- sum(df$sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_c[g, ], pos_idx, neg_idx))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$replaced_samples <- sapply(sub_df$gene_id, function(g) {
      idx <- which(raw_c[g, ] != rep_c[g, ])
      if (length(idx) == 0) return("")
      paste(sprintf("%s:%d->%d", colnames(raw_c)[idx], raw_c[g, idx], rep_c[g, idx]), collapse = "; ")
    })
    sub_df
  }

  sig_flips_df <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
  all_flips_df <- add_details(df[df$sign_flip, , drop = FALSE][order(-df$abs_delta[df$sign_flip]), , drop = FALSE])
  rep_df       <- add_details(df[df$is_replaced, , drop = FALSE][order(-df$abs_delta[df$is_replaced]), , drop = FALSE])
  paper_sub    <- add_details(df[df$gene_id %in% paper_genes, , drop = FALSE])

  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  cls <- if (n_replaced == 0L) {
    "REPLAYED_ZERO_REPLACED"
  } else if (n_sig_flips > 0L) {
    "REPLAYED_SIG_FLIP"
  } else {
    "REPLAYED_SHIFT_ONLY"
  }

  cat(sprintf("Classification=%s | n_replaceable=%d | tested=%d | sig05=%d | replaced=%d | flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f\n",
              cls, sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced, n_total_flips, n_sig_flips,
              n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("voom agree (sig_flips): %d/%d | Wilcox AUC agree (sig_flips): %d/%d\n",
              voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))
  cat(sprintf("Paper cutoff (padj<0.05 & |LFC|>1): deg_bug=%d | deg_fix=%d | only_bug=%d | only_fix=%d\n",
              sum(df$deg_bug), sum(df$deg_fix), sum(df$deg_bug & !df$deg_fix), sum(!df$deg_bug & df$deg_fix)))

  if (nrow(sig_flips_df) > 0) {
    cat("Significant sign flips:\n")
    print(sig_flips_df[, c("gene_id","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","replaced_samples")])
  } else if (nrow(rep_df) > 0) {
    cat("Top replaced genes (by |delta|):\n")
    print(head(rep_df[, c("gene_id","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","sign_flip","voom_lfc","wilcox_auc","replaced_samples")], 15))
  }

  # Also check VST Fth1 medians for Fig 1D verification on primary
  fth1_vst <- NULL
  if ("Fth1" %in% rownames(dds)) {
    vsd <- tryCatch(assay(varianceStabilizingTransformation(dds, blind = TRUE)), error = function(e) NULL)
    if (!is.null(vsd)) {
      fth1_vst <- list(
        neg_median = round(median(vsd["Fth1", neg_idx]), 4),
        pos_median = round(median(vsd["Fth1", pos_idx]), 4),
        neg_vals   = round(as.numeric(vsd["Fth1", neg_idx]), 4),
        pos_vals   = round(as.numeric(vsd["Fth1", pos_idx]), 4)
      )
      cat(sprintf("Fig 1D check — Fth1 VST median: ref=%.3f vs pos=%.3f\n", fth1_vst$neg_median, fth1_vst$pos_median))
    }
  }

  list(
    model = label,
    design = deparse(design_formula),
    coef_name = coef_name,
    classification = cls,
    n_samples = ncol(dds),
    n_pos_group = length(pos_idx),
    n_neg_group = length(neg_idx),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    has_replace_counts_assay = has_rep,
    n_genes_input = as.integer(nrow(cnt_f)),
    n_genes_tested = as.integer(n_genes_tested),
    n_sig05 = as.integer(n_sig05),
    n_replaced = as.integer(n_replaced),
    n_total_flips = as.integer(n_total_flips),
    n_sig_flips = as.integer(n_sig_flips),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    limma_voom_agree_sig_flips = sprintf("%d/%d", voom_agree_n, n_sig_flips),
    wilcoxon_auc_agree_sig_flips = sprintf("%d/%d", wilcox_agree_n, n_sig_flips),
    paper_cutoff_check = list(
      cutoff = "padj < 0.05 & |log2FC| > 1.0",
      n_deg_buggy = as.integer(sum(df$deg_bug)),
      n_deg_fixed = as.integer(sum(df$deg_fix)),
      n_only_buggy = as.integer(sum(df$deg_bug & !df$deg_fix)),
      n_only_fixed = as.integer(sum(!df$deg_bug & df$deg_fix))
    ),
    fth1_vst_check = fth1_vst,
    sig_flips = if (nrow(sig_flips_df) > 0) sig_flips_df[, c("gene_id","baseMean","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","voom_padj","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced","replaced_samples","deg_bug","deg_fix")] else list(),
    top_all_flips = if (nrow(all_flips_df) > 0) head(all_flips_df[, c("gene_id","baseMean","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","replaced_samples")], 15) else list(),
    top_replaced = if (nrow(rep_df) > 0) head(rep_df[, c("gene_id","baseMean","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","sign_flip","voom_lfc","wilcox_auc","replaced_samples")], 15) else list(),
    paper_named_genes_check = paper_sub[, c("gene_id","buggy_lfc","fixed_lfc","padj","is_replaced","abs_delta","voom_lfc","wilcox_auc")]
  )
}

# 1. PRIMARY: PBS 3m (n=8) vs PBS 16m (n=9), ~ age (matches Fig 1D 8 vs 9 dots & Methods "3- vs 16-month, both sexes")
idx_prim <- meta_all$treatment == "PBS" & meta_all$age_mo %in% c(3L, 16L)
meta_prim <- meta_all[idx_prim, , drop = FALSE]
meta_prim$age <- factor(paste0("m", meta_prim$age_mo), levels = c("m3", "m16"))
res_prim <- run_audit(
  label = "primary_PBS_16m_vs_3m_pooled_sex",
  cnt_sub = cnt_all[, idx_prim, drop = FALSE],
  meta_sub = meta_prim,
  design_formula = ~ age,
  coef_name = "age_m16_vs_m3",
  voom_coef = "agem16",
  pos_idx = which(meta_prim$age == "m16"),
  neg_idx = which(meta_prim$age == "m3")
)

# 2. SENSITIVITY A: All 53 PBS samples across 8 ages, ~ age, contrast 16m vs 3m
idx_pbs <- meta_all$treatment == "PBS"
meta_pbs <- meta_all[idx_pbs, , drop = FALSE]
meta_pbs$age <- factor(paste0("m", meta_pbs$age_mo), levels = c("m3", "m6", "m9", "m12", "m14", "m16", "m19", "m24"))
res_pbs53 <- run_audit(
  label = "sensitivity_all_PBS_53_16m_vs_3m",
  cnt_sub = cnt_all[, idx_pbs, drop = FALSE],
  meta_sub = meta_pbs,
  design_formula = ~ age,
  coef_name = "age_m16_vs_m3",
  voom_coef = "agem16",
  pos_idx = which(meta_pbs$age == "m16"),
  neg_idx = which(meta_pbs$age == "m3")
)

# 3. SENSITIVITY B: PBS 3m vs 16m with sex covariate (~ sex + age; cell sizes 4,4,5,4 -> max n=5 < 7)
meta_sex <- meta_prim
meta_sex$sex <- factor(meta_sex$sex, levels = c("F", "M"))
res_sex <- run_audit(
  label = "sensitivity_PBS_16m_vs_3m_sex_adjusted",
  cnt_sub = cnt_all[, idx_prim, drop = FALSE],
  meta_sub = meta_sex,
  design_formula = ~ sex + age,
  coef_name = "age_m16_vs_m3",
  voom_coef = "agem16",
  pos_idx = which(meta_sex$age == "m16"),
  neg_idx = which(meta_sex$age == "m3")
)

# 4. SENSITIVITY C: All 3m (incl. 3 LPS -> n=11) vs 16m (n=9), ~ age
idx_all316 <- meta_all$age_mo %in% c(3L, 16L)
meta_all316 <- meta_all[idx_all316, , drop = FALSE]
meta_all316$age <- factor(paste0("m", meta_all316$age_mo), levels = c("m3", "m16"))
res_all316 <- run_audit(
  label = "sensitivity_all_16m_vs_3m_incl_LPS",
  cnt_sub = cnt_all[, idx_all316, drop = FALSE],
  meta_sub = meta_all316,
  design_formula = ~ age,
  coef_name = "age_m16_vs_m3",
  voom_coef = "agem16",
  pos_idx = which(meta_all316$age == "m16"),
  neg_idx = which(meta_all316$age == "m3")
)

out_obj <- list(
  pmcid = "PMC12637668",
  doi = "10.1101/2025.11.03.686315",
  classification = res_prim$classification,
  deseq2_version_replay = as.character(packageVersion("DESeq2")),
  apeglm_version_replay = as.character(packageVersion("apeglm")),
  limma_version_replay = as.character(packageVersion("limma")),
  shrinkage_type = "apeglm",
  primary = res_prim,
  sensitivities = list(
    all_PBS_53_16m_vs_3m = res_pbs53,
    PBS_16m_vs_3m_sex_adjusted = res_sex,
    all_16m_vs_3m_incl_LPS = res_all316
  ),
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\n=== DONE! Wrote:", out_json, "in", out_obj$elapsed_sec, "sec ===\n")
