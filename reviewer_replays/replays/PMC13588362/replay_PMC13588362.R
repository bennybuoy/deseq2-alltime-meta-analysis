#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13588362)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13588362
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement replay for PMC13588362
# Paper: "A microbiome-metabolome signature associated with pediatric severe asthma"
#        PLoS ONE (Sep 2026), DOI: 10.1371/journal.pone.0358560
# Data:  Recherche Data Gouv DOI 10.57745/LL3TFW (CLASSE_ASV_TABLE_FROGS.tab,
#        CLASSE_TAX_TABLE_FROGS.tab, CLASSE_SAMPLE_TABLE.tab)
# Design: ~ asthma (Severe n=20 vs No n=10) at ASV & Genus levels, and
#         ~ exacerbation (Exacerb n=13 vs Controlled n=7 within Severe) at ASV level.
# Methods: DESeq2 v1.46.0 (poscounts size factors, parametric dispersion fit, Wald test,
#          apeglm LFC shrinkage); prefilter prevalence >= 10% & total rel abundance >= 0.01%.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13588362")
out_json <- file.path(data_dir, "replay_PMC13588362_results.json")

asv <- read.table(file.path(data_dir, "CLASSE_ASV_TABLE_FROGS.tab"),
                  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
tax <- read.table(file.path(data_dir, "CLASSE_TAX_TABLE_FROGS.tab"),
                  header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
meta <- read.table(file.path(data_dir, "CLASSE_SAMPLE_TABLE.tab"),
                   header = TRUE, sep = "\t", check.names = FALSE)

meta$col_id <- gsub("_", "", meta$sample)
stopifnot(all(meta$col_id %in% colnames(asv)))
asv <- asv[, meta$col_id]
rownames(meta) <- meta$col_id

mat <- round(as.matrix(asv))
stopifnot(all(as.matrix(asv) == mat))
storage.mode(mat) <- "integer"

compute_wilcox_auc <- function(norm_mat, grp_bool) {
  # grp_bool: TRUE = case (numerator), FALSE = control (denominator)
  # AUC > 0.5 => positive direction (case > control); AUC < 0.5 => negative
  n1 <- sum(grp_bool)
  n0 <- sum(!grp_bool)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[grp_bool]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

run_contrast <- function(cnt_mat, col_df, design_formula, coef_name, case_mask, tax_lookup = NULL, label = "") {
  dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_df, design = design_formula)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, fitType = "parametric", quiet = TRUE)

  res_unshrunk <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  # Orthogonal 1: limma-voom
  dge <- DGEList(counts = cnt_mat)
  dge <- calcNormFactors(dge, method = "TMMwsp")
  mm <- model.matrix(design_formula, data = col_df)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  limma_lfc <- fit$coefficients[, 2]

  # Orthogonal 2: Wilcoxon AUC on DESeq2 normalized raw counts AND replaced counts
  norm_raw <- counts(dds, normalized = TRUE)
  norm_rep <- counts(dds_rep, normalized = TRUE)
  auc_raw <- compute_wilcox_auc(norm_raw, case_mask)
  auc_rep <- compute_wilcox_auc(norm_rep, case_mask)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_raw <- res_unshrunk$log2FoldChange
  padj <- res_unshrunk$padj
  replaced <- if ("replace" %in% colnames(mcols(dds))) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(cnt_mat))
  replaced[is.na(replaced)] <- FALSE

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- valid & !is.na(padj) & (padj < 0.05)
  delta <- abs(lfc_bug - lfc_fix)

  flip_all <- valid & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  flip_sig <- sig & flip_all

  # Agreement with limma-voom and Wilcoxon AUC (among significant flips and all significant)
  limma_agree_bug_sig <- if (any(sig)) mean(sign(lfc_bug[sig]) == sign(limma_lfc[sig]), na.rm = TRUE) else NA
  limma_agree_fix_sig <- if (any(sig)) mean(sign(lfc_fix[sig]) == sign(limma_lfc[sig]), na.rm = TRUE) else NA
  auc_raw_sign <- ifelse(auc_raw > 0.5, 1, ifelse(auc_raw < 0.5, -1, 0))
  auc_rep_sign <- ifelse(auc_rep > 0.5, 1, ifelse(auc_rep < 0.5, -1, 0))
  auc_agree_bug_sig <- if (any(sig)) mean(sign(lfc_bug[sig]) == auc_raw_sign[sig], na.rm = TRUE) else NA
  auc_agree_fix_sig <- if (any(sig)) mean(sign(lfc_fix[sig]) == auc_raw_sign[sig], na.rm = TRUE) else NA

  cat(sprintf("\n================ %s ================\n", label))
  cat(sprintf("n_genes_tested=%d | n_replaceable_samples=%d | n_replaced=%d | n_sig(padj<0.05)=%d\n",
              nrow(cnt_mat), sum(dds$replaceable), sum(replaced), sum(sig)))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              sum(flip_all), sum(flip_sig), sum(sig & delta >= 1.0),
              if (any(sig)) max(delta[sig]) else 0,
              if (any(valid)) max(delta[valid]) else 0))
  cat(sprintf("limma-voom agree (sig): bug=%.3f fix=%.3f | Wilcoxon AUC agree (sig): bug=%.3f fix=%.3f\n",
              limma_agree_bug_sig, limma_agree_fix_sig, auc_agree_bug_sig, auc_agree_fix_sig))

  flip_details <- list()
  if (any(flip_sig)) {
    idx <- which(flip_sig)
    idx <- idx[order(-delta[idx])]
    cat("\nSignificant sign flips (❌ buggy default vs ✅ replacement-consistent fixed):\n")
    for (i in idx) {
      fid <- rownames(cnt_mat)[i]
      gname <- if (!is.null(tax_lookup) && fid %in% rownames(tax_lookup)) paste0(tax_lookup[fid, "Genus"], " (", tax_lookup[fid, "Species"], ")") else fid
      raw_case <- cnt_mat[i, case_mask]
      raw_ctrl <- cnt_mat[i, !case_mask]
      rep_case <- counts(dds_rep)[i, case_mask]
      rep_ctrl <- counts(dds_rep)[i, !case_mask]
      cat(sprintf("  %s [%s]: padj=%.4g | lfc_bug=%+.4f ❌ vs lfc_fix=%+.4f ✅ (lfc_unshrunk=%+.4f) | |Δ|=%.4f | limma=%+.4f | AUC_raw=%.3f AUC_rep=%.3f\n",
                  fid, gname, padj[i], lfc_bug[i], lfc_fix[i], lfc_raw[i], delta[i], limma_lfc[i], auc_raw[i], auc_rep[i]))
      cat(sprintf("    raw case (n=%d): max=%d, nonzero=%d, sum=%d | raw ctrl (n=%d): max=%d, nonzero=%d, sum=%d\n",
                  length(raw_case), max(raw_case), sum(raw_case > 0), sum(raw_case),
                  length(raw_ctrl), max(raw_ctrl), sum(raw_ctrl > 0), sum(raw_ctrl)))
      cat(sprintf("    rep case: max=%d, sum=%d | rep ctrl: max=%d, sum=%d\n",
                  max(rep_case), sum(rep_case), max(rep_ctrl), sum(rep_ctrl)))
      flip_details[[length(flip_details) + 1]] <- list(
        feature = fid,
        annotation = gname,
        baseMean = unname(res_unshrunk$baseMean[i]),
        padj = unname(padj[i]),
        lfc_unshrunk = unname(lfc_raw[i]),
        lfc_bug = unname(lfc_bug[i]),
        lfc_fix = unname(lfc_fix[i]),
        abs_delta = unname(delta[i]),
        direction_label = sprintf("bug=%+.3f ❌ vs fix=%+.3f ✅", lfc_bug[i], lfc_fix[i]),
        limma_voom_lfc = unname(limma_lfc[i]),
        limma_agrees_with = ifelse(sign(limma_lfc[i]) == sign(lfc_fix[i]), "fixed", "buggy"),
        wilcox_auc_raw = unname(auc_raw[i]),
        wilcox_auc_rep = unname(auc_rep[i]),
        wilcox_agrees_with = ifelse(auc_raw_sign[i] == sign(lfc_fix[i]), "fixed", ifelse(auc_raw_sign[i] == sign(lfc_bug[i]), "buggy", "tie")),
        raw_case_max = max(raw_case), raw_case_nonzero = sum(raw_case > 0), raw_case_sum = sum(raw_case),
        raw_ctrl_max = max(raw_ctrl), raw_ctrl_nonzero = sum(raw_ctrl > 0), raw_ctrl_sum = sum(raw_ctrl),
        rep_case_max = max(rep_case), rep_ctrl_max = max(rep_ctrl)
      )
    }
  }

  # Also list top significant shifts with |delta| >= 1
  sig_shifts <- list()
  shift_idx <- which(sig & delta >= 1.0)
  if (length(shift_idx) > 0) {
    shift_idx <- shift_idx[order(-delta[shift_idx])]
    for (i in shift_idx) {
      fid <- rownames(cnt_mat)[i]
      gname <- if (!is.null(tax_lookup) && fid %in% rownames(tax_lookup)) paste0(tax_lookup[fid, "Genus"], " (", tax_lookup[fid, "Species"], ")") else fid
      sig_shifts[[length(sig_shifts) + 1]] <- list(
        feature = fid, annotation = gname, padj = unname(padj[i]),
        lfc_unshrunk = unname(lfc_raw[i]), lfc_bug = unname(lfc_bug[i]),
        lfc_fix = unname(lfc_fix[i]), abs_delta = unname(delta[i]),
        is_sign_flip = unname(flip_sig[i]),
        limma_voom_lfc = unname(limma_lfc[i]), wilcox_auc_raw = unname(auc_raw[i])
      )
    }
  }

  list(
    contrast = label,
    coef = coef_name,
    n_case = sum(case_mask),
    n_ctrl = sum(!case_mask),
    n_genes_tested = nrow(cnt_mat),
    n_replaceable_samples = sum(dds$replaceable),
    n_replaced = sum(replaced),
    n_sig_padj05 = sum(sig),
    n_total_flips = sum(flip_all),
    n_sig_flips = sum(flip_sig),
    n_sig_delta_ge_1 = sum(sig & delta >= 1.0),
    max_abs_delta_sig = if (any(sig)) max(delta[sig]) else 0,
    max_abs_delta_all = if (any(valid)) max(delta[valid]) else 0,
    limma_voom_agree_bug_sig = limma_agree_bug_sig,
    limma_voom_agree_fix_sig = limma_agree_fix_sig,
    wilcox_auc_agree_bug_sig = auc_agree_bug_sig,
    wilcox_auc_agree_fix_sig = auc_agree_fix_sig,
    sig_flip_features = flip_details,
    sig_delta_ge_1_features = sig_shifts
  )
}

# 1. SA vs NA (ASV level: prev >= 10% & total relative abundance >= 0.01%)
prev <- rowMeans(mat > 0)
rel_tot <- rowSums(mat) / sum(mat)
keep_asv <- (prev >= 0.10) & (rel_tot >= 0.0001)
sub_asv <- mat[keep_asv, , drop = FALSE]
meta$asthma <- factor(meta$asthma, levels = c("No", "Severe"))

res_asv_sa <- run_contrast(
  cnt_mat = sub_asv, col_df = meta, design_formula = ~ asthma,
  coef_name = "asthma_Severe_vs_No", case_mask = (meta$asthma == "Severe"),
  tax_lookup = tax, label = "SA_vs_NA_ASV (n=20 vs 10)"
)

# 2. SA vs NA (Genus level: tax_glom excluding unknown/Multi-affiliation, prev>=10% & rel>=0.01%)
keep_named <- !(tax$Genus %in% c("unknown genus", "Multi-affiliation", ""))
g_mat_all <- rowsum(mat[keep_named, ], group = tax$Genus[keep_named])
keep_g <- (rowMeans(g_mat_all > 0) >= 0.10) & ((rowSums(g_mat_all) / sum(g_mat_all)) >= 0.0001)
sub_g <- g_mat_all[keep_g, , drop = FALSE]

res_genus_sa <- run_contrast(
  cnt_mat = sub_g, col_df = meta, design_formula = ~ asthma,
  coef_name = "asthma_Severe_vs_No", case_mask = (meta$asthma == "Severe"),
  tax_lookup = NULL, label = "SA_vs_NA_Genus (n=20 vs 10)"
)

# 3. SA-FE vs SA-nFE (ASV level within Severe asthma: 13 Exacerb vs 7 Controlled)
sa_idx <- meta$asthma == "Severe"
meta_sa <- meta[sa_idx, , drop = FALSE]
meta_sa$exacerbation <- factor(meta_sa$exacerbation, levels = c("Controlled", "Exacerb"))
sub_sa <- sub_asv[, sa_idx, drop = FALSE]
sub_sa <- sub_sa[rowSums(sub_sa) > 0, , drop = FALSE]

res_asv_fe <- run_contrast(
  cnt_mat = sub_sa, col_df = meta_sa, design_formula = ~ exacerbation,
  coef_name = "exacerbation_Exacerb_vs_Controlled", case_mask = (meta_sa$exacerbation == "Exacerb"),
  tax_lookup = tax, label = "SA_FE_vs_nFE_ASV (n=13 vs 7)"
)

out <- list(
  pmcid = "PMC13588362",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    SA_vs_NA_ASV = res_asv_sa,
    SA_vs_NA_Genus = res_genus_sa,
    SA_FE_vs_nFE_ASV = res_asv_fe
  )
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, pretty = TRUE, auto_unbox = TRUE)
cat("\nSaved results to:", out_json, "\n")
