#!/usr/bin/env Rscript
# ==============================================================================
# run_multi_method_comparators.R
# ==============================================================================
# Runs independent differential-expression comparators on a standardized
# publication-associated count-matrix replay bundle:
#   1. edgeR 4.4.0 Quasi-Likelihood (default robust = FALSE)
#   2. edgeR 4.4.0 Quasi-Likelihood (outlier-robust robust = TRUE)
#   3. limma-voom (Option A: exact direct WLS coefficient, immune to LIMMA-04)
#   4. limma-voomWithQualityWeights (Option A: exact direct WLS, immune to LIMMA-04)
#   5. Side-by-side LIMMA-04 live demonstration on eligible multi-column designs
#      (Option B: cell-means ~ 0 + ctrl + case + covariates + contrasts.fit()
#       vs Option A exact WLS, measuring exact SE bias & BH call changes)
#   6. Marginal Wilcoxon rank-sum AUC imported from deseq2_gene_table.tsv.gz
#
# Usage:
#   Rscript run_multi_method_comparators.R <bundle_dir> <out_json> [--skip-edger="reason"]
# ==============================================================================

suppressPackageStartupMessages({
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript run_multi_method_comparators.R <bundle_dir> <out_json>")
}
bundle_dir <- args[1]
out_json   <- args[2]
skip_edger_reason <- NULL
if (length(args) >= 3L) {
  for (a in args[3:length(args)]) {
    if (grepl("^--skip-edger=", a)) {
      skip_edger_reason <- sub("^--skip-edger=", "", a)
    }
  }
}
t0 <- proc.time()[["elapsed"]]

# 1. Load standardized bundle inputs
contrast_info <- fromJSON(file.path(bundle_dir, "contrast.json"), simplifyVector = TRUE)
pmcid <- if (!is.null(contrast_info$extra$pmcid)) contrast_info$extra$pmcid else basename(bundle_dir)

cts_df <- read.delim(gzfile(file.path(bundle_dir, "counts.tsv.gz")), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(cts_df[[1]])
cts <- as.matrix(cts_df[, -1, drop = FALSE])
rownames(cts) <- gene_ids
storage.mode(cts) <- "numeric"

X_df <- read.delim(file.path(bundle_dir, "design_X.tsv"), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE, colClasses = c("character"))
sample_ids <- as.character(X_df[[1]])
X <- apply(X_df[, -1, drop = FALSE], 2, as.numeric)
if (is.null(dim(X))) X <- matrix(X, ncol = ncol(X_df) - 1L, dimnames = list(sample_ids, colnames(X_df)[-1]))
rownames(X) <- sample_ids

# Align samples strictly
stopifnot(all(sample_ids %in% colnames(cts)))
cts <- cts[, sample_ids, drop = FALSE]

deseq_tbl <- read.delim(gzfile(file.path(bundle_dir, "deseq2_gene_table.tsv.gz")), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
rownames(deseq_tbl) <- as.character(deseq_tbl$gene)

# Locate target contrast vector
cvec <- as.numeric(contrast_info$contrast)
stopifnot(length(cvec) == ncol(X))
nz_idx <- which(abs(cvec) > 1e-12)
is_direct_single_coef <- (length(nz_idx) == 1L && abs(cvec[nz_idx] - 1) < 1e-12)
direct_coef_idx <- if (is_direct_single_coef) nz_idx[1] else NA_integer_

# Helper: exact GLS reparameterization if contrast is not already a single unit column of X
reparam_for_exact_gls <- function(X_mat, c_vec) {
  p <- ncol(X_mat)
  nz <- which(abs(c_vec) > 1e-12)
  if (length(nz) == 1L && abs(c_vec[nz] - 1) < 1e-12) {
    return(list(X_reparam = X_mat, coef_idx = nz[1], reparameterized = FALSE))
  }
  # Construct invertible T where row 1 is c_vec and remaining rows span complement
  C_row <- matrix(c_vec, nrow = 1)
  qr_c <- qr(t(C_row))
  Q_full <- qr.Q(qr_c, complete = TRUE)
  # First column of Q_full is parallel to c_vec; replace with exact c_vec / ||c_vec||^2 so beta_1 = c' beta
  T_mat <- rbind(c_vec, t(Q_full[, -1, drop = FALSE]))
  T_inv <- solve(T_mat)
  X_new <- X_mat %*% T_inv
  colnames(X_new) <- c("TARGET_CONTRAST", paste0("ORTH_", seq_len(p - 1L)))
  list(X_reparam = X_new, coef_idx = 1L, reparameterized = TRUE)
}

rp <- reparam_for_exact_gls(X, cvec)
X_exact <- rp$X_reparam
coef_exact <- rp$coef_idx

# 2. Build DGEList + TMM normalization
dge <- DGEList(counts = cts)
dge <- calcNormFactors(dge, method = "TMM")

# 3. edgeR Quasi-Likelihood: default (robust = FALSE) and outlier-robust (robust = TRUE)
run_edger_ql <- function(dge_obj, design_mat, c_vec, robust_flag) {
  tryCatch({
    y <- estimateDisp(dge_obj, design_mat, robust = robust_flag)
    fit <- glmQLFit(y, design_mat, robust = robust_flag)
    qlf <- glmQLFTest(fit, contrast = c_vec)
    tt <- topTags(qlf, n = Inf, sort.by = "none")$table
    list(ok = TRUE, table = tt)
  }, error = function(e) {
    list(ok = FALSE, error = conditionMessage(e))
  })
}

edger_def <- if (!is.null(skip_edger_reason)) list(ok = FALSE, error = skip_edger_reason) else run_edger_ql(dge, X, cvec, robust_flag = FALSE)
edger_rob <- if (!is.null(skip_edger_reason)) list(ok = FALSE, error = skip_edger_reason) else run_edger_ql(dge, X, cvec, robust_flag = TRUE)

# 4. limma-voom & limma-voomWithQualityWeights (Option A: Exact GLS, immune to LIMMA-04)
run_limma_exact <- function(dge_obj, X_ex, coef_i, use_qw = FALSE) {
  tryCatch({
    v <- if (use_qw) {
      suppressWarnings(voomWithQualityWeights(dge_obj, X_ex, plot = FALSE))
    } else {
      voom(dge_obj, X_ex, plot = FALSE)
    }
    fit <- lmFit(v, X_ex)
    eb <- eBayes(fit, robust = TRUE)
    tt <- topTable(eb, coef = coef_i, number = Inf, sort.by = "none")
    list(
      ok = TRUE,
      v = v,
      fit = fit,
      eb = eb,
      table = tt,
      stdev_unscaled = fit$stdev.unscaled[, coef_i],
      sample_weights = if (use_qw && !is.null(v$targets$sample.weights)) as.numeric(v$targets$sample.weights) else NULL
    )
  }, error = function(e) {
    list(ok = FALSE, error = conditionMessage(e))
  })
}

voom_ex   <- run_limma_exact(dge, X_exact, coef_exact, use_qw = FALSE)
voomqw_ex <- run_limma_exact(dge, X_exact, coef_exact, use_qw = TRUE)

# 5. Side-by-side LIMMA-04 demonstration on multi-factor designs (ncol(X) >= 3)
# Build cell-means equivalent X_cm = [ctrl_indicator, case_indicator, covariates...]
# and test case - ctrl via contrasts.fit() against exact GLS Option A!
run_limma04_sidebyside <- function(v_obj, exact_res, X_mat, c_vec) {
  if (!exact_res$ok) return(list(applicable = FALSE, reason = "exact_failed"))
  p <- ncol(X_mat)
  nz <- which(abs(c_vec) > 1e-12)
  # Check if design has covariates (p >= 3) and direct binary 0/1 treatment column with intercept
  has_intercept <- (ncol(X_mat) >= 3L && all(abs(X_mat[, 1] - 1) < 1e-12))
  if (!has_intercept || length(nz) != 1L || nz[1] == 1L || abs(c_vec[nz[1]] - 1.0) > 1e-12) {
    return(list(applicable = FALSE, reason = "not_multifactor_unit_binary_intercept_design"))
  }
  treat_col <- X_mat[, nz[1]]
  if (!all(treat_col %in% c(0, 1))) {
    return(list(applicable = FALSE, reason = "non_binary_treatment_col"))
  }
  cov_cols <- setdiff(seq_len(p), c(1L, nz[1]))
  X_cm <- cbind(CTRL = 1 - treat_col, CASE = treat_col, X_mat[, cov_cols, drop = FALSE])
  if (qr(X_cm)$rank < ncol(X_cm)) {
    return(list(applicable = FALSE, reason = "rank_deficient_cell_means"))
  }
  cm <- rep(0, ncol(X_cm))
  cm[1] <- -1; cm[2] <- 1
  cm_mat <- matrix(cm, ncol = 1, dimnames = list(colnames(X_cm), "CASE_minus_CTRL"))

  tryCatch({
    fit_cm <- lmFit(v_obj, X_cm)
    fit_cf <- contrasts.fit(fit_cm, cm_mat)
    eb_cf  <- eBayes(fit_cf, robust = TRUE)
    tt_cf  <- topTable(eb_cf, coef = 1, number = Inf, sort.by = "none")

    tt_ex <- exact_res$table
    common <- intersect(rownames(tt_ex), rownames(tt_cf))
    se_ex <- exact_res$stdev_unscaled[common]
    se_cf <- fit_cf$stdev.unscaled[common, 1]
    se_ratio <- se_cf / se_ex
    lfc_diff <- max(abs(tt_cf[common, "logFC"] - tt_ex[common, "logFC"]), na.rm = TRUE)
    dt <- abs(tt_cf[common, "t"] - tt_ex[common, "t"])
    sig_ex <- tt_ex[common, "adj.P.Val"] < 0.05
    sig_cf <- tt_cf[common, "adj.P.Val"] < 0.05
    n_fp <- sum(sig_cf & !sig_ex, na.rm = TRUE)
    n_fn <- sum(!sig_cf & sig_ex, na.rm = TRUE)
    list(
      applicable = TRUE,
      n_covariates = length(cov_cols),
      n_genes = length(common),
      max_abs_lfc_diff = lfc_diff,
      se_ratio_min = min(se_ratio, na.rm = TRUE),
      se_ratio_q05 = unname(quantile(se_ratio, 0.05, na.rm = TRUE)),
      se_ratio_med = unname(median(se_ratio, na.rm = TRUE)),
      se_ratio_q95 = unname(quantile(se_ratio, 0.95, na.rm = TRUE)),
      se_ratio_max = max(se_ratio, na.rm = TRUE),
      n_genes_se_err_gt_5pct = sum(abs(se_ratio - 1) > 0.05, na.rm = TRUE),
      n_genes_se_err_gt_10pct = sum(abs(se_ratio - 1) > 0.10, na.rm = TRUE),
      max_abs_dt = max(dt, na.rm = TRUE),
      n_deg_exact = sum(sig_ex, na.rm = TRUE),
      n_deg_contrasts_fit = sum(sig_cf, na.rm = TRUE),
      n_deg_fp_contrasts_fit = n_fp,
      n_deg_fn_contrasts_fit = n_fn,
      n_deg_total_flips = n_fp + n_fn
    )
  }, error = function(e) {
    list(applicable = FALSE, reason = paste0("error: ", conditionMessage(e)))
  })
}

limma04_voom   <- if (voom_ex$ok)   run_limma04_sidebyside(voom_ex$v,   voom_ex,   X, cvec) else list(applicable = FALSE)
limma04_voomqw <- if (voomqw_ex$ok) run_limma04_sidebyside(voomqw_ex$v, voomqw_ex, X, cvec) else list(applicable = FALSE)

# 6. Evaluate every comparator against DESeq2 Cook's-replacement split-brain genes
tested <- !is.na(deseq_tbl$padj) & !is.na(deseq_tbl$buggy_lfc) & !is.na(deseq_tbl$fixed_lfc)
sig05  <- tested & (deseq_tbl$padj < 0.05)
flips_sig <- sig05 & (deseq_tbl$buggy_lfc * deseq_tbl$fixed_lfc < 0)
delta_abs <- abs(deseq_tbl$fixed_lfc - deseq_tbl$buggy_lfc)
sig_d1 <- sig05 & (delta_abs >= 1.0)
rep_flag <- !is.na(deseq_tbl$replaced) & (deseq_tbl$replaced == TRUE | deseq_tbl$replaced == "TRUE")
replaced_genes <- rownames(deseq_tbl)[tested & rep_flag]
flip_genes <- rownames(deseq_tbl)[flips_sig]
d1_genes   <- rownames(deseq_tbl)[sig_d1]
deseq_deg  <- rownames(deseq_tbl)[sig05]

eval_comparator <- function(res_obj, lfc_col, fdr_col, name) {
  if (!res_obj$ok) return(list(ok = FALSE, error = res_obj$error))
  tt <- res_obj$table
  common <- intersect(rownames(deseq_tbl), rownames(tt))
  fg <- intersect(flip_genes, common)
  dg <- intersect(d1_genes, common)
  rg <- intersect(replaced_genes, common)

  # Sign concordance on DESeq2 padj < 0.05 sign flips
  n_flips <- length(fg)
  agree_fixed <- 0L
  agree_fixed_and_sig <- 0L
  agree_buggy_and_sig <- 0L
  if (n_flips > 0L) {
    c_lfc <- tt[fg, lfc_col]
    c_fdr <- tt[fg, fdr_col]
    f_lfc <- deseq_tbl[fg, "fixed_lfc"]
    b_lfc <- deseq_tbl[fg, "buggy_lfc"]
    agree_fixed <- sum(!is.na(c_lfc) & (sign(c_lfc) == sign(f_lfc)))
    agree_fixed_and_sig <- sum(!is.na(c_lfc) & !is.na(c_fdr) & (c_fdr < 0.05) & (sign(c_lfc) == sign(f_lfc)))
    agree_buggy_and_sig <- sum(!is.na(c_lfc) & !is.na(c_fdr) & (c_fdr < 0.05) & (sign(c_lfc) == sign(b_lfc)))
  }

  # Proximity on |delta LFC| >= 1 significant genes (closer to fixed vs buggy)
  n_d1 <- length(dg)
  d1_closer_fixed <- 0L
  if (n_d1 > 0L) {
    c_lfc <- tt[dg, lfc_col]
    d1_closer_fixed <- sum(!is.na(c_lfc) & (abs(c_lfc - deseq_tbl[dg, "fixed_lfc"]) < abs(c_lfc - deseq_tbl[dg, "buggy_lfc"])))
  }

  # Spearman & Pearson correlation on Cook-replaced genes
  cor_fix_s <- NA_real_; cor_bug_s <- NA_real_
  cor_fix_p <- NA_real_; cor_bug_p <- NA_real_
  if (length(rg) >= 3L) {
    x_c <- tt[rg, lfc_col]
    x_f <- deseq_tbl[rg, "fixed_lfc"]
    x_b <- deseq_tbl[rg, "buggy_lfc"]
    ok_idx <- is.finite(x_c) & is.finite(x_f) & is.finite(x_b)
    if (sum(ok_idx) >= 3L) {
      cor_fix_s <- suppressWarnings(cor(x_c[ok_idx], x_f[ok_idx], method = "spearman"))
      cor_bug_s <- suppressWarnings(cor(x_c[ok_idx], x_b[ok_idx], method = "spearman"))
      cor_fix_p <- suppressWarnings(cor(x_c[ok_idx], x_f[ok_idx], method = "pearson"))
      cor_bug_p <- suppressWarnings(cor(x_c[ok_idx], x_b[ok_idx], method = "pearson"))
    }
  }

  comp_deg <- rownames(tt)[!is.na(tt[[fdr_col]]) & tt[[fdr_col]] < 0.05]
  inter_deg <- length(intersect(deseq_deg, comp_deg))
  union_deg <- length(union(deseq_deg, comp_deg))
  jaccard <- if (union_deg > 0L) inter_deg / union_deg else NA_real_

  list(
    ok = TRUE,
    n_genes = nrow(tt),
    n_deg_fdr05 = length(comp_deg),
    deg_jaccard_vs_deseq2 = jaccard,
    flip_total = n_flips,
    flip_agree_fixed = agree_fixed,
    flip_agree_fixed_and_fdr05 = agree_fixed_and_sig,
    flip_agree_buggy_and_fdr05 = agree_buggy_and_sig,
    d1_total = n_d1,
    d1_closer_fixed = d1_closer_fixed,
    replaced_n = length(rg),
    replaced_spearman_fixed = cor_fix_s,
    replaced_spearman_buggy = cor_bug_s,
    replaced_pearson_fixed = cor_fix_p,
    replaced_pearson_buggy = cor_bug_p
  )
}

# Also compute Wilcoxon AUC agreement directly from deseq2_gene_table.tsv.gz
auc_flip_agree <- 0L
if (length(flip_genes) > 0L && "auc" %in% colnames(deseq_tbl)) {
  aucs <- deseq_tbl[flip_genes, "auc"]
  ws <- ifelse(aucs > 0.5, 1, ifelse(aucs < 0.5, -1, 0))
  auc_flip_agree <- sum(!is.na(ws) & (ws == sign(deseq_tbl[flip_genes, "fixed_lfc"])))
}

out <- list(
  pmcid = pmcid,
  r_version = R.version.string,
  edger_version = as.character(packageVersion("edgeR")),
  limma_version = as.character(packageVersion("limma")),
  n_genes = nrow(cts),
  n_samples = ncol(cts),
  n_design_cols = ncol(X),
  design_colnames = colnames(X),
  coef_name = contrast_info$coef_name,
  n_deseq2_tested = sum(tested),
  n_deseq2_deg05 = length(deseq_deg),
  n_deseq2_replaced = length(replaced_genes),
  n_deseq2_sig_flips = length(flip_genes),
  n_deseq2_sig_d1 = length(d1_genes),
  wilcoxon_auc = list(flip_total = length(flip_genes), flip_agree_fixed = auc_flip_agree),
  edger_ql_default = eval_comparator(edger_def, "logFC", "FDR", "edger_ql_default"),
  edger_ql_robust  = eval_comparator(edger_rob, "logFC", "FDR", "edger_ql_robust"),
  limma_voom_exact = eval_comparator(voom_ex,   "logFC", "adj.P.Val", "limma_voom_exact"),
  limma_voomqw_exact = eval_comparator(voomqw_ex, "logFC", "adj.P.Val", "limma_voomqw_exact"),
  limma04_voom_sidebyside = limma04_voom,
  limma04_voomqw_sidebyside = limma04_voomqw,
  elapsed_sec = round(proc.time()[["elapsed"]] - t0, 3)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat(sprintf("[%s] G=%d N=%d p=%d flips=%d | edgeR(def=%s/%d rob=%s/%d) voom(ex=%s/%d qw=%s/%d) AUC=%d/%d | LIMMA04(voom=%s qw=%s) t=%.1fs\n",
            pmcid, nrow(cts), ncol(cts), ncol(X), length(flip_genes),
            if (out$edger_ql_default$ok) out$edger_ql_default$flip_agree_fixed else "ERR", length(flip_genes),
            if (out$edger_ql_robust$ok)  out$edger_ql_robust$flip_agree_fixed  else "ERR", length(flip_genes),
            if (out$limma_voom_exact$ok) out$limma_voom_exact$flip_agree_fixed else "ERR", length(flip_genes),
            if (out$limma_voomqw_exact$ok) out$limma_voomqw_exact$flip_agree_fixed else "ERR", length(flip_genes),
            auc_flip_agree, length(flip_genes),
            if (isTRUE(limma04_voom$applicable)) paste0(limma04_voom$n_deg_total_flips, "flips") else "n/a",
            if (isTRUE(limma04_voomqw$applicable)) paste0(limma04_voomqw$n_deg_total_flips, "flips") else "n/a",
            out$elapsed_sec))
