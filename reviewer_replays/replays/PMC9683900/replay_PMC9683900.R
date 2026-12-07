#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9683900)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9683900
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC9683900
# DOI:        10.1084/jem.20211938
# Journal:    Journal of Experimental Medicine (2022-11-22)
# Title:      Intelectin-1 binds and alters the localization of the mucus
#             barrier-modifying bacterium Akkermansia muciniphila
# Accession:  GEO GSE128682 (GSE128682_raw_counts.tab.gz; 44 human colonic biopsies)
# Design:     ~ condition (Healthy N=16, Active UC N=14, UC Remission N=14)
#             Contrasts: Active UC vs Healthy (primary, Fig 1A) & Remission vs Healthy
# Shrinkage:  apeglm (Methods: DESeq2 v1.28.1 + apeglm v1.10.0)
# Versions:   DESeq2, apeglm, limma recorded in output JSON
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9683900")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC9683900_summary.json")

counts_file <- file.path(data_dir, "GSE128682_raw_counts.tab.gz")
stopifnot(file.exists(counts_file))

mat_df <- read.table(gzfile(counts_file), header = TRUE, row.names = 1, check.names = FALSE)
mat <- as.matrix(mat_df)
storage.mode(mat) <- "integer"

snames <- colnames(mat)
cond <- ifelse(grepl("^N_", snames),  "Healthy",
        ifelse(grepl("^UC_", snames), "Active_UC",
        ifelse(grepl("^R_", snames),  "Remission", NA_character_)))
stopifnot(!any(is.na(cond)))

coldata <- data.frame(
  sample = snames,
  condition = factor(cond, levels = c("Healthy", "Active_UC", "Remission")),
  row.names = snames,
  stringsAsFactors = FALSE
)
cat("Sample counts by condition:\n")
print(table(coldata$condition))

keep <- rowSums(mat) >= 10
mat_f <- mat[keep, , drop = FALSE]

dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = coldata, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)

dds_rep <- dds
has_rep <- "replaceCounts" %in% assayNames(dds_rep)
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
rep_mask <- if (has_rep) {
  rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
} else {
  rep(FALSE, nrow(dds))
}

# limma-voom fit once for both contrasts
dge <- calcNormFactors(DGEList(counts = mat_f))
mm <- model.matrix(~ condition, data = coldata)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
norm_cnt <- counts(dds, normalized = TRUE)

audit_contrast <- function(coef_name, grp_pos, grp_neg, label) {
  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  voom_col <- which(colnames(mm) == paste0("condition", grp_pos))
  stopifnot(length(voom_col) == 1)
  voom_lfc <- fit$coefficients[, voom_col]

  idx_pos <- which(coldata$condition == grp_pos)
  idx_neg <- which(coldata$condition == grp_neg)
  calc_auc <- function(x) {
    r <- rank(c(x[idx_pos], x[idx_neg]))
    n1 <- length(idx_pos); n2 <- length(idx_neg)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  }

  b_lfc <- res_buggy$log2FoldChange
  f_lfc <- res_fixed$log2FoldChange
  padj  <- res_unshrunk$padj
  delta <- f_lfc - b_lfc
  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj) & padj < 0.05

  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all

  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(mat_f))
  if (length(check_idx) > 0) {
    auc_vec[check_idx] <- apply(norm_cnt[check_idx, , drop = FALSE], 1, calc_auc)
  }

  agree_voom <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    ok <- !is.na(voom_lfc[idx]) & (sign(voom_lfc[idx]) == sign(f_lfc[idx]))
    list(fixed = as.integer(sum(ok)), total = as.integer(length(idx)))
  }
  agree_wilcox <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    w_sign <- ifelse(auc_vec[idx] > 0.5, 1, ifelse(auc_vec[idx] < 0.5, -1, 0))
    ok <- !is.na(w_sign) & (w_sign == sign(f_lfc[idx]))
    list(fixed = as.integer(sum(ok)), total = as.integer(length(idx)))
  }

  sig_idx <- which(flips_sig)
  all_idx <- which(flips_all)
  v_sig <- agree_voom(sig_idx); w_sig <- agree_wilcox(sig_idx)
  v_all <- agree_voom(all_idx); w_all <- agree_wilcox(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene = rownames(mat_f)[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 4),
      unshrunk_lfc = round(res_unshrunk$log2FoldChange[i], 4),
      buggy_lfc = round(b_lfc[i], 4),
      fixed_lfc = round(f_lfc[i], 4),
      delta = round(delta[i], 4),
      voom_lfc = round(voom_lfc[i], 4),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  # Check paper's focal gene ITLN1
  itln1_info <- NULL
  if ("ITLN1" %in% rownames(mat_f)) {
    j <- which(rownames(mat_f) == "ITLN1")
    itln1_info <- list(
      baseMean = round(res_unshrunk$baseMean[j], 3),
      padj = signif(padj[j], 4),
      unshrunk_lfc = round(res_unshrunk$log2FoldChange[j], 4),
      buggy_lfc = round(b_lfc[j], 4),
      fixed_lfc = round(f_lfc[j], 4),
      delta = round(delta[j], 4),
      replaced = isTRUE(rep_mask[j])
    )
  }

  out <- list(
    model_label = label,
    primary_contrast = coef_name,
    n_samples = ncol(mat_f),
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_mask)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig05 & abs(delta) >= 1)),
    max_abs_delta_sig = if (any(sig05)) round(max(abs(delta[sig05])), 6) else 0,
    max_abs_delta_all = if (any(valid)) round(max(abs(delta[valid])), 6) else 0,
    voom_fixed = v_sig$fixed,
    voom_total = v_sig$total,
    wilcox_fixed = w_sig$fixed,
    wilcox_total = w_sig$total,
    voom_all_flips_fixed = v_all$fixed,
    voom_all_flips_total = v_all$total,
    wilcox_all_flips_fixed = w_all$fixed,
    wilcox_all_flips_total = w_all$total,
    ITLN1 = itln1_info,
    top_sig_flips = top_flips
  )
  cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d\n",
              label, out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig, out$voom_fixed, out$voom_total,
              out$wilcox_fixed, out$wilcox_total))
  if (!is.null(itln1_info)) {
    cat(sprintf("  ITLN1: padj=%g buggy=%.4f fixed=%.4f delta=%.4f replaced=%s\n",
                itln1_info$padj, itln1_info$buggy_lfc, itln1_info$fixed_lfc, itln1_info$delta, itln1_info$replaced))
  }
  out
}

res_uc  <- audit_contrast("condition_Active_UC_vs_Healthy", "Active_UC", "Healthy", "Active_UC_vs_Healthy")
res_rem <- audit_contrast("condition_Remission_vs_Healthy", "Remission", "Healthy", "Remission_vs_Healthy")

summary_obj <- list(
  pmcid = "PMC9683900",
  accession = "GSE128682",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  cell_counts = as.list(table(coldata$condition)),
  primary = res_uc,
  secondary_remission_vs_healthy = res_rem
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Saved:", out_json, "\n")
