#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13506623)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13506623
# ---------------------------------------------------------------------------
# Replay script for PMC13506623 (Molecular Neurobiology 2026, DOI: 10.1007/s12035-026-06133-y)
# Constituent RNA-seq studies with n >= 7 per design cell & openly available raw integer counts on GEO:
#   1) GSE150812 (Caradonna et al. 2021/2022, mouse Ventral DG, Control cohort: 10 EE vs 10 SE; paper: 10 EE vs 9 SE after 1 QC outlier)
#      Single-variable design: ~ housing (reverse-stranded STAR ReadsPerGene col 4, matching Supp. File 1 caradonna_2022/rsem_paired.sh)
#   2) GSE111270 (Schmidt et al. 2022, mouse Hippocampus, n=39: 15 SE 24m, 10 SE 5m, 9 EE 5m, 5 EE 24m)
#      2x2 design: ~ age + housing and ~ age * housing (and 5m subset: 9 EE vs 10 SE)
# Paper Methods explicitly state:
#   - DESeq2 (v1.42.0)
#   - "MA plots were generated using apeglm, ashr, and normal shrinkage methods"
#   - "For downstream meta-analysis, in addition to the two-sided tests for generating results employed in
#      effect size combination methods, one-sided Wald test p-values were generated for use in p-value combination methods."
# Compares buggy default lfcShrink (unreplaced counts) vs fixed lfcShrink (Cook's-replaced counts)
# for BOTH type="apeglm" and type="normal".

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13506623")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13506623", "replay_PMC13506623.json")

eval_shrink <- function(dds, coef_name, shrink_type, sub_cnt, des, ref_level, alt_level, grp_vec) {
  res_wald <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = shrink_type))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = shrink_type))

  rep_flag <- if ("replace" %in% colnames(mcols(dds))) {
    !is.na(mcols(dds)$replace) & mcols(dds)$replace
  } else {
    rep(FALSE, nrow(dds))
  }
  n_replaced <- sum(rep_flag)

  bug_lfc <- res_bug$log2FoldChange
  fix_lfc <- res_fix$log2FoldChange
  wald_lfc <- res_wald$log2FoldChange
  padj <- res_wald$padj

  valid <- !is.na(bug_lfc) & !is.na(fix_lfc)
  n_tested <- sum(!is.na(padj))
  flips <- valid & (sign(bug_lfc) != sign(fix_lfc)) & (bug_lfc != 0) & (fix_lfc != 0)
  sig <- !is.na(padj) & padj < 0.05
  sig_flips <- flips & sig
  delta <- abs(bug_lfc - fix_lfc)
  sig_delta_ge1 <- sig & valid & (delta >= 1.0)
  max_abs_delta_sig <- if (any(sig & valid)) max(delta[sig & valid], na.rm = TRUE) else 0.0
  max_abs_delta_all <- if (any(valid)) max(delta[valid], na.rm = TRUE) else 0.0

  cat(sprintf("  [%s] tested=%d replaced=%d sig=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f max_d_all=%.4f\n",
              shrink_type, n_tested, n_replaced, sum(sig), sum(flips), sum(sig_flips), sum(sig_delta_ge1),
              max_abs_delta_sig, max_abs_delta_all))

  flip_details <- list()
  limma_agree <- NA_integer_
  wilcox_agree <- NA_integer_

  flip_idx <- which(sig_flips)
  if (length(flip_idx) > 0) {
    design_mat <- model.matrix(des, data = as.data.frame(colData(dds)))
    dge <- calcNormFactors(DGEList(counts = sub_cnt))
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    # Find matching coef column
    c_idx <- which(colnames(design_mat) == coef_name)
    if (length(c_idx) == 0) c_idx <- grep("housing|perturbation", colnames(design_mat))[1]
    tt <- topTable(fit, coef = c_idx, number = Inf, sort.by = "none")

    norm_cnt <- counts(dds, normalized = TRUE)
    idx_alt <- which(grp_vec == alt_level)
    idx_ref <- which(grp_vec == ref_level)

    l_ag <- 0L
    w_ag <- 0L
    for (gi in flip_idx) {
      g <- rownames(dds)[gi]
      lv_lfc <- tt[g, "logFC"]
      x_alt <- as.numeric(norm_cnt[g, idx_alt])
      x_ref <- as.numeric(norm_cnt[g, idx_ref])
      rk <- rank(c(x_alt, x_ref))
      auc <- (sum(rk[seq_along(x_alt)]) - length(x_alt) * (length(x_alt) + 1) / 2) / (length(x_alt) * length(x_ref))
      lv_ok <- sign(lv_lfc) == sign(fix_lfc[gi])
      wc_ok <- ((auc > 0.5 && fix_lfc[gi] > 0) || (auc < 0.5 && fix_lfc[gi] < 0))
      if (isTRUE(lv_ok)) l_ag <- l_ag + 1L
      if (isTRUE(wc_ok)) w_ag <- w_ag + 1L
      flip_details[[length(flip_details) + 1L]] <- list(
        gene = g,
        baseMean = as.numeric(res_wald$baseMean[gi]),
        wald_lfc = as.numeric(wald_lfc[gi]),
        buggy_lfc = as.numeric(bug_lfc[gi]),
        fixed_lfc = as.numeric(fix_lfc[gi]),
        abs_delta = as.numeric(delta[gi]),
        padj = as.numeric(padj[gi]),
        replaced = isTRUE(rep_flag[gi]),
        limma_voom_lfc = as.numeric(lv_lfc),
        limma_agrees_fixed = isTRUE(lv_ok),
        wilcox_auc = as.numeric(auc),
        wilcox_agrees_fixed = isTRUE(wc_ok)
      )
    }
    limma_agree <- l_ag
    wilcox_agree <- w_ag
    cat(sprintf("    Verification (%d sig flips): limma-voom agrees fixed=%d/%d, Wilcoxon AUC agrees fixed=%d/%d\n",
                length(flip_idx), l_ag, length(flip_idx), w_ag, length(flip_idx)))
  }

  list(
    shrinkage_type = shrink_type,
    n_genes_tested = as.integer(n_tested),
    n_replaced = as.integer(n_replaced),
    n_sig_padj05 = as.integer(sum(sig)),
    n_total_flips = as.integer(sum(flips)),
    n_sig_flips = as.integer(sum(sig_flips)),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge1)),
    max_abs_delta_sig = as.numeric(max_abs_delta_sig),
    max_abs_delta_all = as.numeric(max_abs_delta_all),
    limma_voom_agrees_fixed = limma_agree,
    wilcoxon_auc_agrees_fixed = wilcox_agree,
    sig_flip_details = flip_details
  )
}

all_res <- list()

# ==========================================================
# 1. GSE150812 (Caradonna et al., Control: 10 EE vs 10 SE)
# ==========================================================
cat("=== GSE150812 (Caradonna 2022, Control: 10 EE vs 10 SE) ===\n")
m150 <- fread(file.path(data_dir, "gse150812_control_meta.tsv"), sep = "\t", data.table = FALSE)
cdir <- file.path(data_dir, "GSE150812_counts")
f0 <- fread(file.path(cdir, m150$file[1]), header = FALSE, sep = "\t", data.table = FALSE)
keep_g <- !grepl("^N_", f0[[1]])
gids <- f0[[1]][keep_g]
mat150 <- matrix(0L, nrow = length(gids), ncol = nrow(m150), dimnames = list(gids, m150$gsm))
for (i in seq_len(nrow(m150))) {
  dt <- fread(file.path(cdir, m150$file[i]), header = FALSE, sep = "\t", data.table = FALSE)
  dt <- dt[!grepl("^N_", dt[[1]]), ]
  mat150[, i] <- as.integer(dt[[4]]) # reverse-stranded col 4
}
keep150 <- rowSums(mat150) >= 10L
mat150 <- mat150[keep150, , drop = FALSE]
cd150 <- data.frame(row.names = m150$gsm, housing = factor(m150$housing, levels = c("Standard", "Enriched")))
print(table(cd150$housing))
dds150 <- suppressMessages(DESeq(DESeqDataSetFromMatrix(mat150, cd150, design = ~ housing)))
coef150 <- "housing_Enriched_vs_Standard"

all_res$GSE150812_ctrl_10v10 <- list(
  study = "Caradonna_2022_GSE150812",
  design = "~ housing",
  cell_counts = as.list(table(cd150$housing)),
  apeglm = eval_shrink(dds150, coef150, "apeglm", mat150, ~ housing, "Standard", "Enriched", cd150$housing),
  normal = eval_shrink(dds150, coef150, "normal", mat150, ~ housing, "Standard", "Enriched", cd150$housing)
)

# ==========================================================
# 2. GSE111270 (Schmidt et al. 2022, n=39: 15 SE 24m, 10 SE 5m, 9 EE 5m, 5 EE 24m)
# ==========================================================
cat("\n=== GSE111270 (Schmidt 2022, n=39) ===\n")
m111 <- fread(file.path(data_dir, "gse111270_meta.tsv"), sep = "\t", data.table = FALSE)
dt111 <- fread(file.path(data_dir, "GSE111270_sample_counts.txt.gz"), sep = "\t", data.table = FALSE)
g111 <- dt111[[1]]
mat111 <- as.matrix(dt111[, -1, drop = FALSE])
storage.mode(mat111) <- "integer"
rownames(mat111) <- g111

# Match columns by sample title
m_idx <- match(m111$title, colnames(mat111))
if (any(is.na(m_idx))) stop("Unmatched GSE111270 sample titles!")
mat111 <- mat111[, m_idx, drop = FALSE]
colnames(mat111) <- m111$gsm

m111$housing <- ifelse(m111$perturbation == "enriched environment", "EE", "SE")
m111$age_grp <- ifelse(grepl("5", m111$age), "5m", "24m")
cat("GSE111270 cell table:\n")
print(table(m111$age_grp, m111$housing))

# 2a. Full 2x2 additive (~ age_grp + housing)
keep111 <- rowSums(mat111) >= 10L
mat111_f <- mat111[keep111, , drop = FALSE]
cd111 <- data.frame(
  row.names = m111$gsm,
  age_grp = factor(m111$age_grp, levels = c("5m", "24m")),
  housing = factor(m111$housing, levels = c("SE", "EE"))
)
dds111_add <- suppressMessages(DESeq(DESeqDataSetFromMatrix(mat111_f, cd111, design = ~ age_grp + housing)))
all_res$GSE111270_2x2_additive <- list(
  study = "Schmidt_2022_GSE111270",
  design = "~ age_grp + housing",
  cell_counts = as.list(table(paste0(cd111$age_grp, "_", cd111$housing))),
  apeglm = eval_shrink(dds111_add, "housing_EE_vs_SE", "apeglm", mat111_f, ~ age_grp + housing, "SE", "EE", cd111$housing),
  normal = eval_shrink(dds111_add, "housing_EE_vs_SE", "normal", mat111_f, ~ age_grp + housing, "SE", "EE", cd111$housing)
)

# 2b. Full 2x2 interaction (~ age_grp * housing) — EE vs SE at 5m ref (9 EE vs 10 SE)
dds111_int <- suppressMessages(DESeq(DESeqDataSetFromMatrix(mat111_f, cd111, design = ~ age_grp * housing)))
all_res$GSE111270_2x2_interaction <- list(
  study = "Schmidt_2022_GSE111270",
  design = "~ age_grp * housing",
  cell_counts = as.list(table(paste0(cd111$age_grp, "_", cd111$housing))),
  apeglm = eval_shrink(dds111_int, "housing_EE_vs_SE", "apeglm", mat111_f, ~ age_grp * housing, "SE", "EE", cd111$housing),
  normal = list(skipped = TRUE, reason = "DESeq2 type='normal' unsupported for designs with interaction terms")
)

# 2c. Single-variable pooled (~ housing: 14 EE vs 25 SE)
dds111_pool <- suppressMessages(DESeq(DESeqDataSetFromMatrix(mat111_f, cd111, design = ~ housing)))
all_res$GSE111270_pooled_14v25 <- list(
  study = "Schmidt_2022_GSE111270",
  design = "~ housing",
  cell_counts = as.list(table(cd111$housing)),
  apeglm = eval_shrink(dds111_pool, "housing_EE_vs_SE", "apeglm", mat111_f, ~ housing, "SE", "EE", cd111$housing),
  normal = eval_shrink(dds111_pool, "housing_EE_vs_SE", "normal", mat111_f, ~ housing, "SE", "EE", cd111$housing)
)

# 2d. 5m-only subset (~ housing: 9 EE vs 10 SE)
idx5 <- which(cd111$age_grp == "5m")
mat111_5 <- mat111[, idx5, drop = FALSE]
mat111_5 <- mat111_5[rowSums(mat111_5) >= 10L, , drop = FALSE]
cd111_5 <- cd111[idx5, , drop = FALSE]
dds111_5 <- suppressMessages(DESeq(DESeqDataSetFromMatrix(mat111_5, cd111_5, design = ~ housing)))
all_res$GSE111270_5m_9v10 <- list(
  study = "Schmidt_2022_GSE111270_5m",
  design = "~ housing",
  cell_counts = as.list(table(cd111_5$housing)),
  apeglm = eval_shrink(dds111_5, "housing_EE_vs_SE", "apeglm", mat111_5, ~ housing, "SE", "EE", cd111_5$housing),
  normal = eval_shrink(dds111_5, "housing_EE_vs_SE", "normal", mat111_5, ~ housing, "SE", "EE", cd111_5$housing)
)

out <- list(
  pmcid = "PMC13506623",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  r_version = R.version.string,
  replays = all_res
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nWrote results to:", out_json, "\n")
