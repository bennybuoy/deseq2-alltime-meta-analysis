#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7286741)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7286741
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 Cook's-Replacement Split-Brain Audit — Standalone Replay (NEARMISS)
# PMCID:      PMC7286741
# DOI:        10.1089/thy.2019.0749
# Journal:    Thyroid (2020-02-19)
# Title:      Thyroid deficiency before birth alters the adipose transcriptome to
#             promote overgrowth of white adipose tissue and impair thermogenic
#             capacity (Harris et al., 2020)
# Accession:  ArrayExpress E-MTAB-8396; GitHub https://github.com/CTR-BFX/2019_AJF
#             (74 lane-level Feature_Counts files, SampleTable.csv,
#              Data_Analysis_DESeq_GO.R,
#              DESeq2_Normalised_Counts_SummaryTable_Supplementary_Data.csv)
# Design:     Collapsed lane replicates (N = 35 fetal sheep after QC drop of s_3
#             and s_27; TX n = 19 vs SHAM n = 16; 4-group Comcondition n = 7-10/cell).
#             Author script fits ~0 + condition (and ~0 + Comcondition) and exports
#             UNSHRUNK results() ONLY (matching all 6 published DEG counts 1472/409/
#             609/174/1090/1576 and published CSV where log2FoldChange/lfcSE == stat
#             to machine precision), despite Methods stating "A Bayesian method
#             (lfcshrink) implemented in DESeq2 was used".
# Verdict:    REPLAYED_NEARMISS (Saved-by-Unshrunk Export). We verify exact match
#             to published unshrunk table AND quantify the counterfactual
#             lfcShrink(type="apeglm" & type="normal") Cook's split-brain effect.
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("R %s | DESeq2 %s | apeglm %s | limma %s\n",
            R.version.string,
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

args <- commandArgs(trailingOnly = TRUE)
repo_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7286741")
out_json <- if (length(args) >= 2) args[2] else file.path(repo_dir, "replay_PMC7286741.json")

ft_dir <- file.path(repo_dir, "Feature_Counts")
sample_tbl <- read.csv(file.path(repo_dir, "SampleTable.csv"), header = TRUE, stringsAsFactors = FALSE)
sample_files <- sort(grep("_fcounts\\.txt$", list.files(ft_dir), value = TRUE))

# Exact author matching of 74 lane files to SampleTable Data_Name (Data_Analysis_DESeq_GO.R L85-117)
data_names <- sapply(strsplit(sample_files, "\\."), function(x) x[2])
sfn <- data.frame(sampleFiles = sample_files, Data_Name = data_names, stringsAsFactors = FALSE)
st1 <- merge(sample_tbl, sfn, by = "Data_Name")
st1 <- st1[order(st1$sampleFiles), ]

st_new <- data.frame(
  sampleName = paste0("s_", st1$Sample.ID, "_", seq_len(nrow(st1))),
  fileName = st1$sampleFiles,
  condition = factor(st1$Treatment, levels = c("SHAM", "TX")),
  GestationalAge = factor(as.character(st1$Gestational.age), levels = c("129", "143")),
  sex = factor(as.character(st1$sex_of_fetus)),
  Labels = paste0("s_", st1$Sample.ID),
  stringsAsFactors = FALSE
)
st_rm <- subset(st_new, Labels != "s_3" & Labels != "s_27")
st_rm$CombineCondition <- factor(paste0(st_rm$condition, "_", st_rm$GestationalAge),
                                 levels = c("SHAM_129", "SHAM_143", "TX_129", "TX_143"))

# Author verbatim model (design = ~0 + condition) to verify published unshrunk table
dds_ht0 <- DESeqDataSetFromHTSeqCount(sampleTable = st_rm, directory = ft_dir, design = ~ 0 + condition)
dds_c0 <- collapseReplicates(dds_ht0, groupby = dds_ht0$Labels, renameCols = TRUE)
dds_c0 <- DESeq(dds_c0, quiet = TRUE)
res_unsh0 <- results(dds_c0, contrast = c("condition", "TX", "SHAM"))

cat("Collapsed samples N =", ncol(dds_c0), "\n")
cat("Table condition:\n"); print(table(colData(dds_c0)$condition))
cat("Table CombineCondition:\n"); print(table(colData(dds_c0)$CombineCondition))

# Cross-check against published DESeq2_Normalised_Counts_SummaryTable_Supplementary_Data.csv
pub <- read.csv(file.path(repo_dir, "DESeq2_Normalised_Counts_SummaryTable_Supplementary_Data.csv"),
                stringsAsFactors = FALSE)
pub_ok <- pub[!is.na(pub$log2FoldChange) & !is.na(pub$lfcSE) & !is.na(pub$stat) & pub$lfcSE > 0, ]
pub_wald_check <- max(abs(pub_ok$log2FoldChange / pub_ok$lfcSE - pub_ok$stat), na.rm = TRUE)
common_g <- intersect(rownames(res_unsh0), pub$ensembl_gene_id)
pub_lfc <- setNames(pub$log2FoldChange, pub$ensembl_gene_id)[common_g]
our_unsh_lfc <- res_unsh0[common_g, "log2FoldChange"]
cor_unsh_pub <- cor(our_unsh_lfc, pub_lfc, use = "complete.obs")
max_diff_unsh_pub <- max(abs(our_unsh_lfc - pub_lfc), na.rm = TRUE)
n_sig_pub_rule <- sum(!is.na(res_unsh0$padj) & res_unsh0$padj <= 0.05 & abs(res_unsh0$log2FoldChange) >= 1)
cat(sprintf("Published CSV check: max|pub_lfc/pub_se - pub_stat| = %.3e | cor(unsh,pub) = %.6f | max|unsh-pub| = %.4g | n_sig(|LFC|>=1,padj<=0.05)=%d (published=1472)\n",
            pub_wald_check, cor_unsh_pub, max_diff_unsh_pub, n_sig_pub_rule))

# Counterfactual audit under intercept parameterization (~ condition, ref = SHAM) for lfcShrink
dds_ht <- DESeqDataSetFromHTSeqCount(sampleTable = st_rm, directory = ft_dir, design = ~ condition)
dds_c <- collapseReplicates(dds_ht, groupby = dds_ht$Labels, renameCols = TRUE)
dds_c$condition <- relevel(dds_c$condition, ref = "SHAM")
dds_c <- DESeq(dds_c, quiet = TRUE)
res_unsh <- results(dds_c, name = "condition_TX_vs_SHAM")

run_cf <- function(dds_obj, res_u, coef_name, shrink_type, group_col, lvl_num, lvl_den) {
  res_bug <- lfcShrink(dds_obj, coef = coef_name, type = shrink_type, quiet = TRUE)
  dds_rep <- dds_obj
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds_obj, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = shrink_type, quiet = TRUE)

  rep_flag <- mcols(dds_obj)$replace
  if (is.null(rep_flag)) rep_flag <- rep(FALSE, nrow(dds_obj))
  rep_flag[is.na(rep_flag)] <- FALSE

  # Comparators: limma-voom and Wilcoxon AUC on counts(dds, normalized=TRUE)
  norm_cnt <- counts(dds_obj, normalized = TRUE)
  form <- design(dds_obj)
  dm <- model.matrix(form, data = as.data.frame(colData(dds_obj)))
  v <- voom(counts(dds_obj), design = dm, plot = FALSE)
  fit <- eBayes(lmFit(v, dm))
  voom_lfc <- fit$coefficients[, ncol(dm)]

  gv <- as.character(colData(dds_obj)[[group_col]])
  idx1 <- which(gv == lvl_num); idx0 <- which(gv == lvl_den)
  calc_w <- function(g) {
    x <- norm_cnt[g, idx1]; y <- norm_cnt[g, idx0]
    w <- suppressWarnings(wilcox.test(x, y)$statistic)
    auc <- as.numeric(w) / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  }

  lb <- res_bug$log2FoldChange; lf <- res_fix$log2FoldChange; padj <- res_u$padj
  delta <- abs(lb - lf)
  valid <- !is.na(lb) & !is.na(lf)
  flip_all <- valid & (sign(lb) != sign(lf)) & (lb != 0) & (lf != 0)
  sig_m <- valid & !is.na(padj) & (padj < 0.05)
  flip_sig <- flip_all & sig_m
  delta_ge1_sig <- sig_m & (delta >= 1.0)
  max_delta_sig <- if (any(sig_m)) max(delta[sig_m], na.rm = TRUE) else 0

  vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
  top_flips <- list()
  sidx <- which(flip_sig)
  if (length(sidx) > 0) {
    ord <- sidx[order(delta[sidx], decreasing = TRUE)]
    for (ii in ord) {
      g <- rownames(dds_obj)[ii]
      vs <- sign(voom_lfc[g])
      if (!is.na(vs) && vs != 0) { vt <- vt + 1L; if (vs == sign(lf[ii])) vf <- vf + 1L }
      ws <- calc_w(g)
      if (!is.na(ws) && ws != 0) { wt <- wt + 1L; if (ws == sign(lf[ii])) wf <- wf + 1L }
      top_flips[[length(top_flips) + 1]] <- list(
        gene_id = g,
        baseMean = round(res_u$baseMean[ii], 2),
        padj = signif(padj[ii], 4),
        lfc_unshrunk = round(res_u$log2FoldChange[ii], 4),
        lfc_buggy = round(lb[ii], 4),
        lfc_fixed = round(lf[ii], 4),
        abs_delta = round(delta[ii], 4),
        voom_lfc = round(as.numeric(voom_lfc[g]), 4),
        wilcox_sign = ws,
        replaced = isTRUE(rep_flag[ii])
      )
    }
  }

  cat(sprintf("[Counterfactual %s | type=%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
              coef_name, shrink_type, sum(valid), sum(rep_flag), sum(flip_all), sum(flip_sig),
              sum(delta_ge1_sig), max_delta_sig, vf, vt, wf, wt))
  list(
    primary_contrast = coef_name,
    shrinkage_type = shrink_type,
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = round(max_delta_sig, 4),
    voom_fixed = as.integer(vf),
    voom_total = as.integer(vt),
    wilcox_fixed = as.integer(wf),
    wilcox_total = as.integer(wt),
    top_sig_flips = head(top_flips, 15)
  )
}

cf_normal <- run_cf(dds_c, res_unsh, "condition_TX_vs_SHAM", "normal", "condition", "TX", "SHAM")
cf_apeglm <- run_cf(dds_c, res_unsh, "condition_TX_vs_SHAM", "apeglm", "condition", "TX", "SHAM")

out <- list(
  pmcid = "PMC7286741",
  n_samples = ncol(dds_c),
  group_counts = as.list(table(colData(dds_c)$condition)),
  published_unshrunk_verification = list(
    max_abs_pub_lfc_div_se_minus_stat = pub_wald_check,
    cor_unshrunk_vs_published = round(cor_unsh_pub, 6),
    max_abs_diff_unshrunk_vs_published = round(max_diff_unsh_pub, 6),
    n_sig_unshrunk_lfc1_padj05 = as.integer(n_sig_pub_rule),
    published_deg_count = 1472L
  ),
  counterfactual_normal = cf_normal,
  counterfactual_apeglm = cf_apeglm
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, pretty = TRUE, auto_unbox = TRUE)
cat("Saved JSON:", out_json, "\n")
