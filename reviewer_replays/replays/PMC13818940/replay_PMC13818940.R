#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13818940)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13818940
# ---------------------------------------------------------------------------
# Replay script for PMC13818940 (iScience 2026; IMvigor210 Cohort 2, N=101, TmS-high vs TmS-low)
# Exact reproduction of authors' all_analyses_platinum_cohort_101ind.qmd (lines 708-731)
# Tests DESeq2 Cook's-replacement split-brain bug in lfcShrink(type="apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13818940")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC13818940_out.json")

cat("=== PMC13818940 Replay (IMvigor210 Cohort 2, N=101) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load raw integer counts from IMvigor210CoreBiologies cds.RData without requiring legacy DESeq v1
cds_path <- file.path(data_dir, "imvigor_pkg/IMvigor210CoreBiologies/data/cds.RData")
if (!file.exists(cds_path)) cds_path <- file.path(data_dir, "cds.RData")
e <- new.env()
suppressWarnings(load(cds_path, envir = e))
cds <- e$cds
cnt_raw <- attr(cds, "assayData")$counts
pd_raw  <- attr(attr(cds, "phenoData"), "data")
fd_raw  <- attr(attr(cds, "featureData"), "data")
pd_raw$SAMPLE_ID <- rownames(pd_raw)

# 2. Load authors' Supplementary Table S3 (mmc2.xlsx exported as mmc2_tableS3.csv)
t3 <- read.csv(file.path(data_dir, "mmc2_tableS3.csv"), stringsAsFactors = FALSE)
c2 <- t3[t3$Received.platinum == "Y" & !is.na(t3$TmS), ]
stopifnot(nrow(c2) == 101)

# Authors' exact optimal OS cutpoint (all_analyses_platinum_cohort_101ind.qmd line 90: 1.14337;
# surv_categorize puts <= cutpoint into tms_low and > cutpoint into tms_high -> 31 high (30.7%), 70 low)
c2$tms_cat <- ifelse(c2$TmS > 1.14337, "tms_high", "tms_low")
c2$tms_cat <- factor(c2$tms_cat, levels = c("tms_low", "tms_high"))
cat("Cohort 2 TmS split (paper reports 30.7% TmS-high = 31/101):\n")
print(table(c2$tms_cat))

# Match SUBJECT_ID -> SAMPLE_ID; authors' 4_calculate_tms.R line 37 explicitly drops SAM8e43e9caf307
# for duplicate subject 10285, retaining SAM99b1f6a9534e.
pd_sub <- pd_raw[as.character(pd_raw$ANONPT_ID) %in% as.character(c2$SUBJECT_ID) &
                 pd_raw$SAMPLE_ID != "SAM8e43e9caf307", ]
stopifnot(nrow(pd_sub) == 101)
meta <- merge(c2, pd_sub[, c("SAMPLE_ID", "ANONPT_ID")], by.x = "SUBJECT_ID", by.y = "ANONPT_ID")
stopifnot(nrow(meta) == 101)
rownames(meta) <- meta$SAMPLE_ID

# 3. Collapse duplicated gene symbols exactly as in authors' common_scripts/remove_duplicated_genes.R
keep_sym <- !is.na(fd_raw$symbol) & fd_raw$symbol != ""
syms <- fd_raw$symbol[keep_sym]
cnt_sym <- cnt_raw[keep_sym, , drop = FALSE]
ord_mean <- order(rowMeans(cnt_sym), decreasing = TRUE)
keep_uniq <- ord_mean[!duplicated(syms[ord_mean])]
exmat <- cnt_sym[keep_uniq, meta$SAMPLE_ID, drop = FALSE]
rownames(exmat) <- syms[keep_uniq]
exmat <- exmat[order(rownames(exmat)), , drop = FALSE]
storage.mode(exmat) <- "integer"

cat("Genes before pre-filter:", nrow(exmat), "(paper reports 31,085)\n")

# 4. Exact authors' DESeq2 setup (all_analyses_platinum_cohort_101ind.qmd lines 708-731)
dds <- DESeqDataSetFromMatrix(
  countData = exmat,
  colData   = meta,
  design    = ~ tms_cat
)
dds <- dds[rowSums(counts(dds) >= 10) >= (nrow(meta) / 3), ]
dds$tms_cat <- relevel(dds$tms_cat, ref = "tms_low")
cat("Genes after pre-filter (>=10 in >=101/3):", nrow(dds), "(paper reports 16,376)\n")

dds <- DESeq(dds)
res_raw <- results(dds, name = "tms_cat_tms_high_vs_tms_low")

# Buggy default lfcShrink (reads unreplaced counts(dds))
res_bug <- lfcShrink(dds, coef = "tms_cat_tms_high_vs_tms_low", type = "apeglm", quiet = TRUE)

# Fixed lfcShrink (substitutes Cook's-replaced counts before shrinkage)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = "tms_cat_tms_high_vs_tms_low", type = "apeglm", quiet = TRUE)

# 5. Compute bug metrics
replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
tested   <- !is.na(res_raw$padj)
sig      <- tested & (res_raw$padj < 0.05)

lfc_bug <- res_bug$log2FoldChange
lfc_fix <- res_fix$log2FoldChange
delta   <- lfc_bug - lfc_fix
abs_delta <- abs(delta)

valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
flips_all <- valid & (sign(lfc_bug) * sign(lfc_fix) < 0)
flips_sig <- sig & flips_all
sig_d1    <- sig & valid & (abs_delta >= 1.0)

# Also check authors' volcano threshold (|LFC| > 2 & padj <= 0.05)
volc_bug_up   <- sum(valid & !is.na(res_bug$padj) & res_bug$padj <= 0.05 & lfc_bug > 2)
volc_bug_down <- sum(valid & !is.na(res_bug$padj) & res_bug$padj <= 0.05 & lfc_bug < -2)
volc_fix_up   <- sum(valid & !is.na(res_fix$padj) & res_fix$padj <= 0.05 & lfc_fix > 2)
volc_fix_down <- sum(valid & !is.na(res_fix$padj) & res_fix$padj <= 0.05 & lfc_fix < -2)

cat(sprintf("RESULTS: tested=%d, sig=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, max_d_all=%.4f\n",
            sum(tested), sum(sig), sum(replaced), sum(replaced & sig),
            sum(flips_all), sum(flips_sig), sum(sig_d1),
            if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
            if (any(valid)) max(abs_delta[valid]) else 0))

# 6. Independent ground-truth verification: limma-voom + Wilcoxon AUC on normalized counts
cnt_filt <- counts(dds)
norm_counts <- counts(dds, normalized = TRUE)
design_mat <- model.matrix(~ tms_cat, data = meta)
v <- voom(cnt_filt, design_mat, plot = FALSE)
fit_v <- eBayes(lmFit(v, design_mat))
voom_lfc <- fit_v$coefficients[, "tms_cattms_high"]

high_idx <- which(meta$tms_cat == "tms_high")
low_idx  <- which(meta$tms_cat == "tms_low")
n1 <- length(high_idx); n2 <- length(low_idx)

compute_auc_vec <- function(idx_vec) {
  sapply(idx_vec, function(gi) {
    x1 <- norm_counts[gi, high_idx]
    x2 <- norm_counts[gi, low_idx]
    r <- rank(c(x1, x2))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  })
}

# Check agreement across ALL significant flips (and all total flips)
sig_flip_idx <- which(flips_sig)
sig_flip_idx <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]

all_flip_idx <- which(flips_all)

voom_sig_agree <- 0; voom_sig_tot <- 0
auc_sig_agree  <- 0; auc_sig_tot  <- 0
sig_flip_genes <- list()

if (length(sig_flip_idx) > 0) {
  aucs_sig <- compute_auc_vec(sig_flip_idx)
  for (k in seq_along(sig_flip_idx)) {
    gi <- sig_flip_idx[k]
    vl <- unname(voom_lfc[gi])
    av <- aucs_sig[k]
    if (!is.na(vl) && vl != 0) {
      voom_sig_tot <- voom_sig_tot + 1
      if (sign(vl) == sign(lfc_fix[gi])) voom_sig_agree <- voom_sig_agree + 1
    }
    if (!is.na(av) && av != 0.5) {
      auc_sig_tot <- auc_sig_tot + 1
      if (sign(av - 0.5) == sign(lfc_fix[gi])) auc_sig_agree <- auc_sig_agree + 1
    }
    if (k <= 30) {
      sig_flip_genes[[k]] <- list(
        gene = rownames(dds)[gi],
        baseMean = res_raw$baseMean[gi],
        padj = res_raw$padj[gi],
        lfc_unshrunk = res_raw$log2FoldChange[gi],
        lfc_buggy_default = lfc_bug[gi],
        lfc_fixed_replaced = lfc_fix[gi],
        abs_delta = abs_delta[gi],
        direction_buggy = ifelse(lfc_bug[gi] > 0, "UP (❌)", "DOWN (❌)"),
        direction_fixed = ifelse(lfc_fix[gi] > 0, "UP (✅)", "DOWN (✅)"),
        voom_lfc = vl,
        wilcoxon_auc = av,
        max_raw_count_high = max(cnt_filt[gi, high_idx]),
        median_raw_count_high = median(cnt_filt[gi, high_idx]),
        max_raw_count_low = max(cnt_filt[gi, low_idx]),
        median_raw_count_low = median(cnt_filt[gi, low_idx])
      )
    }
  }
}

# Also check top 15 largest-delta significant genes (even if not flipped)
sig_rep_idx <- which(sig & replaced & valid)
sig_rep_idx <- sig_rep_idx[order(abs_delta[sig_rep_idx], decreasing = TRUE)]
top_shift_genes <- list()
for (k in seq_len(min(15, length(sig_rep_idx)))) {
  gi <- sig_rep_idx[k]
  av <- compute_auc_vec(gi)[1]
  top_shift_genes[[k]] <- list(
    gene = rownames(dds)[gi],
    padj = res_raw$padj[gi],
    lfc_unshrunk = res_raw$log2FoldChange[gi],
    lfc_buggy_default = lfc_bug[gi],
    lfc_fixed_replaced = lfc_fix[gi],
    abs_delta = abs_delta[gi],
    is_sig_flip = isTRUE(flips_sig[gi]),
    voom_lfc = unname(voom_lfc[gi]),
    wilcoxon_auc = av
  )
}

cat(sprintf("Ground truth on %d sig flips: limma-voom agrees with FIXED on %d/%d | Wilcoxon AUC agrees with FIXED on %d/%d\n",
            length(sig_flip_idx), voom_sig_agree, voom_sig_tot, auc_sig_agree, auc_sig_tot))

out <- list(
  pmcid = "PMC13818940",
  accession = "IMvigor210CoreBiologies (EGAS00001002556) + mmc2.xlsx (Table S3) + mmc3.zip",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ tms_cat",
  coef = "tms_cat_tms_high_vs_tms_low",
  shrink_type = "apeglm",
  n_samples = nrow(meta),
  cell_counts = as.list(table(meta$tms_cat)),
  n_genes_before_filter = nrow(exmat),
  n_genes_after_filter = nrow(dds),
  n_genes_tested = sum(tested),
  n_sig_padj_005 = sum(sig),
  n_replaced = sum(replaced),
  n_replaced_sig = sum(replaced & sig),
  n_total_flips = sum(flips_all),
  n_sig_flips = sum(flips_sig),
  n_sig_delta_ge_1 = sum(sig_d1),
  max_abs_delta_sig = if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
  max_abs_delta_all = if (any(valid)) max(abs_delta[valid]) else 0,
  volcano_lfc2_padj005 = list(
    buggy_up = volc_bug_up, buggy_down = volc_bug_down,
    fixed_up = volc_fix_up, fixed_down = volc_fix_down
  ),
  limma_voom_agreement_with_fixed = if (voom_sig_tot > 0) sprintf("%d/%d (%.1f%%)", voom_sig_agree, voom_sig_tot, 100 * voom_sig_agree / voom_sig_tot) else "NA (0 sig flips)",
  wilcoxon_auc_agreement_with_fixed = if (auc_sig_tot > 0) sprintf("%d/%d (%.1f%%)", auc_sig_agree, auc_sig_tot, 100 * auc_sig_agree / auc_sig_tot) else "NA (0 sig flips)",
  sig_flip_genes_top30 = sig_flip_genes,
  top_shifted_sig_genes = top_shift_genes
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved:", out_json, "\n")
