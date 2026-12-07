#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9241843)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9241843
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC9241843
# Paper: Trachsel et al. (2022), Microbiology Spectrum 10(3):e02202-21 (DOI: 10.1128/spectrum.02202-21)
# Title: "Short Chain Fatty Acids and Bacterial Taxa Associated with Reduced Salmonella enterica serovar I 4,[5],12:i:- Shedding in Swine Fed a Diet Supplemented with Resistant Potato Starch"
# Data/Code: GitHub USDA-FSEPRU/FS12b (data/FS12b_OTU.tsv, data/FS12b_meta.tsv, data/FS12b_tax.tsv, scripts/FS12b_16s_figs.R, output/Control_vs_All_DESeq.tsv)
# Design: Per (day, tissue) slice across 8 slices (D0/D2/D7/D14/D21 F, D21 C, D21 X, D21 I), ~ treatment (Control ref vs RPS, Acid/FAM, RCS; n=8-10 pigs/cell >= 7)
# Author exact code (FS12b_16s_figs.R L593-650): DESeq(dds, test='Wald', fitType='parametric') + lfcShrink(dds, coef=..., type='apeglm')
# Environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
repo_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9241843", "FS12b")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9241843", "replay_PMC9241843_out.json")

cat("=== PMC9241843 Replay: USDA-FSEPRU/FS12b Swine 16S OTU (n=8-10/cell) ===\n")
otu_df <- read.delim(file.path(repo_dir, "data", "FS12b_OTU.tsv"), header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
rownames(otu_df) <- otu_df$sample_ID
otu_mat <- t(as.matrix(otu_df[, -1, drop = FALSE]))
storage.mode(otu_mat) <- "integer"

meta <- read.delim(file.path(repo_dir, "data", "FS12b_meta.tsv"), header = TRUE, stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_ID
tax <- read.delim(file.path(repo_dir, "data", "FS12b_tax.tsv"), header = TRUE, stringsAsFactors = FALSE)
rownames(tax) <- tax$OTU

# Align samples
common_s <- intersect(colnames(otu_mat), rownames(meta))
otu_mat <- otu_mat[, common_s, drop = FALSE]
meta <- meta[common_s, , drop = FALSE]
# Global pre-filter matching Methods ("OTUs with fewer than 10 counts globally were removed") / FS12b_16s_figs.R (> 5)
# Check FS12b_OTU.tsv global min rowSums
cat(sprintf("Loaded %d OTUs x %d samples (min global OTU sum = %d)\n", nrow(otu_mat), ncol(otu_mat), min(rowSums(otu_mat))))
otu_mat <- otu_mat[rowSums(otu_mat) > 5L, , drop = FALSE]

pub_df <- read.delim(file.path(repo_dir, "output", "Control_vs_All_DESeq.tsv"), header = TRUE, stringsAsFactors = FALSE)
cat("Loaded published Control_vs_All_DESeq.tsv:", nrow(pub_df), "rows\n")

calc_wilcox_auc <- function(vals, idx_case, idx_ctrl) {
  x <- vals[idx_case]; y <- vals[idx_ctrl]
  r <- rank(c(x, y))
  n1 <- length(x); n0 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

slices <- list(
  c("D0",  "F"),
  c("D2",  "F"),
  c("D7",  "F"),
  c("D14", "F"),
  c("D21", "F"),
  c("D21", "C"),
  c("D21", "X"),
  c("D21", "I")
)

all_contrasts <- list()
pub_matches_bug <- numeric(0)
pub_matches_fix <- numeric(0)
pub_matches_pub <- numeric(0)

for (sl in slices) {
  day_v <- sl[1]; tis_v <- sl[2]
  keep_s <- meta$day == day_v & meta$tissue == tis_v & meta$treatment %in% c("Control", "Acid", "RCS", "RPS")
  sub_meta <- meta[keep_s, , drop = FALSE]
  sub_mat <- otu_mat[, rownames(sub_meta), drop = FALSE]
  sub_mat <- sub_mat[rowSums(sub_mat) > 1L, , drop = FALSE]
  sub_meta$treatment <- factor(sub_meta$treatment, levels = c("Control", "Acid", "RCS", "RPS"))

  dds <- DESeqDataSetFromMatrix(countData = sub_mat, colData = sub_meta, design = ~ treatment)
  sf_used <- "ratio"
  dds <- tryCatch({
    DESeq(dds, test = "Wald", fitType = "parametric", quiet = TRUE)
  }, error = function(e) {
    sf_used <<- "poscounts"
    DESeq(dds, test = "Wald", fitType = "parametric", sfType = "poscounts", quiet = TRUE)
  })

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  rep_flag <- rowSums(raw_c != rep_c) > 0

  # limma-voom
  dge <- tryCatch(calcNormFactors(DGEList(counts = sub_mat)), error = function(e) DGEList(counts = sub_mat))
  mm <- model.matrix(~ treatment, data = sub_meta)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  norm_c <- counts(dds, normalized = TRUE)

  for (tr in c("RPS", "Acid", "RCS")) {
    coef_name <- paste0("treatment_", tr, "_vs_Control")
    if (!(coef_name %in% resultsNames(dds))) next
    res_mle <- results(dds, name = coef_name, alpha = 0.05, cooksCutoff = TRUE, pAdjustMethod = "BH")
    res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))
    res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

    voom_lfc <- fit$coefficients[rownames(dds), paste0("treatment", tr)]
    idx_case <- which(sub_meta$treatment == tr)
    idx_ctrl <- which(sub_meta$treatment == "Control")

    padj <- res_bug$padj
    lfc_bug <- res_bug$log2FoldChange
    lfc_fix <- res_fix$log2FoldChange
    lfc_mle <- res_mle$log2FoldChange
    delta <- lfc_fix - lfc_bug
    abs_delta <- abs(delta)

    tested <- !is.na(padj)
    sig05 <- tested & (padj < 0.05)
    flips_all <- tested & !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
    flips_sig <- sig05 & flips_all
    sig_d1 <- sig05 & !is.na(abs_delta) & (abs_delta >= 1)

    sig_flip_idx <- which(flips_sig)
    voom_fix <- 0L; wilcox_fix <- 0L
    top_flips <- list()
    if (length(sig_flip_idx) > 0) {
      ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
      for (k in seq_along(ord)) {
        j <- ord[k]
        g <- rownames(dds)[j]
        vl <- unname(voom_lfc[g])
        auc <- calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl)
        if (!is.na(vl) && sign(vl) == sign(lfc_fix[j])) voom_fix <- voom_fix + 1L
        ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
        if (ws == sign(lfc_fix[j])) wilcox_fix <- wilcox_fix + 1L
        # Look up in published Control_vs_All_DESeq.tsv
        comp_pub <- paste0(tr, "_vs_Control")
        pr <- pub_df[pub_df$day == day_v & pub_df$tissue == tis_v & pub_df$comp == comp_pub & pub_df$OTU == g, , drop = FALSE]
        top_flips[[length(top_flips) + 1]] <- list(
          otu = g,
          genus = if (g %in% rownames(tax)) tax[g, "Genus"] else NA_character_,
          family = if (g %in% rownames(tax)) tax[g, "Family"] else NA_character_,
          baseMean = unname(res_mle$baseMean[j]),
          padj = unname(padj[j]),
          mle_lfc = unname(lfc_mle[j]),
          lfc_buggy = unname(lfc_bug[j]),
          lfc_fixed = unname(lfc_fix[j]),
          abs_delta = unname(abs_delta[j]),
          voom_lfc = vl,
          wilcox_auc = auc,
          pub_lfc = if (nrow(pr) >= 1) pr$log2FoldChange[1] else NA_real_,
          pub_padj = if (nrow(pr) >= 1) pr$padj[1] else NA_real_
        )
      }
    }

    # Accumulate published cross-check
    comp_pub <- paste0(tr, "_vs_Control")
    p_sub <- pub_df[pub_df$day == day_v & pub_df$tissue == tis_v & pub_df$comp == comp_pub, , drop = FALSE]
    if (nrow(p_sub) > 0) {
      m <- match(p_sub$OTU, rownames(dds))
      ok <- !is.na(m) & !is.na(lfc_bug[m]) & !is.na(lfc_fix[m])
      if (any(ok)) {
        pub_matches_pub <- c(pub_matches_pub, p_sub$log2FoldChange[ok])
        pub_matches_bug <- c(pub_matches_bug, lfc_bug[m[ok]])
        pub_matches_fix <- c(pub_matches_fix, lfc_fix[m[ok]])
      }
    }

    sig_idx <- which(sig05)
    max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0
    max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0
    key <- paste(day_v, tis_v, paste0(tr, "_vs_Control"), sep = "_")

    cat(sprintf("%-22s | sf=%-9s tested=%4d sig05=%3d repl=%3d flips=%3d sig_flips=%2d sig_d1=%2d maxD_sig=%.4f | voom=%d/%d auc=%d/%d\n",
                key, sf_used, sum(tested), sum(sig05), sum(rep_flag),
                sum(flips_all), length(sig_flip_idx), sum(sig_d1), max_d_sig,
                voom_fix, length(sig_flip_idx), wilcox_fix, length(sig_flip_idx)))

    all_contrasts[[key]] <- list(
      key = key, day = day_v, tissue = tis_v, treatment = tr, sf_type = sf_used,
      case_n = length(idx_case), ctrl_n = length(idx_ctrl),
      n_genes_tested = sum(tested), n_sig05 = sum(sig05), n_replaced = sum(rep_flag),
      n_total_flips = sum(flips_all), n_sig_flips = length(sig_flip_idx),
      n_sig_delta_ge_1 = sum(sig_d1), max_abs_delta_all = max_d_all, max_abs_delta_sig = max_d_sig,
      voom_fixed = voom_fix, voom_total = length(sig_flip_idx),
      wilcox_fixed = wilcox_fix, wilcox_total = length(sig_flip_idx),
      top_sig_flips = top_flips
    )
  }
}

pub_crosscheck <- list(
  n_matched = length(pub_matches_pub),
  cor_bug = if (length(pub_matches_pub) >= 3) cor(pub_matches_pub, pub_matches_bug) else NA_real_,
  cor_fix = if (length(pub_matches_pub) >= 3) cor(pub_matches_pub, pub_matches_fix) else NA_real_,
  med_abs_diff_bug = if (length(pub_matches_pub) >= 1) median(abs(pub_matches_pub - pub_matches_bug)) else NA_real_,
  med_abs_diff_fix = if (length(pub_matches_pub) >= 1) median(abs(pub_matches_pub - pub_matches_fix)) else NA_real_
)
cat(sprintf("Published Control_vs_All_DESeq.tsv cross-check: n=%d cor_bug=%.6f cor_fix=%.6f med_diff_bug=%.4g\n",
            pub_crosscheck$n_matched, pub_crosscheck$cor_bug, pub_crosscheck$cor_fix, pub_crosscheck$med_abs_diff_bug))

out <- list(
  pmcid = "PMC9241843",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  pub_crosscheck = pub_crosscheck,
  contrasts = all_contrasts
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Wrote:", out_json, "\n")
