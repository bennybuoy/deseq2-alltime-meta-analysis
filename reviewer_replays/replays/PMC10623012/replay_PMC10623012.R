#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10623012)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10623012
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 vs edgeR Parity & Cook's-Replacement Audit Script
# Paper:   PMC10623012 (PNAS, 2023-10-23)
# DOI:     10.1073/pnas.2310344120
# Title:   Activity-induced MeCP2 phosphorylation regulates retinogeniculate
#          synapse refinement
# Data:    GEO SuperSeries GSE245026 -> Bulk RNA-seq SubSeries GSE245022
#          (9 featureCounts raw integer count matrices on GEO FTP)
# Methods: XML Methods state "edgeR (v3.34.1) or DESeq2 (v1.34.0)" with filter
#          rowSums(cpm(y)>1) >= n_per_group and apeglm shrinkage for DESeq2.
#          SI Appendix PDF (pnas.2310344120.sapp.pdf) verifies:
#          - Fig S3 (P15 6v6, P16 10v10, P30 6v6): Average log CPM + Fisher's
#            exact test (edgeR::exactTest)
#          - Fig S4 (8wk VC WT vs T308A): Average log CPM, 4,369 DEGs WT 6h vs
#            0h, 0 DEGs T308A 6h vs WT 6h
#          - Fig S6 (P27 LDR dLGN & VC, 0h & 4h): mean normalized counts vs
#            log2FC MA plots, Wald test (DESeq2), n = 4 per condition (< 7)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10623012")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10623012_out.json")

audit_deseq2 <- function(cmat, mdf, design_formula, coef_name, treat_col, treat_lvl, ref_lvl, label, min_cpm_n) {
  # XML filter: rowSums(cpm(y) > 1) >= (number of samples per group)
  keep <- rowSums(cpm(cmat) > 1) >= min_cpm_n
  c_sub <- cmat[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = mdf, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res_unsh <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_repl <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_repl) counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replaced <- sum(replaced_flag)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_unsh <- res_unsh$log2FoldChange
  padj_v <- res_unsh$padj
  bmean_v <- res_unsh$baseMean
  gnames <- rownames(dds)

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- !is.na(padj_v) & padj_v < 0.05
  is_flip <- valid & (lfc_bug * lfc_fix < 0)
  sig_flip_idx <- which(is_flip & sig05)
  delta <- abs(lfc_fix - lfc_bug)

  voom_fixed <- 0L; voom_total <- 0L; wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    design_mat <- model.matrix(design_formula, data = mdf)
    dge <- calcNormFactors(DGEList(counts = counts(dds)))
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    # match coefficient column
    vcol <- which(colnames(design_mat) == paste0(treat_col, treat_lvl))
    if (length(vcol) == 0) vcol <- 2
    voom_lfc <- fit$coefficients[, vcol]
    norm_cnt <- counts(dds, normalized = TRUE)
    idx_t <- which(mdf[[treat_col]] == treat_lvl)
    idx_r <- which(mdf[[treat_col]] == ref_lvl)
    calc_auc <- function(g) {
      x <- norm_cnt[g, idx_t]; y <- norm_cnt[g, idx_r]
      r <- rank(c(x, y))
      (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
    }
    ord <- sig_flip_idx[order(delta[sig_flip_idx], decreasing = TRUE)]
    for (i in ord) {
      g <- gnames[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(g)
      ag_voom <- !is.na(vl) && (sign(vl) == sign(lfc_fix[i]))
      ag_wilcox <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[i]))
      voom_total <- voom_total + 1L
      if (ag_voom) voom_fixed <- voom_fixed + 1L
      wilcox_total <- wilcox_total + 1L
      if (ag_wilcox) wilcox_fixed <- wilcox_fixed + 1L
      if (length(top_flips) < 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g, baseMean = round(bmean_v[i], 2), padj = signif(padj_v[i], 4),
          lfc_unshrunk = signif(lfc_unsh[i], 6), lfc_buggy = signif(lfc_bug[i], 6),
          lfc_fixed = signif(lfc_fix[i], 6), delta_lfc = signif(delta[i], 6),
          voom_lfc = signif(vl, 6), wilcox_auc = round(auc, 4),
          agrees_voom = ag_voom, agrees_wilcox = ag_wilcox, replaced = isTRUE(replaced_flag[i])
        )
      }
    }
  }

  cat(sprintf("  [DESeq2 %s] kept=%d tested=%d has_repl=%s repl=%d deg05=%d flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f max_d_all=%.4f voom=%d/%d wilcox=%d/%d\n",
              label, nrow(c_sub), sum(valid), has_repl, n_replaced, sum(sig05), sum(is_flip), length(sig_flip_idx),
              sum(sig05 & valid & delta >= 1.0), max(c(0, delta[sig05 & valid])), max(c(0, delta[valid])),
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    label = label, n_genes_kept = nrow(c_sub), n_genes_tested = sum(valid),
    has_replaceCounts = has_repl, n_replaced = n_replaced, n_deg_padj05 = sum(sig05),
    n_total_flips = sum(is_flip), n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = sum(sig05 & valid & delta >= 1.0),
    max_abs_delta_sig = signif(max(c(0, delta[sig05 & valid])), 6),
    max_abs_delta_all = signif(max(c(0, delta[valid])), 6),
    voom_fixed = voom_fixed, voom_total = voom_total,
    wilcox_fixed = wilcox_fixed, wilcox_total = wilcox_total,
    top_sig_flips = top_flips
  )
}

# Exact SRA-verified WT vs QKI mapping for P16 dLGN and P16 VC (from PRJNA1026636 SRA XML)
p16_wt_nums <- c("4", "18", "26", "34", "44", "50", "54", "57", "61", "65")
p16_qki_nums <- c("3", "17", "27", "35", "47", "49", "55", "56", "62", "64")

load_p16 <- function(fname, prefix) {
  df <- read.delim(gzfile(file.path(data_dir, fname)), comment.char = "#", header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  cmat <- as.matrix(df[, -1, drop = FALSE])
  storage.mode(cmat) <- "integer"
  rownames(cmat) <- df[[1]]
  nums <- sub(paste0("^", prefix, "([0-9]+)_.*$"), "\\1", colnames(cmat))
  colnames(cmat) <- paste0(prefix, nums)
  geno <- ifelse(nums %in% p16_wt_nums, "WT", ifelse(nums %in% p16_qki_nums, "QKI", NA))
  stopifnot(!any(is.na(geno)))
  mdf <- data.frame(sample = colnames(cmat), genotype = factor(geno, levels = c("WT", "QKI")), row.names = colnames(cmat))
  list(cmat = cmat, mdf = mdf)
}

cat("=== 1. P16 dLGN (10 WT vs 10 QKI; Fig S3 reports 0 DEGs, Fisher's exact test / edgeR) ===\n")
p16_dlgn <- load_p16("GSE245022_10-WT_10-QKI_dLGN_P16_exon-counts.txt.gz", "D")
y1 <- DGEList(counts = p16_dlgn$cmat, group = p16_dlgn$mdf$genotype)
y1 <- y1[rowSums(cpm(y1) > 1) >= 10, , keep.lib.sizes = FALSE]
y1 <- calcNormFactors(y1); y1 <- estimateDisp(y1)
et1 <- exactTest(y1)
cat(sprintf("  [edgeR exactTest P16_dLGN] kept=%d deg_fdr05=%d\n", nrow(y1), sum(p.adjust(et1$table$PValue, "BH") < 0.05)))
res_p16_dlgn <- audit_deseq2(p16_dlgn$cmat, p16_dlgn$mdf, ~ genotype, "genotype_QKI_vs_WT", "genotype", "QKI", "WT", "P16_dLGN_10v10", 10)

cat("=== 2. P16 Visual Cortex (10 WT vs 10 QKI; Fig S3 reports 0 DEGs, Fisher's exact test / edgeR) ===\n")
p16_vc <- load_p16("GSE245022_10-WT_10QKI_VC_P16_exon-counts.txt.gz", "V")
y2 <- DGEList(counts = p16_vc$cmat, group = p16_vc$mdf$genotype)
y2 <- y2[rowSums(cpm(y2) > 1) >= 10, , keep.lib.sizes = FALSE]
y2 <- calcNormFactors(y2); y2 <- estimateDisp(y2)
et2 <- exactTest(y2)
cat(sprintf("  [edgeR exactTest P16_VC] kept=%d deg_fdr05=%d\n", nrow(y2), sum(p.adjust(et2$table$PValue, "BH") < 0.05)))
res_p16_vc <- audit_deseq2(p16_vc$cmat, p16_vc$mdf, ~ genotype, "genotype_QKI_vs_WT", "genotype", "QKI", "WT", "P16_VC_10v10", 10)

cat("=== 3. 8wk Visual Cortex WT vs T308A 0hr/6hr (Fig S4 reports 4,369 DEGs WT6vWT0, 0 DEGs T308A6vWT6) ===\n")
df8 <- read.delim(gzfile(file.path(data_dir, "GSE245022_WT_T308A_8wk_VC_0hr_6hr_RNAseq_genebody_counts.txt.gz")),
                  header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
c8 <- as.matrix(df8[, -1, drop = FALSE]); storage.mode(c8) <- "integer"; rownames(c8) <- df8[[1]]
grp8 <- sub("_[0-9]+$", "", colnames(c8))
m8 <- data.frame(sample = colnames(c8), group = factor(grp8, levels = c("WT_6hr", "WT_0hr", "T308A_0hr", "T308A_6hr")), row.names = colnames(c8))

# Cross-check Fig S4 Left (WT_6hr [5] vs WT_0hr [3], published = 4,369 DEGs) under edgeR vs DESeq2!
idx_wt <- which(grp8 %in% c("WT_0hr", "WT_6hr"))
c_wt <- c8[, idx_wt]
g_wt <- factor(grp8[idx_wt], levels = c("WT_0hr", "WT_6hr"))
for (nmin in c(3, 4)) {
  y_w <- DGEList(counts = c_wt, group = g_wt)
  y_w <- y_w[rowSums(cpm(y_w) > 1) >= nmin, , keep.lib.sizes = FALSE]
  y_w <- calcNormFactors(y_w); y_w <- estimateDisp(y_w)
  et_w <- exactTest(y_w)
  ql_w <- glmQLFTest(glmQLFit(y_w, model.matrix(~ g_wt)), coef = 2)
  dds_w <- DESeq(DESeqDataSetFromMatrix(c_wt[rowSums(cpm(c_wt) > 1) >= nmin, ], data.frame(g = g_wt, row.names = colnames(c_wt)), ~ g), quiet = TRUE)
  r_w <- results(dds_w)
  cat(sprintf("  [FigS4 WT6vWT0 parity min_n=%d] edgeR_exactTest=%d | edgeR_QLF=%d | DESeq2_padj05=%d (published=4369)\n",
              nmin, sum(p.adjust(et_w$table$PValue, "BH") < 0.05),
              sum(p.adjust(ql_w$table$PValue, "BH") < 0.05),
              sum(!is.na(r_w$padj) & r_w$padj < 0.05)))
}

# Also test edgeR on full 4-group object for WT_6hr vs WT_0hr and T308A_6hr vs WT_6hr
y8_all <- DGEList(counts = c8, group = m8$group)
y8_all <- y8_all[rowSums(cpm(y8_all) > 1) >= 3, , keep.lib.sizes = FALSE]
y8_all <- calcNormFactors(y8_all); y8_all <- estimateDisp(y8_all)
et8_wt <- exactTest(y8_all, pair = c("WT_0hr", "WT_6hr"))
et8_t3 <- exactTest(y8_all, pair = c("WT_6hr", "T308A_6hr"))
cat(sprintf("  [FigS4 4-group edgeR exactTest min_n=3] WT6vWT0=%d (pub=4369) | T308A6vWT6=%d (pub=0)\n",
            sum(p.adjust(et8_wt$table$PValue, "BH") < 0.05),
            sum(p.adjust(et8_t3$table$PValue, "BH") < 0.05)))

# DESeq2 + apeglm on 8wk VC (T308A_6hr n=10 vs WT_6hr n=5) both pairwise and 4-group
idx_6h <- which(grp8 %in% c("WT_6hr", "T308A_6hr"))
m_6h <- data.frame(sample = colnames(c8)[idx_6h], group = factor(grp8[idx_6h], levels = c("WT_6hr", "T308A_6hr")), row.names = colnames(c8)[idx_6h])
res_8wk_pair <- audit_deseq2(c8[, idx_6h], m_6h, ~ group, "group_T308A_6hr_vs_WT_6hr", "group", "T308A_6hr", "WT_6hr", "8wk_VC_T308A6_vs_WT6_pair", 5)
res_8wk_4grp_t3 <- audit_deseq2(c8, m8, ~ group, "group_T308A_6hr_vs_WT_6hr", "group", "T308A_6hr", "WT_6hr", "8wk_VC_4grp_T308A6_vs_WT6", 3)
res_8wk_4grp_wt <- audit_deseq2(c8, m8, ~ group, "group_WT_0hr_vs_WT_6hr", "group", "WT_0hr", "WT_6hr", "8wk_VC_4grp_WT0_vs_WT6", 3)

cat("=== 4. P27 LDR dLGN & VC (Fig S6: ONLY Wald test / DESeq2 MA plots in paper; n=4 per condition < 7) ===\n")
audit_ldr <- function(fname, tag) {
  df <- read.delim(gzfile(file.path(data_dir, fname)), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  cmat <- as.matrix(df[, -1, drop = FALSE]); storage.mode(cmat) <- "integer"; rownames(cmat) <- df[[1]]
  # cols like LGN14_KI_0, LGN15_KI_4, LGN16_WT_0, LGN13_WT_4
  parts <- strsplit(colnames(cmat), "_")
  geno <- vapply(parts, `[`, character(1), 2)
  hr <- vapply(parts, `[`, character(1), 3)
  res_list <- list()
  for (h in c("0", "4")) {
    idx <- which(hr == h)
    m <- data.frame(sample = colnames(cmat)[idx], genotype = factor(geno[idx], levels = c("WT", "KI")), row.names = colnames(cmat)[idx])
    res_list[[paste0(tag, "_", h, "h")]] <- audit_deseq2(cmat[, idx], m, ~ genotype, "genotype_KI_vs_WT", "genotype", "KI", "WT", paste0(tag, "_LDR_", h, "h_4v4"), 4)
  }
  res_list
}
ldr_dlgn <- audit_ldr("GSE245022_LDR0h_4h_P27_dLGN_exon-counts.txt.gz", "P27_dLGN")
ldr_vc <- audit_ldr("GSE245022_LDR0h_4h_P27_VC_exon-counts.txt.gz", "P27_VC")

out <- list(
  pmcid = "PMC10623012",
  doi = "10.1073/pnas.2310344120",
  accession = "GSE245022 (SubSeries of GSE245026)",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  edgeR_version = as.character(packageVersion("edgeR")),
  P16_dLGN_10v10 = res_p16_dlgn,
  P16_VC_10v10 = res_p16_vc,
  VC_8wk_T308A6_vs_WT6_pair = res_8wk_pair,
  VC_8wk_4grp_T308A6_vs_WT6 = res_8wk_4grp_t3,
  VC_8wk_4grp_WT0_vs_WT6 = res_8wk_4grp_wt,
  LDR_P27_dLGN_4v4 = ldr_dlgn,
  LDR_P27_VC_4v4 = ldr_vc
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("PMC10623012 DONE.\n")
