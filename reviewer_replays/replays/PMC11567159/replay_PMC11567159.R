#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11567159)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11567159
# ---------------------------------------------------------------------------
# Standalone replay audit of PMC11567159 (Sturgill et al., NAR Cancer 2024)
# DOI: 10.1093/narcan/zcae045
# Author code: github.com/isturgill/Sturgill_BAP1/results/activity_signature/activity_signature.qmd
#
# Critical finding: Although both primary DESeq2 + apeglm models include continuous tumor `purity`
#   Model 1 (Pooled 5 cancers: CHOL, KIRC, LIHC, MESO, UVM): design = ~ subtype + purity + alteration_type
#   Model 2 (TCGA-LIHC Mutant-like vs Wildtype-like):        design = ~ subtype + purity + bap1_activity_class
# TCGA ABSOLUTE purity is discretized to 2 decimal places (0.01 grid), causing exact model.matrix
# row ties with n >= 7 (up to n = 10 identical rows; 109/515 replaceable in Model 1, 100/358 in Model 2)!
# Consequently, DESeq2 Cook's outlier replacement STILL TRIGGERS despite the continuous covariate!
#
# This script replays BOTH author models verbatim on local GDC STAR unstranded counts
# (<DATA_DIR>{CHOL,KIRC,LIHC,MESO,UVM}_clean.rds) +
# exact author sample_anno.txt, comparing default buggy lfcShrink(apeglm) vs fixed replaced-counts
# lfcShrink(apeglm) and cross-checking against the authors' published GitHub DE tables.

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()[3]
log_msg <- function(...) {
  cat(sprintf("[%6.1fs] ", proc.time()[3] - t0), paste0(...), "\n", sep = "")
  flush.console()
}

repo_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11567159", "Sturgill_BAP1")
tcga_dir <- Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")
out_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11567159")

sa <- fread(file.path(repo_dir, "results/activity_signature/sample_anno.txt"))

# Helper: Load primary_tumour STAR counts for a list of TCGA cohorts
load_tcga_counts <- function(cohorts_short) {
  mats <- list()
  gene_sym <- NULL
  for (coh in cohorts_short) {
    obj <- readRDS(file.path(tcga_dir, paste0(coh, "_clean.rds")))
    cnt <- obj$counts
    # Keep primary tumours (matching -01 barcodes in sample_anno.txt)
    pt_idx <- grep("__primary_tumour$", colnames(cnt))
    cnt <- cnt[, pt_idx, drop = FALSE]
    colnames(cnt) <- sub("__primary_tumour$", "-01", colnames(cnt))
    # Strip Ensembl version suffix identically to activity_signature.qmd lines 112-114
    ens <- sub("\\..*", "", rownames(cnt))
    keep_u <- !duplicated(ens)
    cnt <- cnt[keep_u, , drop = FALSE]
    rownames(cnt) <- ens[keep_u]
    if (is.null(gene_sym) && !is.null(obj$gene_info)) {
      gi <- obj$gene_info
      gi_ens <- sub("\\..*", "", gi$gene_id)
      ku <- !duplicated(gi_ens)
      gene_sym <- setNames(gi$gene_name[ku], gi_ens[ku])
    }
    mats[[coh]] <- cnt
  }
  common_g <- Reduce(intersect, lapply(mats, rownames))
  mat <- do.call(cbind, lapply(mats, function(m) m[common_g, , drop = FALSE]))
  storage.mode(mat) <- "integer"
  list(mat = mat, gene_sym = gene_sym)
}

audit_model <- function(mat, meta_df, design_formula, contrast_col, ref_lvl, test_lvl, coef_name,
                        pub_mle_path, pub_shr_path, label, gene_sym) {
  log_msg("====================================================================")
  log_msg("MODEL: ", label)
  meta_df <- as.data.frame(meta_df)
  rownames(meta_df) <- meta_df$tcga_id
  common_s <- intersect(meta_df$tcga_id, colnames(mat))
  meta_df <- meta_df[common_s, , drop = FALSE]
  cnt <- mat[, common_s, drop = FALSE]
  meta_df[[contrast_col]] <- factor(meta_df[[contrast_col]], levels = c(ref_lvl, test_lvl))
  meta_df$subtype <- factor(meta_df$subtype)

  # Exact author low-count filter: rowSums(counts >= 10) >= smallest_group_size
  smallest_grp <- sum(meta_df[[contrast_col]] == test_lvl)
  keep <- rowSums(cnt >= 10) >= smallest_grp
  cnt_f <- cnt[keep, , drop = FALSE]

  mm <- model.matrix(design_formula, data = meta_df)
  row_keys <- apply(mm, 1, paste, collapse = "|")
  max_cell <- max(table(row_keys))
  n_repl_samples <- sum(DESeq2:::nOrMoreInCell(mm, 7))
  log_msg(sprintf("  Samples=%d (%s=%d, %s=%d) | filtered_genes=%d (smallest_grp=%d) | max_mm_cell=%d | replaceable_samples=%d/%d",
                  ncol(cnt_f), ref_lvl, sum(meta_df[[contrast_col]] == ref_lvl),
                  test_lvl, sum(meta_df[[contrast_col]] == test_lvl),
                  nrow(cnt_f), smallest_grp, max_cell, n_repl_samples, ncol(cnt_f)))

  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta_df, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  res_raw <- results(dds, name = coef_name)
  log_msg("  Running lfcShrink(apeglm) buggy vs fixed ...")
  res_bug <- lfcShrink(dds, coef = coef_name, res = res_raw, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_raw, type = "apeglm", quiet = TRUE)

  tested <- !is.na(res_raw$padj)
  n_tested <- sum(tested)
  n_rep_tested <- if (has_rep) sum(mcols(dds)$replace & tested, na.rm = TRUE) else 0L
  lfc_b <- res_bug$log2FoldChange
  lfc_f <- res_fix$log2FoldChange
  padj  <- res_raw$padj
  delta <- lfc_f - lfc_b

  total_flips <- tested & !is.na(lfc_b) & !is.na(lfc_f) & (sign(lfc_b) != sign(lfc_f)) & (lfc_b != 0) & (lfc_f != 0)
  sig_flips   <- total_flips & (padj < 0.05)
  sig_d1      <- tested & (padj < 0.05) & !is.na(delta) & (abs(delta) >= 1)
  sig_idx     <- which(tested & padj < 0.05 & !is.na(delta))
  max_abs_d_sig <- if (length(sig_idx) > 0) max(abs(delta[sig_idx])) else 0
  max_abs_d_all <- max(abs(delta[tested & !is.na(delta)]), na.rm = TRUE)

  # Published GitHub table cross-check (protein-coding subset)
  pub_mle <- read.delim(pub_mle_path, sep = "\t")
  pub_shr <- read.delim(pub_shr_path, sep = "\t")
  ov <- intersect(rownames(pub_shr), rownames(res_bug))
  cor_bug_pub <- cor(res_bug[ov, "log2FoldChange"], pub_shr[ov, "log2FoldChange"], use = "complete.obs")
  cor_fix_pub <- cor(res_fix[ov, "log2FoldChange"], pub_shr[ov, "log2FoldChange"], use = "complete.obs")
  cor_mle_pub <- cor(res_raw[ov, "log2FoldChange"], pub_mle[ov, "log2FoldChange"], use = "complete.obs")
  med_abs_bug_pub <- median(abs(res_bug[ov, "log2FoldChange"] - pub_shr[ov, "log2FoldChange"]), na.rm = TRUE)

  # Check protein-coding published subset specifically
  ov_tested <- rownames(res_bug) %in% ov
  n_rep_pub <- if (has_rep) sum(mcols(dds)$replace & ov_tested, na.rm = TRUE) else 0L
  n_sig_flips_pub <- sum(sig_flips & ov_tested)
  n_sig_d1_pub    <- sum(sig_d1 & ov_tested)
  max_d_sig_pub   <- if (any(tested & ov_tested & padj < 0.05)) max(abs(delta[tested & ov_tested & padj < 0.05]), na.rm = TRUE) else 0

  # Independent comparators (limma-voom & Wilcoxon AUC) on sig_flips (or top shifted sig genes if 0 sig flips)
  target_idx <- which(sig_flips)
  if (length(target_idx) == 0 && any(tested & !is.na(delta) & abs(delta) > 0)) {
    # Inspect top 10 shifted genes (prioritizing sig then all)
    cand <- if (any(tested & padj < 0.05 & abs(delta) > 1e-6)) which(tested & padj < 0.05 & abs(delta) > 1e-6) else which(tested & abs(delta) > 1e-6)
    target_idx <- cand[order(-abs(delta[cand]))][seq_len(min(10, length(cand)))]
  }

  voom_agree_fix <- 0L; voom_agree_bug <- 0L
  wilcox_agree_fix <- 0L; wilcox_agree_bug <- 0L
  detail_df <- data.frame()

  if (length(target_idx) > 0) {
    dge <- calcNormFactors(DGEList(counts = counts(dds, normalized = FALSE)))
    v <- voom(dge, mm, plot = FALSE)
    fit <- eBayes(lmFit(v, mm))
    mm_col <- paste0(contrast_col, test_lvl)
    voom_lfc <- fit$coefficients[target_idx, mm_col]

    nc <- counts(dds, normalized = TRUE)
    idx_num <- which(as.character(colData(dds)[[contrast_col]]) == test_lvl)
    idx_den <- which(as.character(colData(dds)[[contrast_col]]) == ref_lvl)
    n1 <- length(idx_num); n0 <- length(idx_den)
    aucs <- vapply(target_idx, function(i) {
      x <- nc[i, idx_num]; y <- nc[i, idx_den]
      r <- rank(c(x, y))
      (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
    }, numeric(1))

    if (sum(sig_flips) > 0) {
      voom_agree_fix   <- sum(sign(voom_lfc) == sign(lfc_f[target_idx]), na.rm = TRUE)
      voom_agree_bug   <- sum(sign(voom_lfc) == sign(lfc_b[target_idx]), na.rm = TRUE)
      wilcox_agree_fix <- sum(sign(aucs - 0.5) == sign(lfc_f[target_idx]), na.rm = TRUE)
      wilcox_agree_bug <- sum(sign(aucs - 0.5) == sign(lfc_b[target_idx]), na.rm = TRUE)
    }

    gids <- rownames(dds)[target_idx]
    syms <- unname(gene_sym[gids]); syms[is.na(syms)] <- gids[is.na(syms)]
    raw_c <- counts(dds, normalized = FALSE)[target_idx, , drop = FALSE]
    rep_c <- if (has_rep) counts(dds, replaced = TRUE)[target_idx, , drop = FALSE] else raw_c
    pub_lfc <- ifelse(gids %in% rownames(pub_shr), pub_shr[gids, "log2FoldChange"], NA_real_)

    detail_df <- data.frame(
      gene_id = gids,
      symbol = syms,
      in_pub_table = gids %in% rownames(pub_shr),
      padj = padj[target_idx],
      lfc_mle = res_raw$log2FoldChange[target_idx],
      lfc_pub_shrunk = pub_lfc,
      lfc_buggy = lfc_b[target_idx],
      lfc_fixed = lfc_f[target_idx],
      abs_delta = abs(delta[target_idx]),
      is_flip = as.logical(total_flips[target_idx]),
      voom_lfc = as.numeric(voom_lfc),
      wilcox_auc = as.numeric(aucs),
      n_samples_replaced = as.integer(rowSums(raw_c != rep_c)),
      max_raw_count = as.integer(apply(raw_c, 1, max)),
      max_replaced_count = as.integer(apply(rep_c, 1, max)),
      stringsAsFactors = FALSE
    )
    detail_df <- detail_df[order(-detail_df$abs_delta), ]
  }

  log_msg(sprintf("  RESULTS: tested=%d rep=%d (pub_ov=%d rep_pub=%d) flips=%d sig05_flips=%d (pub=%d) sig|d|>=1=%d (pub=%d) max|d|_sig=%.4f (pub=%.4f) max|d|_all=%.4f",
                  n_tested, n_rep, length(ov), n_rep_pub, sum(total_flips), sum(sig_flips), n_sig_flips_pub,
                  sum(sig_d1), n_sig_d1_pub, max_abs_d_sig, max_d_sig_pub, max_abs_d_all))
  log_msg(sprintf("  PUB MATCH: cor(bug,pub)=%.6f cor(fix,pub)=%.6f cor(mle,pub)=%.6f med|bug-pub|=%.2e | voom=%d/%d wilcox=%d/%d",
                  cor_bug_pub, cor_fix_pub, cor_mle_pub, med_abs_bug_pub,
                  voom_agree_fix, sum(sig_flips), wilcox_agree_fix, sum(sig_flips)))
  if (nrow(detail_df) > 0) {
    print(head(detail_df[, c("symbol", "in_pub_table", "padj", "lfc_pub_shrunk", "lfc_buggy", "lfc_fixed", "abs_delta", "is_flip", "voom_lfc", "wilcox_auc", "n_samples_replaced")], 10), row.names = FALSE)
    flush.console()
  }

  list(
    label = label,
    n_samples = ncol(cnt_f),
    max_mm_cell = as.integer(max_cell),
    n_replaceable_samples = as.integer(n_repl_samples),
    n_genes_filtered = nrow(cnt_f),
    n_genes_tested = as.integer(n_tested),
    n_replaced = as.integer(n_rep),
    n_replaced_tested = as.integer(n_rep_tested),
    n_total_flips = as.integer(sum(total_flips)),
    n_sig_flips = as.integer(sum(sig_flips)),
    n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
    max_abs_delta_sig = round(max_abs_d_sig, 4),
    max_abs_delta_all = round(max_abs_d_all, 4),
    voom_agree_fixed = as.integer(voom_agree_fix),
    voom_agree_buggy = as.integer(voom_agree_bug),
    wilcox_agree_fixed = as.integer(wilcox_agree_fix),
    wilcox_agree_buggy = as.integer(wilcox_agree_bug),
    published_table_match = list(
      n_overlap_genes = length(ov),
      n_replaced_in_pub = as.integer(n_rep_pub),
      n_sig_flips_in_pub = as.integer(n_sig_flips_pub),
      n_sig_delta_ge_1_in_pub = as.integer(n_sig_d1_pub),
      max_abs_delta_sig_in_pub = round(max_d_sig_pub, 4),
      cor_buggy_vs_pub = round(cor_bug_pub, 6),
      cor_fixed_vs_pub = round(cor_fix_pub, 6),
      cor_mle_vs_pub = round(cor_mle_pub, 6),
      median_abs_diff_buggy_vs_pub = signif(med_abs_bug_pub, 4)
    ),
    top_affected_genes = head(detail_df, 15)
  )
}

log_msg("Loading local GDC STAR counts for CHOL, KIRC, LIHC, MESO, UVM...")
tcga <- load_tcga_counts(c("CHOL", "KIRC", "LIHC", "MESO", "UVM"))

# Model 1: Pooled 5 cancers Mut vs Unaltered (~ subtype + purity + alteration_type)
mut_cohorts <- c("TCGA-CHOL", "TCGA-KIRC", "TCGA-LIHC", "TCGA-MESO", "TCGA-UVM")
m1 <- copy(sa[cohort %in% mut_cohorts & !is.na(log2_bap1) & !is.na(purity) &
              !is.na(alteration_type) & !grepl("NA", subtype) & alteration_type != "copynumber"])
m1 <- copy(m1[(grepl("mutation", alteration_type) & low_expresser == TRUE) | alteration_type == "unaltered"])
m1[, alteration_type := ifelse(alteration_type == "mutation+copynumber", "mutation", alteration_type)]

out_m1 <- audit_model(
  tcga$mat, m1,
  design_formula = ~ subtype + purity + alteration_type,
  contrast_col = "alteration_type", ref_lvl = "unaltered", test_lvl = "mutation",
  coef_name = "alteration_type_mutation_vs_unaltered",
  pub_mle_path = file.path(repo_dir, "results/activity_signature/de_genes_mut_vs_unaltered.txt"),
  pub_shr_path = file.path(repo_dir, "results/activity_signature/de_genes_shrink_mut_vs_unaltered.txt"),
  label = "Model 1: Pooled 5-cancer BAP1 Mut vs Unaltered (~ subtype + purity + alteration_type)",
  gene_sym = tcga$gene_sym
)

# Model 2: TCGA-LIHC Mutant-like vs Wildtype-like (~ subtype + purity + bap1_activity_class)
m2 <- copy(sa[cohort == "TCGA-LIHC" & !is.na(log2_bap1) & !is.na(purity) &
              !is.na(alteration_type) & !grepl("NA", subtype) & !is.na(bap1_activity_class)])
out_m2 <- audit_model(
  tcga$mat, m2,
  design_formula = ~ subtype + purity + bap1_activity_class,
  contrast_col = "bap1_activity_class", ref_lvl = "Wildtype-like", test_lvl = "Mutant-like",
  coef_name = "bap1_activity_class_Mutant.like_vs_Wildtype.like",
  pub_mle_path = file.path(repo_dir, "results/activity_signature/de_results/lihc_de_genes_mut_class_MutlikevsWTlike.txt"),
  pub_shr_path = file.path(repo_dir, "results/activity_signature/de_results/lihc_de_genes_shrink_mut_class_MutlikevsWTlike.txt"),
  label = "Model 2: TCGA-LIHC Mutant-like vs Wildtype-like (~ subtype + purity + bap1_activity_class)",
  gene_sym = tcga$gene_sym
)

summary_out <- list(
  pmcid = "PMC11567159",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  model1_pooled_5cancer = out_m1,
  model2_lihc = out_m2
)
write_json(summary_out, file.path(out_dir, "replay_PMC11567159_summary.json"),
           auto_unbox = TRUE, pretty = TRUE, digits = 6)
log_msg("DONE. Wrote ", file.path(out_dir, "replay_PMC11567159_summary.json"))
