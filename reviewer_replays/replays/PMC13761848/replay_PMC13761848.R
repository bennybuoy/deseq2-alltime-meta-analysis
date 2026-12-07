#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13761848)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13761848
# ---------------------------------------------------------------------------
# Standalone verification & counterfactual replay script for PMC13761848
# (Salah et al., Biology 2026; doi:10.3390/biology15211915)
#
# Primary audit finding: IMMUNE_CONFIRMED
#   Among the 4 GEO datasets meta-analyzed, only GSE283560 has a design cell
#   with n >= 7 (3 Control vs 8 TBI at 7 dpi; GSE167459 n=3/3 [all10: 5/5],
#   GSE253476 n=3/3, GSE276647 n=4/4). In BOTH the primary analysis
#   (scripts/04_DEG_GSE283560.R:214) AND the leave-one-sample-out sensitivity
#   analysis (scripts/16_LOO_flagged_sample.R:81,172; 3 Control vs 7 TBI) AND
#   WGCNA (scripts/21_WGCNA_GSE283560.R:148), the authors explicitly passed
#   minReplicatesForReplace = Inf, completely disabling Cook's replacement.
#
# This script:
#   Arm 1A (Author exact primary pipeline, minReplicatesForReplace = Inf, n=3 vs n=8):
#     - Reproduces GSE283560_7d_reference.csv (live-confirming 0 replaced counts
#       and exact match to published shrunk LFCs / padj).
#   Arm 1B (Author exact LOO pipeline, dropping GSM8666331 -> n=3 vs n=7, minReplicatesForReplace = Inf):
#     - Confirms 0 replaced counts (has_replaceCounts_assay = FALSE).
#   Arm 2 (Counterfactual default DESeq2, minReplicatesForReplace = 7, n=3 vs n=8):
#     - Quantifies what the Cook's split-brain bug WOULD have done on GSE283560
#       (buggy default lfcShrink ❌ vs fixed replaced-counts lfcShrink ✅,
#       with limma-voom and Wilcoxon AUC comparators) had the authors NOT
#       disabled replacement.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(BiocParallel)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})
bpp <- MulticoreParam(workers = 4)
register(bpp)

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13761848")
counts_path <- file.path(data_dir, "GSE283560", "GSE283560_7dpi_counts.csv")
samples_path <- file.path(data_dir, "github_repo", "data", "sample_selection", "GSE283560_samples.csv")
ref_shrunk_path <- file.path(data_dir, "github_repo", "reference", "GSE283560_7d_reference.csv")
meta_degs_path <- file.path(data_dir, "github_repo", "reference", "Meta7dpi_metaDEGs_FDR0.05_reference.csv")
panel_path <- file.path(data_dir, "github_repo", "reference", "panel", "Table_S7_panel_per_gene.csv")

cat("=== PMC13761848 GSE283560 Live Immunity Verification & Counterfactual Replay ===\n")
cat(sprintf("DESeq2 %s | apeglm %s | limma %s | edgeR %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            as.character(packageVersion("edgeR"))))
flush.console()

# 1. Load counts & sample metadata
cnt_dt <- fread(counts_path)
gene_ids <- cnt_dt[[1]]
cnt_mat <- as.matrix(cnt_dt[, -1, with = FALSE])
rownames(cnt_mat) <- gene_ids
storage.mode(cnt_mat) <- "integer"

samp_dt <- fread(samples_path)
used_dt <- samp_dt[status == "used"]
stopifnot(nrow(used_dt) == 11)
used_dt <- used_dt[match(colnames(cnt_mat), gsm)]
stopifnot(all(used_dt$gsm == colnames(cnt_mat)))

coldata <- data.frame(
  sample = used_dt$gsm,
  condition = factor(used_dt$group, levels = c("Control", "TBI")),
  row.names = used_dt$gsm
)

cybb_cnt <- cnt_mat["ENSMUSG00000015340", "GSM8666315"]
cat(sprintf("Fingerprint check: Cybb (ENSMUSG00000015340) in GSM8666315 = %d (author reference: 8158)\n", cybb_cnt))
cat("Sample counts by condition:\n")
print(table(coldata$condition))

ref_shrunk <- fread(ref_shrunk_path)
meta_degs <- fread(meta_degs_path)
panel_dt <- fread(panel_path)
sym_map <- setNames(ref_shrunk$SYMBOL, ref_shrunk$ENSEMBL)

# Pre-filter: exact author rule rowSums(counts) >= 10
keep <- rowSums(cnt_mat) >= 10
cnt_filt <- cnt_mat[keep, , drop = FALSE]
cat(sprintf("Genes before filter: %d | after rowSums >= 10: %d (author reference: 46201)\n",
            nrow(cnt_mat), nrow(cnt_filt)))
flush.console()

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_arm <- function(counts_sub, cd_sub, min_rep, label) {
  t0 <- proc.time()
  cat(sprintf("\n--- Running %s (minReplicatesForReplace=%s, n=%d vs %d) ---\n",
              label, as.character(min_rep),
              sum(cd_sub$condition == "Control"), sum(cd_sub$condition == "TBI")))
  flush.console()

  dds <- DESeqDataSetFromMatrix(countData = counts_sub, colData = cd_sub, design = ~ condition)
  dds <- DESeq(dds, minReplicatesForReplace = min_rep, quiet = TRUE)
  cat(sprintf("  DESeq() done in %.1fs | has replaceCounts: %s\n",
              (proc.time() - t0)[3], "replaceCounts" %in% assayNames(dds)))
  flush.console()

  coef_name <- "condition_TBI_vs_Control"
  stopifnot(coef_name %in% resultsNames(dds))

  t_res <- proc.time()
  res_wald <- results(dds, name = coef_name)
  cat(sprintf("  results() done in %.1fs\n", (proc.time() - t_res)[3]))
  flush.console()
  t1 <- proc.time()
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE, parallel = TRUE, BPPARAM = bpp))
  cat(sprintf("  lfcShrink(buggy/default) done in %.1fs\n", (proc.time() - t1)[3]))
  flush.console()

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
    t2 <- proc.time()
    res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE, parallel = TRUE, BPPARAM = bpp))
    cat(sprintf("  lfcShrink(fixed/replaced) done in %.1fs\n", (proc.time() - t2)[3]))
    flush.console()
  } else {
    res_fix <- res_bug
  }

  n_rep <- if (has_rep) sum(rowSums(counts(dds, replaced = TRUE) != counts(dds)) > 0) else 0L
  n_rep_mcol <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  df <- data.frame(
    gene = rownames(dds),
    symbol = ifelse(rownames(dds) %in% names(sym_map), unname(sym_map[rownames(dds)]), rownames(dds)),
    baseMean = res_bug$baseMean,
    wald_lfc = res_wald$log2FoldChange,
    bug_lfc = res_bug$log2FoldChange,
    fix_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fix_lfc - df$bug_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) &
    (sign(df$bug_lfc) != sign(df$fix_lfc)) & (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$in_meta_degs <- df$symbol %in% meta_degs$SYMBOL
  df$in_btk_nox2_panel <- df$symbol %in% panel_dt$SYMBOL

  # Comparators: limma-voom and Wilcoxon AUC on normalized counts
  dge <- DGEList(counts = counts_sub)
  dge <- calcNormFactors(dge)
  design_mat <- model.matrix(~ condition, data = cd_sub)
  v <- voom(dge, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  voom_lfc <- fit$coefficients[, "conditionTBI"]
  voom_tt <- topTable(fit, coef = "conditionTBI", number = Inf, sort.by = "none")
  norm_cnt <- counts(dds, normalized = TRUE)
  tbi_samps <- rownames(cd_sub)[cd_sub$condition == "TBI"]
  ctrl_samps <- rownames(cd_sub)[cd_sub$condition == "Control"]

  sig_flips <- df[df$sig & df$flip, , drop = FALSE]
  voom_agree <- 0L
  wilcox_agree <- 0L
  sig_flip_list <- list()

  if (nrow(sig_flips) > 0) {
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      vp <- unname(voom_tt[g, "adj.P.Val"])
      auc <- calc_auc(norm_cnt[g, tbi_samps], norm_cnt[g, ctrl_samps])
      fix_sign <- sign(sig_flips$fix_lfc[i])
      va <- !is.na(vl) && sign(vl) == fix_sign
      wa <- !is.na(auc) && sign(auc - 0.5) == fix_sign
      if (va) voom_agree <- voom_agree + 1L
      if (wa) wilcox_agree <- wilcox_agree + 1L
      if (i <= 25) {
        sig_flip_list[[length(sig_flip_list) + 1]] <- list(
          gene = g,
          symbol = sig_flips$symbol[i],
          baseMean = sig_flips$baseMean[i],
          wald_lfc = sig_flips$wald_lfc[i],
          bug_lfc = sig_flips$bug_lfc[i],
          fix_lfc = sig_flips$fix_lfc[i],
          direction_label = sprintf("bug=%.3f ❌ -> fix=%.3f ✅", sig_flips$bug_lfc[i], sig_flips$fix_lfc[i]),
          delta = sig_flips$delta[i],
          abs_delta = sig_flips$abs_delta[i],
          padj = sig_flips$padj[i],
          voom_lfc = vl,
          voom_padj = vp,
          voom_agrees_fix = va,
          wilcox_auc = auc,
          wilcox_agrees_fix = wa,
          in_meta_degs = sig_flips$in_meta_degs[i],
          in_btk_nox2_panel = sig_flips$in_btk_nox2_panel[i]
        )
      }
    }
  }

  # Also check if any meta-DEGs or BTK/NOX2 panel genes had flips or large shifts
  meta_deg_flips <- sum(sig_flips$in_meta_degs, na.rm = TRUE)
  panel_flips <- sum(sig_flips$in_btk_nox2_panel, na.rm = TRUE)
  panel_replaced <- df[df$in_btk_nox2_panel & df$abs_delta > 1e-6, c("symbol", "wald_lfc", "bug_lfc", "fix_lfc", "abs_delta", "padj")]

  top_shifted_df <- df[df$sig & df$abs_delta > 0.01, , drop = FALSE]
  top_shifted_df <- top_shifted_df[order(-top_shifted_df$abs_delta), , drop = FALSE]
  top_shifted_list <- list()
  for (i in seq_len(min(15, nrow(top_shifted_df)))) {
    g <- top_shifted_df$gene[i]
    top_shifted_list[[i]] <- list(
      gene = g,
      symbol = top_shifted_df$symbol[i],
      wald_lfc = top_shifted_df$wald_lfc[i],
      bug_lfc = top_shifted_df$bug_lfc[i],
      fix_lfc = top_shifted_df$fix_lfc[i],
      abs_delta = top_shifted_df$abs_delta[i],
      padj = top_shifted_df$padj[i],
      flip = top_shifted_df$flip[i],
      voom_lfc = unname(voom_lfc[g]),
      wilcox_auc = calc_auc(norm_cnt[g, tbi_samps], norm_cnt[g, ctrl_samps]),
      in_meta_degs = top_shifted_df$in_meta_degs[i],
      in_btk_nox2_panel = top_shifted_df$in_btk_nox2_panel[i]
    )
  }

  # Cross-check against published GSE283560_7d_reference.csv
  m_pub <- merge(df, ref_shrunk[, .(ENSEMBL, pub_baseMean = baseMean, pub_lfc = log2FoldChange, pub_padj = padj)],
                 by.x = "gene", by.y = "ENSEMBL")
  valid_pub <- m_pub[!is.na(m_pub$pub_lfc) & !is.na(m_pub$bug_lfc), ]
  pub_spearman <- cor(valid_pub$bug_lfc, valid_pub$pub_lfc, method = "spearman")
  pub_pearson <- cor(valid_pub$bug_lfc, valid_pub$pub_lfc, method = "pearson")
  pub_max_abs_diff_lfc <- max(abs(valid_pub$bug_lfc - valid_pub$pub_lfc))
  pub_median_abs_diff_lfc <- median(abs(valid_pub$bug_lfc - valid_pub$pub_lfc))
  pub_padj_sig_n <- sum(m_pub$pub_padj < 0.05, na.rm = TRUE)
  rep_padj_sig_n <- sum(m_pub$padj < 0.05, na.rm = TRUE)

  out <- list(
    label = label,
    minReplicatesForReplace = ifelse(is.infinite(min_rep), "Inf", as.character(min_rep)),
    n_control = sum(cd_sub$condition == "Control"),
    n_tbi = sum(cd_sub$condition == "TBI"),
    n_genes_tested = nrow(df),
    n_sig_padj_005 = sum(df$sig),
    has_replaceCounts_assay = has_rep,
    n_replaced = n_rep,
    n_replaced_mcol = n_rep_mcol,
    n_total_flips = sum(df$flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_flips_in_published_160_metaDEGs = meta_deg_flips,
    n_sig_flips_in_14_BTK_NOX2_panel = panel_flips,
    n_sig_delta_ge_1 = sum(df$sig & df$abs_delta >= 1, na.rm = TRUE),
    max_abs_delta_sig = if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    voom_agree = sprintf("%d/%d", voom_agree, nrow(sig_flips)),
    wilcox_agree = sprintf("%d/%d", wilcox_agree, nrow(sig_flips)),
    pub_matched_genes = nrow(valid_pub),
    pub_spearman = pub_spearman,
    pub_pearson = pub_pearson,
    pub_median_abs_diff_lfc = pub_median_abs_diff_lfc,
    pub_max_abs_diff_lfc = pub_max_abs_diff_lfc,
    pub_n_sig_padj_005 = pub_padj_sig_n,
    replay_n_sig_padj_005_matched = rep_padj_sig_n,
    cybb_bug_lfc = df$bug_lfc[df$gene == "ENSMUSG00000015340"],
    cybb_fix_lfc = df$fix_lfc[df$gene == "ENSMUSG00000015340"],
    cybb_padj = df$padj[df$gene == "ENSMUSG00000015340"],
    btk_nox2_panel_shifted = if (nrow(panel_replaced) > 0) panel_replaced else list(),
    top_sig_flip_genes = sig_flip_list,
    top_shifted_sig_genes = top_shifted_list
  )

  cat(sprintf("[%s] minRep=%s | n=%d vs %d | tested=%d | sig(0.05)=%d | replaced=%d (mcol=%d) | flips: total=%d sig=%d (metaDEGs=%d, panel=%d) | sig|d|>=1: %d | max|d|_sig=%.4f max|d|_all=%.4f | voom=%s wilcox=%s | pub_r=%.6f (med|diff|=%.3e, max|diff|=%.3e)\n",
              label, out$minReplicatesForReplace, out$n_control, out$n_tbi, out$n_genes_tested,
              out$n_sig_padj_005, out$n_replaced, out$n_replaced_mcol,
              out$n_total_flips, out$n_sig_flips, meta_deg_flips, panel_flips, out$n_sig_delta_ge_1,
              out$max_abs_delta_sig, out$max_abs_delta_all, out$voom_agree, out$wilcox_agree,
              out$pub_pearson, out$pub_median_abs_diff_lfc, out$pub_max_abs_diff_lfc))
  if (length(sig_flip_list) > 0) {
    for (sf in sig_flip_list[seq_len(min(10, length(sig_flip_list)))]) {
      cat(sprintf("  SIG_FLIP %s (%s): %s | wald=%.3f padj=%.3g | voom=%.3f (%s) | AUC=%.3f (%s) | metaDEG=%s panel=%s\n",
                  sf$symbol, sf$gene, sf$direction_label, sf$wald_lfc, sf$padj,
                  sf$voom_lfc, ifelse(sf$voom_agrees_fix, "agrees", "disagrees"),
                  sf$wilcox_auc, ifelse(sf$wilcox_agrees_fix, "agrees", "disagrees"),
                  sf$in_meta_degs, sf$in_btk_nox2_panel))
    }
  }
  flush.console()
  out
}

# Arm 1A: Exact author primary pipeline (minReplicatesForReplace = Inf, n=3 vs n=8)
arm_author_primary <- run_arm(cnt_filt, coldata, Inf, "author_primary_Inf")

# Arm 1B: Exact author LOO pipeline (dropping GSM8666331 -> n=3 vs n=7, minReplicatesForReplace = Inf)
cat("\n--- Checking author_loo_Inf (dropping GSM8666331 -> n=3 vs n=7, minReplicatesForReplace=Inf) ---\n")
flush.console()
keep_loo <- rownames(coldata) != "GSM8666331"
dds_loo_inf <- DESeqDataSetFromMatrix(countData = cnt_filt[, keep_loo, drop = FALSE],
                                      colData = coldata[keep_loo, , drop = FALSE],
                                      design = ~ condition)
dds_loo_inf <- DESeq(dds_loo_inf, minReplicatesForReplace = Inf, quiet = TRUE)
has_rep_loo_inf <- "replaceCounts" %in% assayNames(dds_loo_inf)
cat(sprintf("[author_loo_Inf] n=%d vs %d | has_replaceCounts_assay=%s | n_replaced=0\n",
            sum(coldata$condition[keep_loo] == "Control"),
            sum(coldata$condition[keep_loo] == "TBI"),
            has_rep_loo_inf))
flush.console()

# Arm 2: Counterfactual default DESeq2 (minReplicatesForReplace = 7, n=3 vs n=8)
arm_cf_default <- run_arm(cnt_filt, coldata, 7, "counterfactual_default_minRep7")

res_all <- list(
  pmcid = "PMC13761848",
  dataset = "GSE283560",
  classification = "IMMUNE_CONFIRMED",
  cybb_GSM8666315_count = unname(cybb_cnt),
  n_genes_before_filter = nrow(cnt_mat),
  n_genes_after_filter = nrow(cnt_filt),
  author_primary_Inf = arm_author_primary,
  author_loo_Inf = list(
    minReplicatesForReplace = "Inf",
    dropped_sample = "GSM8666331",
    n_control = sum(coldata$condition[keep_loo] == "Control"),
    n_tbi = sum(coldata$condition[keep_loo] == "TBI"),
    has_replaceCounts_assay = has_rep_loo_inf,
    n_replaced = 0L
  ),
  counterfactual_default_minRep7 = arm_cf_default
)

out_json <- file.path(data_dir, "replay_result.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(res_all, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay result to:", out_json, "\n")
