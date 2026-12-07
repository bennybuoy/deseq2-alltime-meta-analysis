#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9019032)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9019032
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's Replacement / lfcShrink(apeglm) Split-Brain Replay
# ==============================================================================
# PMCID:        PMC9019032
# PMID:         35440614
# DOI:          10.1038/s41467-022-29588-8
# Journal:      Nature Communications (2022-04-19)
# Title:        Generation of human islet cell type-specific identity genesets
# Accession:    GEO GSE117454 (Furuyama et al. adult alpha-cell interconversion
#               bulk RNA-seq; GSE117454_RNA_seq_matrix.txt.gz, raw integer counts)
# Published:    DESeq2 v1.24.0 + lfcShrink(..., type = "apeglm" v1.6.0)
#               Pairwise contrasts stated in Methods:
#                 (1) alphaPM (n=7) vs sorted_beta (n=5)   [PRIMARY]
#                 (2) alphaPM (n=7) vs sorted_alpha (n=5)
#                 (3) alphaGFP (n=7) vs sorted_alpha (n=5)
#               Sensitivity check (including 1-week singlet libraries):
#                 (4) alphaPM+singlets (n=9) vs sorted_alpha (n=5)
# Design:       ~ condition (pairwise two-group negative binomial GLM, matching
#               Methods: "differential expression between samples of different
#               populations (sorted alpha vs. alphaGFP, sorted alpha vs. alphaPM
#               and alphaPM vs. sorted beta) was calculated in a pairwise manner")
# Replay env:   compute-host (<DATA_DIR>)
#               R 4.4.3, DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

cat(sprintf(
  "Environment: R %s | DESeq2 %s | apeglm %s | limma %s | edgeR %s\n",
  R.version.string,
  as.character(packageVersion("DESeq2")),
  as.character(packageVersion("apeglm")),
  as.character(packageVersion("limma")),
  as.character(packageVersion("edgeR"))
))

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9019032")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
gz_path <- file.path(data_dir, "GSE117454_RNA_seq_matrix.txt.gz")
if (!file.exists(gz_path)) {
  download.file(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE117nnn/GSE117454/suppl/GSE117454_RNA_seq_matrix.txt.gz",
    destfile = gz_path,
    mode = "wb",
    quiet = TRUE
  )
}

mat <- read.delim(gz_path, row.names = 1, check.names = FALSE)
stopifnot(all(mat == floor(as.matrix(mat))))
cat(sprintf("Loaded GSE117454_RNA_seq_matrix.txt.gz: %d genes x %d samples (integer=TRUE)\n", nrow(mat), ncol(mat)))

# Exact GEO GSM sample mapping (verified via GEO SOFT GSE117454):
# - sorted_alpha (n=5): 1_S1..5_S5 (GSM3295672..GSM3295678, cultured=none, transduction=none)
# - alphaGFP     (n=7): 6_S6..11_S11, a_1 (GSM3295679..GSM3295687 + GSM3295715, 1wk GFP pseudoislets)
# - alphaPM      (n=7): 12_S12..16_S16, a_2, a_3 (GSM3295689..GSM3295694 + GSM3295717..GSM3295718, 1wk PM pseudoislets)
# - sorted_beta  (n=5): 20_S20..24_S24 (GSM3295696..GSM3295702, cultured=none, transduction=none)
# - singlets (sensitivity): a_5 (alphaGFP singlets_A), a_6, a_7 (alphaPM singlets_A/B)
s_alpha <- paste0(1:5, "_S", 1:5)
a_gfp7  <- c(paste0(6:11, "_S", 6:11), "a_1")
a_pm7   <- c(paste0(12:16, "_S", 12:16), "a_2", "a_3")
s_beta  <- paste0(20:24, "_S", 20:24)
a_pm9   <- c(a_pm7, "a_6", "a_7")

calc_wilcox_auc <- function(norm_mat, idx_num, idx_den) {
  # AUC > 0.5 means numerator > denominator (agrees with positive LFC)
  n1 <- length(idx_num)
  n2 <- length(idx_den)
  apply(norm_mat, 1, function(v) {
    x <- v[idx_num]
    y <- v[idx_den]
    r <- rank(c(x, y))
    u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
    u / (n1 * n2)
  })
}

run_pairwise <- function(label, ref_cols, num_cols, ref_name, num_name) {
  cols <- c(ref_cols, num_cols)
  sub <- round(as.matrix(mat[, cols, drop = FALSE]))
  storage.mode(sub) <- "integer"
  sub <- sub[rowSums(sub) > 0, , drop = FALSE]

  cd <- data.frame(
    condition = factor(
      c(rep(ref_name, length(ref_cols)), rep(num_name, length(num_cols))),
      levels = c(ref_name, num_name)
    ),
    row.names = cols
  )

  # 1. Buggy default DESeq2 + lfcShrink(apeglm)
  dds <- DESeqDataSetFromMatrix(countData = sub, colData = cd, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2]
  res_unshrunk <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # 2. Fixed replacement-consistent DESeq2 + lfcShrink(apeglm)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # 3. Orthogonal comparator 1: limma-voom on raw counts
  dge <- DGEList(counts = sub)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ condition, data = cd)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- tt[rownames(sub), "logFC"]

  # 4. Orthogonal comparator 2: Wilcoxon AUC on counts(dds, normalized = TRUE)
  norm_cts <- counts(dds, normalized = TRUE)
  idx_ref <- seq_along(ref_cols)
  idx_num <- length(ref_cols) + seq_along(num_cols)

  replaced_flag <- isTRUE_vec <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  bug_lfc <- res_bug$log2FoldChange
  fix_lfc <- res_fix$log2FoldChange
  un_lfc  <- res_unshrunk$log2FoldChange
  padj    <- res_bug$padj
  delta   <- abs(bug_lfc - fix_lfc)

  ok <- !is.na(bug_lfc) & !is.na(fix_lfc)
  sig <- ok & !is.na(padj) & padj < 0.05
  flips_all <- which(ok & sign(bug_lfc) != sign(fix_lfc) & bug_lfc != 0 & fix_lfc != 0)
  flips_sig <- intersect(flips_all, which(sig))

  # Evaluate Wilcoxon AUC on flipped significant genes (and all flips)
  voom_fixed <- 0L
  voom_total <- length(flips_sig)
  wilcox_fixed <- 0L
  wilcox_total <- length(flips_sig)

  top_flips <- list()
  if (length(flips_sig) > 0) {
    aucs <- calc_wilcox_auc(norm_cts[flips_sig, , drop = FALSE], idx_num, idx_ref)
    ord <- order(-delta[flips_sig])
    for (k in seq_along(ord)) {
      pos <- ord[k]
      g <- flips_sig[pos]
      gname <- rownames(sub)[g]
      v_lfc <- unname(voom_lfc[g])
      w_auc <- unname(aucs[pos])
      v_agrees_fix <- (!is.na(v_lfc) && sign(v_lfc) == sign(fix_lfc[g]))
      w_agrees_fix <- (!is.na(w_auc) && ((fix_lfc[g] > 0 && w_auc > 0.5) || (fix_lfc[g] < 0 && w_auc < 0.5)))
      if (v_agrees_fix) voom_fixed <- voom_fixed + 1L
      if (w_agrees_fix) wilcox_fixed <- wilcox_fixed + 1L

      if (k <= 10) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gname,
          padj = unname(padj[g]),
          baseMean = unname(res_bug$baseMean[g]),
          buggy_apeglm_lfc = round(unname(bug_lfc[g]), 6),
          fixed_apeglm_lfc = round(unname(fix_lfc[g]), 6),
          unshrunk_lfc = round(unname(un_lfc[g]), 6),
          abs_delta = round(unname(delta[g]), 6),
          voom_lfc = round(v_lfc, 4),
          voom_agrees_fixed = v_agrees_fix,
          wilcox_auc = round(w_auc, 4),
          wilcox_agrees_fixed = w_agrees_fix,
          raw_ref_counts = as.integer(sub[g, idx_ref]),
          raw_num_counts = as.integer(sub[g, idx_num]),
          replaced_num_counts = round(as.numeric(counts(dds, replaced = TRUE)[g, idx_num]), 1)
        )
      }
    }
  }

  # Also capture largest |delta| significant shifts even if not sign-flipped
  sig_idx <- which(sig & replaced_flag)
  top_shifts <- list()
  if (length(sig_idx) > 0) {
    ord_s <- sig_idx[order(-delta[sig_idx])]
    for (g in head(ord_s, 5)) {
      top_shifts[[length(top_shifts) + 1]] <- list(
        gene = rownames(sub)[g],
        padj = unname(padj[g]),
        buggy_apeglm_lfc = round(unname(bug_lfc[g]), 6),
        fixed_apeglm_lfc = round(unname(fix_lfc[g]), 6),
        abs_delta = round(unname(delta[g]), 6),
        voom_lfc = round(unname(voom_lfc[g]), 4)
      )
    }
  }

  out <- list(
    contrast = label,
    coef = coef_name,
    n_ref = length(ref_cols),
    n_num = length(num_cols),
    ref_samples = ref_cols,
    num_samples = num_cols,
    n_genes_tested = nrow(sub),
    n_sig05 = sum(sig),
    n_replaced = sum(replaced_flag),
    n_replaced_sig05 = sum(replaced_flag & sig),
    n_total_flips = length(flips_all),
    n_sig_flips = length(flips_sig),
    n_sig_delta_ge_1 = sum(sig & delta >= 1, na.rm = TRUE),
    max_abs_delta_sig = if (any(sig)) round(max(delta[sig], na.rm = TRUE), 6) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts
  )

  cat(sprintf(
    "\n[%s] %s (%d vs %d) | tested=%d | replaced=%d (sig05=%d) | flips_all=%d | flips_sig05=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
    label, coef_name, length(num_cols), length(ref_cols), out$n_genes_tested,
    out$n_replaced, out$n_replaced_sig05, out$n_total_flips, out$n_sig_flips,
    out$n_sig_delta_ge_1, out$max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total
  ))
  for (fl in top_flips) {
    cat(sprintf(
      "  FLIP %-10s padj=%.2e | bug=%+.4f -> fix=%+.4f (|d|=%.4f) | unshr=%+.4f | voom=%+.4f (%s) | AUC=%.3f (%s)\n",
      fl$gene, fl$padj, fl$buggy_apeglm_lfc, fl$fixed_apeglm_lfc, fl$abs_delta,
      fl$unshrunk_lfc, fl$voom_lfc, ifelse(fl$voom_agrees_fixed, "FIX", "BUG"),
      fl$wilcox_auc, ifelse(fl$wilcox_agrees_fixed, "FIX", "BUG")
    ))
  }
  out
}

res_all <- list(
  alphaPM7_vs_sortedBeta5 = run_pairwise("alphaPM (n=7) vs sorted_beta (n=5)", s_beta, a_pm7, "sorted_beta", "alphaPM"),
  alphaPM7_vs_sortedAlpha5 = run_pairwise("alphaPM (n=7) vs sorted_alpha (n=5)", s_alpha, a_pm7, "sorted_alpha", "alphaPM"),
  alphaGFP7_vs_sortedAlpha5 = run_pairwise("alphaGFP (n=7) vs sorted_alpha (n=5)", s_alpha, a_gfp7, "sorted_alpha", "alphaGFP"),
  sensitivity_alphaPM9_vs_sortedAlpha5 = run_pairwise("Sensitivity: alphaPM+singlets (n=9) vs sorted_alpha (n=5)", s_alpha, a_pm9, "sorted_alpha", "alphaPM")
)

out_json <- file.path(data_dir, "replay_PMC9019032_out.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(res_all, out_json, pretty = TRUE, auto_unbox = TRUE)
cat(sprintf("\nWrote %s\n", out_json))
