#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9151702)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9151702
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9151702
# Citation : Doliba NM et al., J Clin Invest (2022) 132(11):e156243
# DOI      : 10.1172/JCI156243
# Title    : alpha Cell dysfunction in islets from nondiabetic, glutamic acid
#            decarboxylase autoantibody-positive individuals
# Accession: CZ CELLxGENE collection 51544e44-293b-4c2b-8c26-560678423380
#            (HPAP human pancreatic islet scRNA-seq, Fasolino et al. 2022 Nat
#             Metab PMC8938904); collapsed to exact donor-level alpha-cell raw
#            UMI pseudobulk counts (9 Control vs 6 GADA+ organ donors, excluding
#            IA-2+/ZnT8+ non-GADA+ double-AAb+ donor HPAP043 per PMC8938904)
# Design   : ~ disease_state (9 Control vs 6 GADA+ AAB; max_cell_n = 9 >= 7)
# Shrinkage: lfcShrink(dds, coef = "disease_state_AAB_vs_Control",
#            type = "apeglm") [explicit in Methods for fgsea gene ranking]
# Fix      : dds_rep <- dds
#            if ("replaceCounts" %in% assayNames(dds_rep))
#              counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("Versions: DESeq2=%s, apeglm=%s, limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("PMC9151702_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9151702"))
out_json <- Sys.getenv("PMC9151702_OUT_JSON",
                       unset = file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9151702", "replay_PMC9151702_out.json"))
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

df <- read.delim(file.path(data_dir, "alpha_pseudobulk_counts.tsv.gz"),
                 check.names = FALSE, stringsAsFactors = FALSE)
meta <- read.delim(file.path(data_dir, "alpha_pseudobulk_meta.tsv"),
                   stringsAsFactors = FALSE)
rownames(meta) <- meta$donor_id
sym <- setNames(df$symbol, df$ensembl_id)
cnt <- as.matrix(df[, meta$donor_id])
rownames(cnt) <- df$ensembl_id
storage.mode(cnt) <- "integer"

# Exact published cohort: 9 Control vs 6 GADA+ AAB donors (exclude HPAP043,
# verified from Fasolino et al. 2022 PMC8938904 as IA-2+ & ZnT8+ non-GADA+)
keep_donors <- meta$donor_id[meta$donor_id != "HPAP043"]
m <- meta[keep_donors, , drop = FALSE]
m$disease_state <- factor(m$disease_state, levels = c("Control", "AAB"))
cm <- cnt[, keep_donors, drop = FALSE]
print(table(m$disease_state))

calc_wilcox_auc <- function(x_num, x_den) {
  n1 <- length(x_num); n0 <- length(x_den)
  r <- rank(c(x_num, x_den))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_filter <- function(csub, label) {
  dds <- DESeqDataSetFromMatrix(countData = csub, colData = m,
                                design = ~ disease_state)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "disease_state_AAB_vs_Control"
  res <- results(dds, name = coef_name)
  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  b <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  f <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Orthogonal comparators on all flips (for fgsea ranking impact check)
  des_mat <- model.matrix(~ disease_state, data = m)
  v <- voom(csub, design = des_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, des_mat))
  voom_lfc <- fit$coefficients[, 2]
  norm_cts <- counts(dds, normalized = TRUE)
  idx_num <- which(m$disease_state == "AAB")
  idx_den <- which(m$disease_state == "Control")

  sig05 <- !is.na(b$padj) & b$padj < 0.05
  p05 <- !is.na(b$pvalue) & b$pvalue < 0.05
  delta_all <- abs(b$log2FoldChange - f$log2FoldChange)
  flips_all <- which(!is.na(b$log2FoldChange) & !is.na(f$log2FoldChange) &
                       sign(b$log2FoldChange) != sign(f$log2FoldChange) &
                       b$log2FoldChange != 0 & f$log2FoldChange != 0)
  flips_sig05 <- intersect(flips_all, which(sig05))
  flips_p05 <- intersect(flips_all, which(p05))

  # Spearman rank correlation on fgsea ranking (all finite apeglm LFCs)
  fin <- is.finite(b$log2FoldChange) & is.finite(f$log2FoldChange)
  spearman_all <- cor(b$log2FoldChange[fin], f$log2FoldChange[fin], method = "spearman")
  rep_idx <- which(mcols(dds)$replace & fin)
  spearman_rep <- if (length(rep_idx) > 2) {
    cor(b$log2FoldChange[rep_idx], f$log2FoldChange[rep_idx], method = "spearman")
  } else NA_real_

  # Top shifted / flipped genes overall (for SHIFT_ONLY provenance)
  voom_all_agree <- 0L; wilcox_all_agree <- 0L
  top_flips <- list()
  if (length(flips_all) > 0) {
    ord <- flips_all[order(-delta_all[flips_all])]
    for (k in seq_along(ord)) {
      g <- ord[k]; gid <- rownames(b)[g]
      vlfc <- unname(voom_lfc[gid])
      auc <- calc_wilcox_auc(norm_cts[gid, idx_num], norm_cts[gid, idx_den])
      fix_s <- sign(f$log2FoldChange[g])
      v_ok <- !is.na(vlfc) && sign(vlfc) == fix_s
      w_ok <- !is.na(auc) && ((fix_s > 0 && auc > 0.5) || (fix_s < 0 && auc < 0.5))
      if (v_ok) voom_all_agree <- voom_all_agree + 1L
      if (w_ok) wilcox_all_agree <- wilcox_all_agree + 1L
      if (k <= 10) {
        top_flips[[length(top_flips) + 1L]] <- list(
          gene = gid,
          symbol = unname(sym[gid]),
          baseMean = round(b$baseMean[g], 2),
          unshrunk_lfc = signif(res$log2FoldChange[g], 6),
          buggy_lfc = signif(b$log2FoldChange[g], 6),
          fixed_lfc = signif(f$log2FoldChange[g], 6),
          abs_delta = signif(delta_all[g], 6),
          pvalue = signif(b$pvalue[g], 6),
          padj = if (is.na(b$padj[g])) NA else signif(b$padj[g], 6),
          voom_lfc = signif(vlfc, 6),
          wilcox_auc = round(auc, 4)
        )
      }
    }
  }

  # Published marker check (PKIB reported 4.9-fold down = log2FC -2.29 in GADA+)
  pkib_id <- names(sym)[sym == "PKIB"][1]
  pkib_info <- list(
    ensembl = pkib_id,
    unshrunk_lfc = round(res[pkib_id, "log2FoldChange"], 4),
    buggy_lfc = round(b[pkib_id, "log2FoldChange"], 4),
    fixed_lfc = round(f[pkib_id, "log2FoldChange"], 4),
    padj = signif(res[pkib_id, "padj"], 4),
    replaced = isTRUE(mcols(dds)[pkib_id, "replace"])
  )

  cat(sprintf("[%s] tested=%d rep=%d padj<.05=%d | flips_all=%d sig05=%d raw_p05=%d | max|d|_sig=%.4f max|d|_all=%.4f d>=1_all=%d | all_flips voom=%d/%d wilcox=%d/%d | spearman_rep=%.4f\n",
              label, sum(!is.na(res$padj)), n_rep, sum(sig05),
              length(flips_all), length(flips_sig05), length(flips_p05),
              if (any(sig05)) max(delta_all[sig05], na.rm = TRUE) else 0,
              max(delta_all, na.rm = TRUE),
              sum(delta_all >= 1, na.rm = TRUE),
              voom_all_agree, length(flips_all), wilcox_all_agree, length(flips_all),
              spearman_rep))

  list(
    filter = label,
    n_samples = ncol(csub),
    n_control = length(idx_den),
    n_gada_aab = length(idx_num),
    n_genes_tested = sum(!is.na(res$padj)),
    n_padj_lt_05 = sum(sig05),
    n_replaced = n_rep,
    n_total_flips = length(flips_all),
    n_sig_flips = length(flips_sig05),
    n_raw_p05_flips = length(flips_p05),
    n_sig_delta_ge_1 = sum(sig05 & delta_all >= 1, na.rm = TRUE),
    n_all_delta_ge_1 = sum(delta_all >= 1, na.rm = TRUE),
    max_abs_delta_sig = round(if (any(sig05)) max(delta_all[sig05], na.rm = TRUE) else 0, 4),
    max_abs_delta_all = round(max(delta_all, na.rm = TRUE), 4),
    voom_fixed = 0L,
    voom_total = 0L,
    wilcox_fixed = 0L,
    wilcox_total = 0L,
    all_flips_voom_fixed = voom_all_agree,
    all_flips_wilcox_fixed = wilcox_all_agree,
    spearman_all_lfc = round(spearman_all, 6),
    spearman_replaced_lfc = round(spearman_rep, 4),
    pkib_check = pkib_info,
    top_all_flips = top_flips
  )
}

results <- list(
  pmcid = "PMC9151702",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  raw_gt0 = run_filter(cm[rowSums(cm) > 0, , drop = FALSE], "raw_gt0"),
  rowSums_ge10 = run_filter(cm[rowSums(cm) >= 10, , drop = FALSE], "rowSums_ge10")
)

write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
