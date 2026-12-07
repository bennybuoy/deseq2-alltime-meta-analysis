#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9849269)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9849269
# ---------------------------------------------------------------------------
# Standalone replay for PMC9849269 (Lu et al., Commun Biol 2023, DOI: 10.1038/s42003-022-04362-0)
# Datasets: 4 Smart-seq2 MII oocyte cohorts from author GitHub repo raw_counts/Oocyte/*_filter.h5ad
#   (losslessly inverted from log1p(1e4 * c / (total_counts - total_counts_mt)) to exact integer counts,
#    verified with 0.00 max difference against h5ad var/total_counts across 100% of genes in all 4 models):
#   - 17NF: 16 17NF vs 16 17NFCtl (15,233 genes)
#   - HFHS: 15 HV vs 8 HVCtl (14,318 genes)
#   - PNA:  10 PNA vs 8 PNACtl (16,455 genes)
#   - PP:   68 DHT vs 56 ctl (14,547 genes)
# Note: All bulk tissues (Fat, Hypothalamus, Ovary) have n = 2-4 per group (max_cell_n = 4 < 7).
# Methods: DESeq2 v1.34.0 + apeglm shrinkage (p < 0.05 & |LFC| > 0.5); repo Differential gene analysis.R
#   also filters rowSums(counts) >= 5.
# Compares buggy lfcShrink(dds, coef=..., type="apeglm") vs fixed lfcShrink(dds_rep, coef=..., type="apeglm")
#   with counts(dds_rep) <- counts(dds, replaced = TRUE), validated against limma-voom, Wilcoxon AUC,
#   and published Table S11/S13 MII oocyte marker directions.

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9849269", "oocyte_tsv")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9849269", "replay_summary.json")

models <- list(
  list(name = "PP",   ref = "ctl",     trt = "DHT"),
  list(name = "17NF", ref = "17NFCtl", trt = "17NF"),
  list(name = "HFHS", ref = "HVCtl",   trt = "HV"),
  list(name = "PNA",  ref = "PNACtl",  trt = "PNA")
)

wilcox_auc_dir <- function(norm_m, g1_idx, g2_idx, g_vec) {
  sapply(g_vec, function(g) {
    x <- norm_m[g, g1_idx]
    y <- norm_m[g, g2_idx]
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    auc <- u / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  })
}

run_model <- function(m) {
  cat("\n=== Running PMC9849269 Oocyte model:", m$name, "(", m$trt, "vs", m$ref, ") ===\n")
  raw_df <- read.delim(file.path(data_dir, paste0(m$name, "_counts.tsv")), check.names = FALSE, stringsAsFactors = FALSE)
  meta   <- read.delim(file.path(data_dir, paste0(m$name, "_meta.tsv")), stringsAsFactors = FALSE)
  genes  <- raw_df[[1]]
  mat    <- as.matrix(raw_df[, -1, drop = FALSE])
  rownames(mat) <- genes
  storage.mode(mat) <- "integer"
  # Ensure unique sample names (in case duplicates)
  colnames(mat) <- make.unique(colnames(mat))
  rownames(meta) <- colnames(mat)
  meta$group <- factor(meta$group, levels = c(m$ref, m$trt))

  # Filter rowSums >= 5 as in author Differential gene analysis.R
  keep <- rowSums(mat) >= 5
  mat <- mat[keep, , drop = FALSE]
  cat("  Genes (rowSums>=5):", nrow(mat), "| Cells:", paste(names(table(meta$group)), table(meta$group), sep="=", collapse=", "), "\n")

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ group)
  # Smart-seq2 oocytes can have many zeros; use standard poscounts fallback only if default median-of-ratios fails
  dds <- tryCatch(
    DESeq(dds, quiet = TRUE),
    error = function(e) {
      cat("  Default sfType failed (", conditionMessage(e), "), using sfType='poscounts'\n")
      DESeq(dds, sfType = "poscounts", quiet = TRUE)
    }
  )
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  coef_name <- paste0("group_", m$trt, "_vs_", m$ref)
  res_u <- results(dds, name = coef_name)
  res_b <- lfcShrink(dds, coef = coef_name, res = res_u, type = "apeglm", quiet = TRUE)
  res_f <- lfcShrink(dds_rep, coef = coef_name, res = res_u, type = "apeglm", quiet = TRUE)

  rep_flag <- if (!is.null(mcols(dds)$replace)) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))
  names(rep_flag) <- rownames(dds)

  df <- data.frame(
    gene = rownames(res_u),
    baseMean = res_u$baseMean,
    lfc_unshrunk = res_u$log2FoldChange,
    lfc_buggy = res_b$log2FoldChange,
    lfc_fixed = res_f$log2FoldChange,
    pvalue = res_u$pvalue,
    padj = res_u$padj,
    replaced = rep_flag[rownames(res_u)],
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_fixed - df$lfc_buggy
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) & (sign(df$lfc_buggy) != sign(df$lfc_fixed)) & (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig_padj <- !is.na(df$padj) & df$padj < 0.05
  df$sig_pval <- !is.na(df$pvalue) & df$pvalue < 0.05
  df$sig_flip <- df$sig_padj & df$flip
  df$pval_flip <- df$sig_pval & df$flip

  # limma-voom
  design_mat <- model.matrix(~ group, data = meta)
  dge <- calcNormFactors(DGEList(counts = mat))
  v <- voom(dge, design_mat, plot = FALSE)
  vfit <- eBayes(lmFit(v, design_mat))
  vcoef_name <- colnames(design_mat)[2]
  norm_mat <- counts(dds, normalized = TRUE)

  sig_flips <- df[df$sig_flip, , drop = FALSE]
  sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]

  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_list <- list()

  if (nrow(sig_flips) > 0) {
    v_lfc <- vfit$coefficients[sig_flips$gene, vcoef_name]
    v_dir <- sign(v_lfc)
    voom_total <- sum(v_dir != 0 & !is.na(v_dir))
    voom_fixed <- sum(v_dir == sign(sig_flips$lfc_fixed) & v_dir != 0, na.rm = TRUE)

    g1_idx <- which(meta$group == m$trt)
    g2_idx <- which(meta$group == m$ref)
    w_dir <- wilcox_auc_dir(norm_mat, g1_idx, g2_idx, sig_flips$gene)
    wilcox_total <- sum(w_dir != 0)
    wilcox_fixed <- sum(w_dir == sign(sig_flips$lfc_fixed) & w_dir != 0)

    sig_flips$voom_lfc <- as.numeric(v_lfc)
    sig_flips$wilcox_dir <- as.integer(w_dir)
    for (k in seq_len(min(nrow(sig_flips), 15))) {
      r <- sig_flips[k, ]
      top_list[[k]] <- list(
        gene = r$gene,
        lfc_unshrunk = round(r$lfc_unshrunk, 4),
        lfc_buggy = round(r$lfc_buggy, 4),
        lfc_fixed = round(r$lfc_fixed, 4),
        delta = round(r$delta, 4),
        padj = signif(r$padj, 4),
        pvalue = signif(r$pvalue, 4),
        voom_lfc = round(r$voom_lfc, 4),
        wilcox_dir = r$wilcox_dir
      )
    }
  }

  # Also check paper's nominal p < 0.05 & |LFC| > 0.5 criterion
  n_paper_deg_bug <- sum(df$sig_pval & abs(df$lfc_buggy) > 0.5, na.rm = TRUE)
  n_paper_deg_fix <- sum(df$sig_pval & abs(df$lfc_fixed) > 0.5, na.rm = TRUE)
  n_paper_deg_unsh <- sum(df$sig_pval & abs(df$lfc_unshrunk) > 0.5, na.rm = TRUE)
  n_paper_flips <- sum(df$sig_pval & df$flip & (abs(df$lfc_buggy) > 0.5 | abs(df$lfc_fixed) > 0.5), na.rm = TRUE)

  max_abs_delta_sig <- if (sum(df$sig_padj) > 0) max(df$abs_delta[df$sig_padj], na.rm = TRUE) else 0
  cat(sprintf("  tested=%5d, repl=%4d, padj<0.05=%4d, tot_flips=%3d, sig_flips(padj)=%3d, pval_flips(p<.05)=%3d, paper_flips(|LFC|>.5,p<.05)=%3d, sig_|d|>=1=%3d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
      sum(!is.na(df$padj)), sum(df$replaced, na.rm = TRUE), sum(df$sig_padj), sum(df$flip),
      nrow(sig_flips), sum(df$pval_flip), n_paper_flips,
      sum(df$sig_padj & !is.na(df$abs_delta) & df$abs_delta >= 1.0),
      max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  cat(sprintf("  Paper DEG counts (p<0.05 & |LFC|>0.5): unshrunk=%d, buggy_apeglm=%d, fixed_apeglm=%d\n",
      n_paper_deg_unsh, n_paper_deg_bug, n_paper_deg_fix))

  # Cross-check published 10 cross-model shared MII oocyte DEGs (Results Fig 4a) + Hsd3b1 (Table S12)
  # to prove whether published DEGs used unshrunk results() vs apeglm-shrunk lfcShrink()
  shared10 <- c("Obox5", "Tcl1b1", "Mki67", "Rapgef5", "Mphosph6", "Afap1l2", "Gmnn", "Mfap1b", "Gadd45gip1", "Ints9", "Hsd3b1")
  sh_mk <- intersect(shared10, df$gene)
  if (length(sh_mk) > 0) {
    sub_sh <- df[df$gene %in% sh_mk, c("gene", "lfc_unshrunk", "lfc_buggy", "lfc_fixed", "pvalue", "padj")]
    cat(sprintf("  Published Fig 4a 10-shared + Hsd3b1 parity (p<0.05: %d/%d; unshrunk p<.05&|LFC|>.5: %d/%d; apeglm p<.05&|LFC|>.5: %d/%d):\n",
        sum(sub_sh$pvalue < 0.05, na.rm = TRUE), nrow(sub_sh),
        sum(sub_sh$pvalue < 0.05 & abs(sub_sh$lfc_unshrunk) > 0.5, na.rm = TRUE), nrow(sub_sh),
        sum(sub_sh$pvalue < 0.05 & abs(sub_sh$lfc_buggy) > 0.5, na.rm = TRUE), nrow(sub_sh)))
    print(sub_sh, row.names = FALSE)
  }

  # Cross-check published Table S11/S13 MII oocyte marker genes
  marker_map <- list(
    PNA  = c("Atp2a3", "Ccl21a", "Rpl3l", "Wfdc1", "Cyp11a1", "Fabp3", "Fam221a", "Scd4"),
    HFHS = c("Ccl5", "Hspb1", "Ms4a6b", "Rpl5-ps1", "Cyp1b1", "Fam222b", "Scd3"),
    PP   = c("Chchd2-ps", "Tcim", "Cyp2c29", "Fam220a", "Atp1a3"),
    `17NF` = c("C1qb", "Elovl5", "Cfd", "Fabp5", "Fam214b", "Scd2")
  )
  mk <- intersect(marker_map[[m$name]], df$gene)
  if (length(mk) > 0) {
    cat("  Published Table S11/S13 markers:\n")
    sub_mk <- df[df$gene %in% mk, c("gene", "lfc_unshrunk", "lfc_buggy", "lfc_fixed", "pvalue", "padj", "replaced")]
    print(sub_mk, row.names = FALSE)
  }

  if (length(top_list) > 0) {
    for (fl in head(top_list, 10)) {
      cat(sprintf("    FLIP %-16s unsh=%+.3f bug=%+.3f fix=%+.3f d=%+.3f padj=%.2e voom=%+.3f wilcox=%+d\n",
          fl$gene, fl$lfc_unshrunk, fl$lfc_buggy, fl$lfc_fixed, fl$delta, fl$padj, fl$voom_lfc, fl$wilcox_dir))
    }
  }

  list(
    model = m$name,
    contrast = paste0(m$trt, "_vs_", m$ref),
    coef = coef_name,
    n_g1 = sum(meta$group == m$trt),
    n_g2 = sum(meta$group == m$ref),
    n_genes_tested = sum(!is.na(df$padj)),
    n_replaced = sum(df$replaced, na.rm = TRUE),
    n_sig_padj = sum(df$sig_padj),
    n_total_flips = sum(df$flip),
    n_sig_flips = nrow(sig_flips),
    n_pval_flips = sum(df$pval_flip),
    n_paper_deg_unsh = n_paper_deg_unsh,
    n_paper_deg_bug = n_paper_deg_bug,
    n_paper_deg_fix = n_paper_deg_fix,
    n_paper_flips = n_paper_flips,
    n_sig_delta_ge_1 = as.integer(sum(df$sig_padj & !is.na(df$abs_delta) & df$abs_delta >= 1.0)),
    max_abs_delta_sig = round(max_abs_delta_sig, 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_list
  )
}

res_models <- lapply(models, run_model)
names(res_models) <- sapply(models, function(m) m$name)

out <- list(
  pmcid = "PMC9849269",
  models = res_models
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_json, "\n")
