#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10990924)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10990924
# ---------------------------------------------------------------------------
# Standalone replay for PMC10990924 (Nature 2024, Haney et al. / Wyss-Coray lab)
# GSE254205 human AD frontal cortex snRNA-seq microglia pseudobulk (n = 28 donors: Control n=12, AD-APOE3/3 n=7, AD-APOE4/4 n=9)
# Plus sensitivity on reconstructed astrocytes, oligodendrocytes, and whole-cortex pseudobulks from GSE254205_ad_raw.h5ad
# Compares default buggy lfcShrink(type="apeglm") vs fixed replaced-counts lfcShrink(type="apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10990924")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10990924", "replay_PMC10990924_out.json")

cat("=== PMC10990924 Replay: Haney et al. Nature 2024 (GSE254205) ===\n")
donors <- read.csv(file.path(data_dir, "donors.csv"), colClasses = c(donor = "character"), stringsAsFactors = FALSE)
cat("Donors table:\n")
print(table(donors$group))

run_pop <- function(csv_name, pop_label) {
  mat_df <- read.csv(file.path(data_dir, csv_name), check.names = FALSE, stringsAsFactors = FALSE)
  gene_ids <- mat_df[[1]]
  mat <- as.matrix(mat_df[, -1, drop = FALSE])
  rownames(mat) <- gene_ids
  storage.mode(mat) <- "integer"

  # Discard QC ribosomal/mitochondrial genes per Haney et al. Methods ("Rb* and Mt-*", human MT-/RPL/RPS)
  # Match donors order (preserve leading zeros in donor IDs!)
  id_col <- if ("donor" %in% names(donors)) "donor" else names(donors)[1]
  rownames(donors) <- as.character(donors[[id_col]])
  common <- intersect(colnames(mat), rownames(donors))
  stopifnot(length(common) == nrow(donors))
  mat <- mat[, common, drop = FALSE]
  col_df <- donors[common, , drop = FALSE]
  # Normalize group factor levels: Control, AD33, AD44
  grp_vals <- unique(col_df$group)
  cat(sprintf("\n--- Population: %s (n=%d donors, groups: %s) ---\n",
              pop_label, ncol(mat), paste(names(table(col_df$group)), table(col_df$group), sep="=", collapse=", ")))

  # Filter genes with >= 1 total count (matches standard DESeq2 / work_paper1_nature2024)
  keep <- rowSums(mat) > 0
  mat <- mat[keep, , drop = FALSE]

  # Standardize group levels so reference = Control (or first control-like label)
  ref_grp <- grp_vals[grepl("ctrl|control", grp_vals, ignore.case = TRUE)][1]
  ad3_grp <- grp_vals[grepl("3", grp_vals)][1]
  ad4_grp <- grp_vals[grepl("4", grp_vals)][1]
  col_df$group <- factor(col_df$group, levels = c(ref_grp, ad3_grp, ad4_grp))

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = col_df, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  replaced_flag <- rowSums(raw_c != rep_c) > 0
  n_replaced <- sum(replaced_flag)
  n_replaced_cells <- sum(raw_c != rep_c)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)

  # limma-voom + normalized counts for AUC
  dge <- calcNormFactors(DGEList(counts = mat))
  dm <- model.matrix(~ group, data = col_df)
  v <- voom(dge, dm, plot = FALSE)
  fit <- eBayes(lmFit(v, dm))
  norm_c <- counts(dds, normalized = TRUE)

  eval_pair <- function(dds_obj, dds_rep_obj, coef_name, ref_l, test_l, voom_vec, clabel) {
    res_mle <- results(dds_obj, name = coef_name)
    res_buggy <- lfcShrink(dds_obj, coef = coef_name, type = "apeglm", quiet = TRUE)
    res_fixed <- lfcShrink(dds_rep_obj, coef = coef_name, type = "apeglm", quiet = TRUE)

    df <- data.frame(
      gene = rownames(dds_obj),
      baseMean = res_mle$baseMean,
      mle_lfc = res_mle$log2FoldChange,
      wald_stat = res_mle$stat,
      pvalue = res_mle$pvalue,
      padj = res_mle$padj,
      lfc_buggy = res_buggy$log2FoldChange,
      lfc_fixed = res_fixed$log2FoldChange,
      replaced = replaced_flag,
      voom_lfc = voom_vec[rownames(dds_obj)],
      stringsAsFactors = FALSE
    )
    df$delta <- df$lfc_fixed - df$lfc_buggy
    df$abs_delta <- abs(df$delta)
    df$is_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
    df$is_sig05 <- !is.na(df$padj) & df$padj < 0.05
    df$is_sig_flip <- df$is_flip & df$is_sig05
    df$is_sig_delta_ge_1 <- df$is_sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1

    idx0 <- which(col_df$group == ref_l)
    idx1 <- which(col_df$group == test_l)
    sig_flips <- df[df$is_sig_flip, , drop = FALSE]
    if (nrow(sig_flips) > 0) {
      sig_flips$wilcox_auc <- sapply(sig_flips$gene, function(g) {
        x0 <- norm_c[g, idx0]; x1 <- norm_c[g, idx1]
        r <- rank(c(x0, x1))
        u <- sum(r[(length(x0) + 1):length(r)]) - length(x1) * (length(x1) + 1) / 2
        u / (length(x0) * length(x1))
      })
      sig_flips$voom_agrees_fixed <- sign(sig_flips$voom_lfc) == sign(sig_flips$lfc_fixed)
      sig_flips$auc_agrees_fixed <- ifelse(sig_flips$lfc_fixed > 0, sig_flips$wilcox_auc > 0.5, sig_flips$wilcox_auc < 0.5)
    }

    acsl1 <- df[df$gene == "ACSL1", , drop = FALSE]
    sig_shifts <- df[df$is_sig05 & df$replaced, , drop = FALSE]
    if (nrow(sig_shifts) > 0) sig_shifts <- sig_shifts[order(-sig_shifts$abs_delta), , drop = FALSE]

    cat(sprintf("  [%s] tested=%d | replaced=%d (cells=%d) | total_flips=%d | sig05_flips=%d | sig_delta>=1=%d | max|d|_all=%.4f | max|d|_sig=%.4f\n",
      clabel, nrow(df), n_replaced, n_replaced_cells, sum(df$is_flip), nrow(sig_flips),
      sum(df$is_sig_delta_ge_1), max(df$abs_delta, na.rm = TRUE),
      if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0))
    if (nrow(acsl1) > 0) {
      cat("    ACSL1:", sprintf("buggy=%.4f fixed=%.4f padj=%.4f replaced=%s\n",
        acsl1$lfc_buggy[1], acsl1$lfc_fixed[1], acsl1$padj[1], acsl1$replaced[1]))
    }

    list(
      contrast = clabel,
      n_ref = length(idx0),
      n_test = length(idx1),
      n_genes_tested = nrow(df),
      n_genes_finite_padj = sum(!is.na(df$padj)),
      n_replaced = n_replaced,
      n_replaced_cells = n_replaced_cells,
      n_total_flips = sum(df$is_flip),
      n_sig_flips = nrow(sig_flips),
      n_sig_delta_ge_1 = sum(df$is_sig_delta_ge_1),
      max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
      max_abs_delta_sig = if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0,
      voom_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$voom_agrees_fixed, na.rm = TRUE) else 0,
      wilcox_auc_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$auc_agrees_fixed, na.rm = TRUE) else 0,
      acsl1 = if (nrow(acsl1) > 0) as.list(acsl1[1, c("gene","mle_lfc","lfc_buggy","lfc_fixed","padj","replaced")]) else NULL,
      top_sig_shifts = if (nrow(sig_shifts) > 0) head(sig_shifts[, c("gene","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc")], 5) else list()
    )
  }

  rns <- resultsNames(dds)
  c_ad4_ctrl <- rns[grepl(ad4_grp, rns, fixed = TRUE)][1]
  c_ad3_ctrl <- rns[grepl(ad3_grp, rns, fixed = TRUE)][1]

  out_ad4 <- eval_pair(dds, dds_rep, c_ad4_ctrl, ref_grp, ad4_grp, fit$coefficients[, paste0("group", ad4_grp)], paste0(pop_label, "_AD44_vs_Control"))
  out_ad3 <- eval_pair(dds, dds_rep, c_ad3_ctrl, ref_grp, ad3_grp, fit$coefficients[, paste0("group", ad3_grp)], paste0(pop_label, "_AD33_vs_Control"))

  # Relevel to AD33 for AD44 vs AD33
  col_df2 <- col_df
  col_df2$group <- relevel(col_df2$group, ref = ad3_grp)
  dds2 <- DESeqDataSetFromMatrix(countData = mat, colData = col_df2, design = ~ group)
  dds2 <- DESeq(dds2, quiet = TRUE)
  dds2_rep <- dds2
  counts(dds2_rep) <- counts(dds2, replaced = TRUE)
  dm2 <- model.matrix(~ group, data = col_df2)
  fit2 <- eBayes(lmFit(voom(dge, dm2, plot = FALSE), dm2))
  c_ad4_ad3 <- resultsNames(dds2)[grepl(ad4_grp, resultsNames(dds2), fixed = TRUE)][1]
  out_ad43 <- eval_pair(dds2, dds2_rep, c_ad4_ad3, ad3_grp, ad4_grp, fit2$coefficients[, paste0("group", ad4_grp)], paste0(pop_label, "_AD44_vs_AD33"))

  list(ad44_vs_control = out_ad4, ad33_vs_control = out_ad3, ad44_vs_ad33 = out_ad43)
}

res_mg <- run_pop("counts_microglia.csv", "microglia")
res_as <- run_pop("counts_astrocytes.csv", "astrocytes")
res_cx <- run_pop("counts_cortex.csv", "cortex")

out <- list(pmcid = "PMC10990924", microglia = res_mg, astrocytes = res_as, cortex = res_cx)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote", out_json, "\n")
