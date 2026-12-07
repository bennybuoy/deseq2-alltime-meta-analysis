#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13226937)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13226937
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13226937")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_audit <- function(tsv_path, coldata, design_formula, coef_name, case_mask, ctrl_mask, label,
                      filter_min_count = 0, filter_min_samples = 0) {
  cat("\n====================================================\n")
  cat("Cohort/Contrast:", label, "\n")
  df_in <- read.delim(tsv_path, check.names = FALSE, stringsAsFactors = FALSE)
  # Ensure unique gene names
  gnames <- make.unique(as.character(df_in[[1]]))
  mat <- as.matrix(df_in[, -1])
  rownames(mat) <- gnames
  storage.mode(mat) <- "integer"
  mat <- mat[, rownames(coldata)]

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = design_formula)
  if (filter_min_count > 0 && filter_min_samples > 0) {
    dds <- dds[rowSums(counts(dds) >= filter_min_count) >= filter_min_samples, ]
  }
  dds <- DESeq(dds)
  cat("n_genes:", nrow(dds), "| sum(dds$replaceable):", sum(dds$replaceable), "\n")
  cat("resultsNames:", paste(resultsNames(dds), collapse = ", "), "\n")
  cat("sizeFactors (first 6):", paste(round(sizeFactors(dds)[1:min(6, ncol(dds))], 6), collapse = ", "), "\n")

  replaced_genes <- rownames(dds)[!is.na(mcols(dds)$replace) & mcols(dds)$replace]
  cat("n_replaced:", length(replaced_genes), "\n")

  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))
  res_mle <- results(dds, name = coef_name)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  mm <- model.matrix(design_formula, data = coldata)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  col_idx <- which(colnames(mm) == coef_name)
  if (length(col_idx) == 0) col_idx <- 2
  voom_tt <- topTable(fit, coef = col_idx, number = Inf, sort.by = "none")
  norm_counts <- counts(dds, normalized = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_bug$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    is_replaced = rownames(dds) %in% replaced_genes,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  n_sig_delta_ge_05 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 0.5)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_sig05=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              n_tested, sum(df$sig05), n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    })
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    raw_c <- counts(dds, replaced = FALSE)
    rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
    sub_df$n_samples_replaced <- sapply(sub_df$gene, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
  top_shifts_df <- add_details(head(df[df$sig05 & df$is_replaced, ][order(-df$abs_delta[df$sig05 & df$is_replaced]), ], 15))
  top_all_flips <- add_details(head(df[df$sign_flip, ][order(-df$abs_delta[df$sign_flip]), ], 15))

  if (nrow(sig_flips_df) > 0) {
    cat("--- SIGNIFICANT (padj < 0.05) SIGN FLIPS ---\n")
    print(sig_flips_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed")])
  } else if (nrow(top_shifts_df) > 0) {
    cat("--- TOP SIGNIFICANT REPLACED SHIFTS ---\n")
    print(head(top_shifts_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc")], 8))
  }
  if (nrow(top_all_flips) > 0 && nrow(sig_flips_df) == 0) {
    cat("--- TOP ALL SIGN FLIPS (for GSEA/ranking impact) ---\n")
    print(head(top_all_flips[, c("gene", "buggy_lfc", "fixed_lfc", "pvalue", "padj", "delta_lfc", "voom_lfc", "wilcox_auc")], 8))
  }

  list(
    label = label,
    n_genes_tested = n_tested,
    n_sig05 = sum(df$sig05),
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    n_sig_delta_ge_05 = n_sig_delta_ge_05,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$voom_agrees_fixed) else NA,
    auc_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$auc_agrees_fixed) else NA,
    sig_flips = sig_flips_df,
    top_sig_shifts = top_shifts_df,
    top_all_flips = top_all_flips,
    full_df = df
  )
}

res_list <- list()

# 1. Blastocysts (GSE314398): V1..V8 (Vehicle n=7), H1..H5 (2x let-7f n=5), L1..L10 (let-7f n=8)
b_samples <- c("V1","V2","V3","V5","V6","V7","V8","H1","H2","H3","H4","H5","L1","L2","L3","L5","L6","L7","L9","L10")
b_trt <- factor(c(rep("Vehicle", 7), rep("let7f_2x", 5), rep("let7f", 8)), levels = c("Vehicle", "let7f", "let7f_2x"))
cd_b <- data.frame(sample = b_samples, treatment = b_trt, row.names = b_samples)

res_b_L <- run_audit(
  file.path(data_dir, "GSE314398_BR_normcounts_all_recovered_raw_counts.tsv"),
  cd_b, ~ treatment, "treatment_let7f_vs_Vehicle",
  cd_b$treatment == "let7f", cd_b$treatment == "Vehicle",
  "Blastocyst_let7f_vs_Vehicle_3group"
)
res_list[["Blastocyst_let7f_vs_Vehicle_3group"]] <- res_b_L[names(res_b_L) != "full_df"]

res_b_H <- run_audit(
  file.path(data_dir, "GSE314398_BR_normcounts_all_recovered_raw_counts.tsv"),
  cd_b, ~ treatment, "treatment_let7f_2x_vs_Vehicle",
  cd_b$treatment == "let7f_2x", cd_b$treatment == "Vehicle",
  "Blastocyst_2x_let7f_vs_Vehicle_3group"
)
res_list[["Blastocyst_2x_let7f_vs_Vehicle_3group"]] <- res_b_H[names(res_b_H) != "full_df"]

# Save Blastocyst full results for published Table S1 comparison
write.csv(res_b_L$full_df, file.path(data_dir, "replay_blastocyst_let7f_vs_veh.csv"), row.names = FALSE)
write.csv(res_b_H$full_df, file.path(data_dir, "replay_blastocyst_2x_let7f_vs_veh.csv"), row.names = FALSE)

# 2. E12.5 Fetuses (GSE314467): Vehicle n=9 (4M+5F), let-7f n=5 (2M+3F)
f_df <- read.delim(file.path(data_dir, "GSE314467_FPR2_normcounts_recovered_raw_counts.tsv"), check.names = FALSE, nrows = 2)
f_cols <- colnames(f_df)[-1]
f_trt <- factor(ifelse(grepl("^V", f_cols), "Vehicle", "let7f"), levels = c("Vehicle", "let7f"))
f_sex <- factor(ifelse(grepl("_M$", f_cols), "M", "F"))
cd_f <- data.frame(sample = f_cols, treatment = f_trt, sex = f_sex, row.names = f_cols)
cat("\nFetus sample table:\n"); print(table(cd_f$treatment, cd_f$sex))

res_f <- run_audit(
  file.path(data_dir, "GSE314467_FPR2_normcounts_recovered_raw_counts.tsv"),
  cd_f, ~ treatment, "treatment_let7f_vs_Vehicle",
  cd_f$treatment == "let7f", cd_f$treatment == "Vehicle",
  "Fetus_let7f_vs_Vehicle"
)
res_list[["Fetus_let7f_vs_Vehicle"]] <- res_f[names(res_f) != "full_df"]
write.csv(res_f$full_df, file.path(data_dir, "replay_fetus_let7f_vs_veh.csv"), row.names = FALSE)

# 3. E12.5 Placentas (GSE314710): Vehicle n=9 (5M+4F), let-7f n=9 (3M+6F)
p_df <- read.delim(file.path(data_dir, "GSE314710_FPR3_normcounts_recovered_raw_counts.tsv"), check.names = FALSE, nrows = 2)
p_cols <- colnames(p_df)[-1]
p_trt <- factor(ifelse(grepl("^V", p_cols), "Vehicle", "let7f"), levels = c("Vehicle", "let7f"))
p_sex <- factor(ifelse(grepl("_M$", p_cols), "M", "F"))
cd_p <- data.frame(sample = p_cols, treatment = p_trt, sex = p_sex, row.names = p_cols)
cat("\nPlacenta sample table:\n"); print(table(cd_p$treatment, cd_p$sex))

res_p <- run_audit(
  file.path(data_dir, "GSE314710_FPR3_normcounts_recovered_raw_counts.tsv"),
  cd_p, ~ treatment, "treatment_let7f_vs_Vehicle",
  cd_p$treatment == "let7f", cd_p$treatment == "Vehicle",
  "Placenta_let7f_vs_Vehicle"
)
res_list[["Placenta_let7f_vs_Vehicle"]] <- res_p[names(res_p) != "full_df"]
write.csv(res_p$full_df, file.path(data_dir, "replay_placenta_let7f_vs_veh.csv"), row.names = FALSE)

write_json(list(pmcid = "PMC13226937", contrasts = res_list),
           file.path(data_dir, "replay_PMC13226937_results.json"),
           auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC13226937_results.json\n")
