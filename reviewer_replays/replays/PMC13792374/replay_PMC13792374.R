#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13792374)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13792374
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13792374")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13792374", "replay_PMC13792374.json")

cat("=== PMC13792374 Replay (GSE205450 Human PD vs Control Striatum, 150 samples) ===\n")

cts_df <- read.delim(gzfile(file.path(data_dir, "GSE205450_counts.table.txt.gz")), check.names = FALSE, stringsAsFactors = FALSE)
gene_col <- trimws(as.character(cts_df[[1]]))
valid_g <- !is.na(gene_col) & nzchar(gene_col) & gene_col != "NA"
cat("Dropped NA/empty gene_symbol rows:", sum(!valid_g), "\n")
cts_df <- cts_df[valid_g, , drop = FALSE]
gene_col <- gene_col[valid_g]
if (any(duplicated(gene_col))) {
  cat("Duplicate gene symbols:", sum(duplicated(gene_col)), "— summing\n")
  mat <- as.matrix(cts_df[, -1, drop = FALSE])
  storage.mode(mat) <- "integer"
  cts_mat <- rowsum(mat, group = gene_col)
  storage.mode(cts_mat) <- "integer"
} else {
  cts_mat <- as.matrix(cts_df[, -1, drop = FALSE])
  rownames(cts_mat) <- gene_col
  storage.mode(cts_mat) <- "integer"
}
cat("Loaded GSE205450 counts:", nrow(cts_mat), "x", ncol(cts_mat), "\n")

samp_names <- colnames(cts_mat)
condition <- ifelse(grepl("_PD_", samp_names), "PD", ifelse(grepl("_CTRL_", samp_names), "CTRL", NA))
region <- ifelse(grepl("_CAU$", samp_names), "CAU", ifelse(grepl("_PUT$", samp_names), "PUT", NA))
stopifnot(!any(is.na(condition)), !any(is.na(region)))

cd <- data.frame(
  sample = samp_names,
  condition = factor(condition, levels = c("CTRL", "PD")),
  region = factor(region, levels = c("CAU", "PUT")),
  row.names = samp_names,
  stringsAsFactors = FALSE
)
print(table(cd$condition, cd$region))

wilcox_auc_sign <- function(norm_mat, grp_vec, case_lvl, ctrl_lvl, genes) {
  idx_case <- which(grp_vec == case_lvl)
  idx_ctrl <- which(grp_vec == ctrl_lvl)
  n1 <- length(idx_case); n0 <- length(idx_ctrl)
  aucs <- sapply(genes, function(g) {
    x <- norm_mat[g, idx_case]
    y <- norm_mat[g, idx_ctrl]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
  list(auc = aucs, sign = ifelse(aucs > 0.5, 1, ifelse(aucs < 0.5, -1, 0)))
}

run_deseq_audit <- function(label, mat, col_df, design_formula, shrink_types = c("apeglm", "normal")) {
  cat("\n--- Running:", label, "design=", deparse(design_formula), "---\n")
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = col_df, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "condition_PD_vs_CTRL"
  stopifnot(coef_name %in% resultsNames(dds))
  res_u <- results(dds, name = coef_name)

  # Check HOMER3 exact match to published (log2FC = -0.166, P = 0.0579, padj = 0.0876; up=5463, down=5713, NS=6935)
  h_idx <- which(rownames(res_u) == "HOMER3")
  homer3_info <- list()
  if (length(h_idx) == 1) {
    homer3_info$unshrunk <- list(
      lfc = round(res_u$log2FoldChange[h_idx], 4),
      pvalue = signif(res_u$pvalue[h_idx], 4),
      padj = signif(res_u$padj[h_idx], 4),
      replaced = isTRUE(mcols(dds)$replace[h_idx])
    )
    cat(sprintf("  HOMER3 unshrunk: lfc=%.4f, p=%.4g, padj=%.4g\n",
                res_u$log2FoldChange[h_idx], res_u$pvalue[h_idx], res_u$padj[h_idx]))
  }
  n_non_na_padj <- sum(!is.na(res_u$padj))
  n_p05_up <- sum(!is.na(res_u$pvalue) & res_u$pvalue < 0.05 & res_u$log2FoldChange > 0)
  n_p05_dn <- sum(!is.na(res_u$pvalue) & res_u$pvalue < 0.05 & res_u$log2FoldChange < 0)
  n_padj05_up <- sum(!is.na(res_u$padj) & res_u$padj < 0.05 & res_u$log2FoldChange > 0)
  n_padj05_dn <- sum(!is.na(res_u$padj) & res_u$padj < 0.05 & res_u$log2FoldChange < 0)
  cat(sprintf("  Published benchmark: 5463 up, 5713 down, 6935 NS (sum=18111). Here: non-NA padj=%d | p<0.05 up=%d dn=%d NS=%d | padj<0.05 up=%d dn=%d NS=%d\n",
              n_non_na_padj, n_p05_up, n_p05_dn, n_non_na_padj - n_p05_up - n_p05_dn,
              n_padj05_up, n_padj05_dn, n_non_na_padj - n_padj05_up - n_padj05_dn))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  # Orthogonal limma-voom + normalized counts
  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(design_formula, data = col_df)
  v <- voom(dge, des_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, des_mat))
  tt <- topTable(fit, coef = "conditionPD", number = Inf, sort.by = "none")
  norm_mat <- counts(dds, normalized = TRUE)

  replaced_flag <- if (!is.null(mcols(dds)$replace)) mcols(dds)$replace else rep(FALSE, nrow(dds))
  n_tested <- sum(!is.na(res_u$pvalue))
  n_replaced <- sum(replaced_flag, na.rm = TRUE)

  shrink_out <- list()
  for (stype in shrink_types) {
    rb <- lfcShrink(dds, coef = coef_name, type = stype, quiet = TRUE)
    rf <- lfcShrink(dds_rep, coef = coef_name, type = stype, quiet = TRUE)
    if (length(h_idx) == 1) {
      homer3_info[[stype]] <- list(
        buggy_lfc = round(rb$log2FoldChange[h_idx], 4),
        fixed_lfc = round(rf$log2FoldChange[h_idx], 4)
      )
      cat(sprintf("  HOMER3 %s: buggy_lfc=%.4f, fixed_lfc=%.4f\n", stype, rb$log2FoldChange[h_idx], rf$log2FoldChange[h_idx]))
    }

    df <- data.frame(
      gene = rownames(dds),
      baseMean = res_u$baseMean,
      wald_lfc = res_u$log2FoldChange,
      wald_stat = res_u$stat,
      pvalue = res_u$pvalue,
      padj = res_u$padj,
      buggy_lfc = rb$log2FoldChange,
      fixed_lfc = rf$log2FoldChange,
      replaced = replaced_flag,
      voom_lfc = tt[rownames(dds), "logFC"],
      stringsAsFactors = FALSE
    )
    df$abs_delta <- abs(df$fixed_lfc - df$buggy_lfc)
    df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & df$buggy_lfc != 0 & df$fixed_lfc != 0
    df$sig05 <- !is.na(df$padj) & df$padj < 0.05
    df$sig_flip <- df$sig05 & df$flip

    n_total_flips <- sum(df$flip)
    n_sig_flips <- sum(df$sig_flip)
    n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1)
    max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
    max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

    voom_agree_fixed <- NA_integer_; voom_agree_buggy <- NA_integer_; voom_n <- 0L
    wilcox_agree_fixed <- NA_integer_; wilcox_agree_buggy <- NA_integer_; wilcox_n <- 0L
    top_flips <- list()

    if (n_sig_flips > 0) {
      sf <- df[df$sig_flip, , drop = FALSE]
      sf <- sf[order(-sf$abs_delta), , drop = FALSE]
      w <- wilcox_auc_sign(norm_mat, as.character(col_df$condition), "PD", "CTRL", sf$gene)
      sf$wilcox_auc <- w$auc
      sf$wilcox_sign <- w$sign
      voom_n <- nrow(sf)
      voom_agree_fixed <- sum(sign(sf$voom_lfc) == sign(sf$fixed_lfc), na.rm = TRUE)
      voom_agree_buggy <- sum(sign(sf$voom_lfc) == sign(sf$buggy_lfc), na.rm = TRUE)
      wilcox_n <- nrow(sf)
      wilcox_agree_fixed <- sum(sf$wilcox_sign == sign(sf$fixed_lfc), na.rm = TRUE)
      wilcox_agree_buggy <- sum(sf$wilcox_sign == sign(sf$buggy_lfc), na.rm = TRUE)

      for (k in seq_len(min(15, nrow(sf)))) {
        rk <- sf[k, ]
        top_flips[[k]] <- list(
          gene = rk$gene,
          baseMean = round(rk$baseMean, 2),
          wald_lfc = round(rk$wald_lfc, 4),
          wald_stat = round(rk$wald_stat, 4),
          padj = signif(rk$padj, 6),
          buggy_lfc = signif(rk$buggy_lfc, 6),
          fixed_lfc = signif(rk$fixed_lfc, 6),
          abs_delta = signif(rk$abs_delta, 6),
          voom_lfc = round(rk$voom_lfc, 4),
          wilcox_auc = round(rk$wilcox_auc, 4)
        )
      }
    }

    cat(sprintf("  [%s] tested=%d, replaced=%d, total_flips=%d, sig05_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%s/%d, wilcox=%s/%d\n",
                stype, n_tested, n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig,
                as.character(voom_agree_fixed), voom_n, as.character(wilcox_agree_fixed), wilcox_n))

    shrink_out[[stype]] <- list(
      shrinkage_type = stype,
      n_genes_tested = n_tested,
      n_replaced = n_replaced,
      n_total_flips = n_total_flips,
      n_sig_flips = n_sig_flips,
      n_sig_delta_ge_1 = n_sig_delta_ge_1,
      max_abs_delta_sig = round(max_abs_delta_sig, 4),
      max_abs_delta_all = round(max_abs_delta_all, 4),
      voom_agree_fixed = voom_agree_fixed,
      voom_agree_buggy = voom_agree_buggy,
      voom_n = voom_n,
      wilcox_agree_fixed = wilcox_agree_fixed,
      wilcox_agree_buggy = wilcox_agree_buggy,
      wilcox_n = wilcox_n,
      top_sig_flips = top_flips
    )
  }

  list(
    label = label,
    design = deparse(design_formula),
    n_pd = sum(col_df$condition == "PD"),
    n_ctrl = sum(col_df$condition == "CTRL"),
    n_genes_input = nrow(mat),
    n_non_na_padj = n_non_na_padj,
    n_p05_up = n_p05_up,
    n_p05_dn = n_p05_dn,
    n_padj05_up = n_padj05_up,
    n_padj05_dn = n_padj05_dn,
    homer3 = homer3_info,
    shrinkage_results = shrink_out
  )
}

# 1. Primary: all 150 samples (~ condition, no prefilter vs rowSums>=10) matching paper text ("150 RNA-seq samples... control vs PD")
all_runs <- list()
all_runs[["all150_nofilter"]] <- run_deseq_audit("all150_nofilter", cts_mat[rowSums(cts_mat) > 0, ], cd, ~ condition, c("apeglm", "normal"))
all_runs[["all150_rowSums10"]] <- run_deseq_audit("all150_rowSums10", cts_mat[rowSums(cts_mat) >= 10, ], cd, ~ condition, c("apeglm"))
all_runs[["all150_region_plus_cond"]] <- run_deseq_audit("all150_region_plus_cond", cts_mat[rowSums(cts_mat) >= 10, ], cd, ~ region + condition, c("apeglm"))

# 2. Region-stratified sensitivity (CAU 35v40, PUT 35v40)
sel_cau <- cd$region == "CAU"
all_runs[["CAU_only"]] <- run_deseq_audit("CAU_only", cts_mat[rowSums(cts_mat[, sel_cau]) >= 10, sel_cau], cd[sel_cau, ], ~ condition, c("apeglm"))
sel_put <- cd$region == "PUT"
all_runs[["PUT_only"]] <- run_deseq_audit("PUT_only", cts_mat[rowSums(cts_mat[, sel_put]) >= 10, sel_put], cd[sel_put, ], ~ condition, c("apeglm"))

out_obj <- list(
  pmcid = "PMC13792374",
  dataset = "GSE205450 (Human post-mortem PD vs Control striatum, 150 RNA-seq samples)",
  published_benchmark = list(
    homer3_log2FC = -0.166,
    homer3_pvalue = 0.0579,
    homer3_padj = 0.0876,
    up_genes = 5463,
    down_genes = 5713,
    ns_genes = 6935,
    total_sum = 18111
  ),
  runs = all_runs
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, na = "null", digits = 8)
cat("\nWrote JSON:", out_json, "\n")
