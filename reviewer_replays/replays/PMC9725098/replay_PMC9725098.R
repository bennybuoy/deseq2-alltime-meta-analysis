#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9725098)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9725098
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 lfcShrink() Cook's-Replacement Split-Brain Bug Audit — Standalone Replay
# Paper:    PMC9725098 (DOI: 10.3389/fgene.2022.988820)
# Journal:  Frontiers in Genetics (2022-11-22)
# Title:    Profiling of Long Non-Coding RNAs in the Ovine Immune System
# Data:     Zenodo 10.5281/zenodo.6802781 -> 7324443
#           (rawcounts.csv, Supplementary_table_1_samples.xlsx,
#            Supplementary_table_4_DE_results.xlsx)
# Code:     github.com/bilbaom/immune-lncrnas-sheep/diff_expr.R
# Cohort:   422 ovine immune RNA-seq samples across 15 BioProjects;
#           (1) Blood + Immune cells (N=294; ~ Tiss_BP + Status)
#           (2) Lymph nodes (N=96; ~ Tiss_BP + Status)
# Shrink:   DESeq2::lfcShrink(dds, coef="Status_Treatment_vs_Control", type="apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(data.table)
  library(jsonlite)
})

cat(sprintf("DESeq2=%s apeglm=%s limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9725098"))

# Load sample metadata & published DE results
colData <- as.data.frame(read_excel(file.path(data_dir, "Supplementary_table_1_samples.xlsx"), sheet = "Samples"))
rownames(colData) <- colData$Experiment
pub_blood <- as.data.frame(read_excel(file.path(data_dir, "Supplementary_table_4_DE_results.xlsx"), sheet = "Blood_DE"))
pub_lymph <- as.data.frame(read_excel(file.path(data_dir, "Supplementary_table_4_DE_results.xlsx"), sheet = "Lymph_DE"))
colnames(pub_blood)[1] <- "gene"
colnames(pub_lymph)[1] <- "gene"
rownames(pub_blood) <- pub_blood$gene
rownames(pub_lymph) <- pub_lymph$gene

# Fast load of 235MB rawcounts.csv
dt <- fread(file.path(data_dir, "rawcounts.csv"), data.table = FALSE)
genes <- gsub(" .*", "", dt[[1]])
mat <- as.matrix(dt[, -1, drop = FALSE])
rownames(mat) <- genes
rm(dt); gc()

# Keep only Ensembl (ENSOARG*) and novel lncRNA (MSTRG*) genes matching published DE tables
keep_prefix <- grepl("^(ENSOARG|MSTRG)", rownames(mat))
mat <- mat[keep_prefix, , drop = FALSE]
cat(sprintf("Loaded rawcounts matrix: %d genes x %d samples\n", nrow(mat), ncol(mat)))

run_dataset <- function(sub_col, label, pub_df) {
  sub_col <- sub_col[rownames(sub_col) %in% colnames(mat), , drop = FALSE]
  sub_col$Tiss_BP <- factor(paste(sub_col$Tissue2, sub_col$BioProject))
  sub_col$Status <- factor(sub_col$Status, levels = c("Control", "Treatment"))

  sub_cts <- mat[, rownames(sub_col), drop = FALSE]
  # Exact filter from author's diff_expr.R line 84:
  # counts_filtered_b <- counts_b[rowSums(counts_b > 1) > (length(counts_b) / 2), ]
  keep_g <- rowSums(sub_cts > 1) > (ncol(sub_cts) / 2)
  sub_cts <- round(sub_cts[keep_g, , drop = FALSE])
  storage.mode(sub_cts) <- "integer"

  cat(sprintf("\n=== %s: %d genes x %d samples ===\n", label, nrow(sub_cts), ncol(sub_cts)))
  print(table(sub_col$Tiss_BP, sub_col$Status))

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = sub_col, design = ~ Tiss_BP + Status)
  dds <- DESeq(dds)
  # Match author's diff_expr.R line 99: dds <- dds[which(mcols(dds)$betaConv), ]
  dds <- dds[which(mcols(dds)$betaConv), ]

  coef_name <- "Status_Treatment_vs_Control"
  res_unshrunk <- results(dds, contrast = c("Status", "Treatment", "Control"), alpha = 0.05)

  # Buggy default lfcShrink (verbatim diff_expr.R: lfcShrink(dds, coef="Status_Treatment_vs_Control", res=res_unshrunk))
  res_buggy <- lfcShrink(dds, coef = coef_name, res = res_unshrunk, type = "apeglm", quiet = TRUE)

  # Fixed lfcShrink (reads Cook's-replaced counts)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, res = res_unshrunk, type = "apeglm", quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced <- sum(replaced_flag)

  # Cross-check against published Excel DE sheet
  common <- intersect(rownames(pub_df), rownames(res_buggy))
  cor_pub_bug <- if (length(common) > 5) cor(as.numeric(pub_df[common, "log2FoldChange"]),
                                             res_buggy[common, "log2FoldChange"], use = "complete.obs") else NA
  cor_pub_fix <- if (length(common) > 5) cor(as.numeric(pub_df[common, "log2FoldChange"]),
                                             res_fixed[common, "log2FoldChange"], use = "complete.obs") else NA
  maxdiff_pub_bug <- if (length(common) > 5) max(abs(as.numeric(pub_df[common, "log2FoldChange"]) -
                                                     res_buggy[common, "log2FoldChange"]), na.rm = TRUE) else NA
  maxdiff_pub_fix <- if (length(common) > 5) max(abs(as.numeric(pub_df[common, "log2FoldChange"]) -
                                                     res_fixed[common, "log2FoldChange"]), na.rm = TRUE) else NA

  # Comparators: limma-voom (~ Tiss_BP + Status) and Wilcoxon AUC on DESeq2 normalized counts
  kept_genes <- rownames(dds)
  dge <- DGEList(counts = sub_cts[kept_genes, , drop = FALSE])
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ Tiss_BP + Status, data = sub_col)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[, "StatusTreatment"]

  norm_cts <- counts(dds, normalized = TRUE)
  # Stratified/marginal Wilcoxon AUC on Status
  idx_hi <- which(sub_col$Status == "Treatment")
  idx_lo <- which(sub_col$Status == "Control")
  wilcox_auc_sign <- function(g) {
    x <- norm_cts[g, idx_hi]; y <- norm_cts[g, idx_lo]
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    sign(u / (length(x) * length(y)) - 0.5)
  }

  padj <- res_unshrunk$padj
  lfc_bug <- res_buggy$log2FoldChange
  lfc_fix <- res_fixed$log2FoldChange
  delta <- lfc_fix - lfc_bug

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj < 0.05)
  total_flips <- tested & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
  sig_flips <- sig & total_flips
  sig_delta_ge_1 <- sig & (abs(delta) >= 1)

  sig_flip_idx <- which(sig_flips)
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(-abs(delta[sig_flip_idx]))]
    for (i in ord) {
      vs <- sign(voom_lfc[i])
      if (!is.na(vs) && vs != 0) {
        voom_total <- voom_total + 1L
        if (vs == sign(lfc_fix[i])) voom_fixed <- voom_fixed + 1L
      }
      ws <- wilcox_auc_sign(i)
      if (!is.na(ws) && ws != 0) {
        wilcox_total <- wilcox_total + 1L
        if (ws == sign(lfc_fix[i])) wilcox_fixed <- wilcox_fixed + 1L
      }
    }
    for (i in head(ord, 15)) {
      g <- kept_genes[i]
      top_flips[[length(top_flips) + 1]] <- list(
        gene = g,
        baseMean = unname(res_unshrunk$baseMean[i]),
        padj = unname(padj[i]),
        unshrunk_lfc = unname(res_unshrunk$log2FoldChange[i]),
        pub_lfc = if (g %in% rownames(pub_df)) as.numeric(pub_df[g, "log2FoldChange"]) else NA,
        buggy_lfc = unname(lfc_bug[i]),
        fixed_lfc = unname(lfc_fix[i]),
        delta_lfc = unname(delta[i]),
        voom_lfc = unname(voom_lfc[i]),
        wilcox_sign = wilcox_auc_sign(i)
      )
    }
  }

  list(
    label = label,
    n_samples = nrow(sub_col),
    n_genes_input = nrow(sub_cts),
    n_genes_tested = sum(tested),
    n_replaced = n_replaced,
    n_total_flips = sum(total_flips),
    n_sig_flips = sum(sig_flips),
    n_sig_delta_ge_1 = sum(sig_delta_ge_1),
    max_abs_delta_sig = if (any(sig)) max(abs(delta[sig])) else 0,
    max_abs_delta_all = if (any(tested)) max(abs(delta[tested])) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    pub_table_check = list(
      n_pub_rows = nrow(pub_df),
      n_common = length(common),
      cor_pub_vs_buggy = cor_pub_bug,
      cor_pub_vs_fixed = cor_pub_fix,
      max_abs_diff_pub_vs_buggy = maxdiff_pub_bug,
      max_abs_diff_pub_vs_fixed = maxdiff_pub_fix
    ),
    top_sig_flips = top_flips
  )
}

colData_b <- colData[colData$Tissue %in% c("Blood", "Cells"), , drop = FALSE]
colData_t <- colData[grepl("lymph", colData$Tissue2, ignore.case = TRUE), , drop = FALSE]

res_blood <- run_dataset(colData_b, "Blood_and_Cells (~ Tiss_BP + Status)", pub_blood)
res_lymph <- run_dataset(colData_t, "Lymph_Nodes (~ Tiss_BP + Status)", pub_lymph)

out <- list(
  pmcid = "PMC9725098",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    blood_and_cells = res_blood,
    lymph_nodes = res_lymph
  )
)
cat(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), "\n")
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE, digits = NA), file.path(data_dir, "replay_summary.json"))
