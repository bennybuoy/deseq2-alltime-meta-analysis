#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13723727)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13723727
# ---------------------------------------------------------------------------
# Standalone replay script for PMC13723727
# Xia et al., Advanced Science (2026-11-01), DOI: 10.1002/advs.78587
# "A CT Lesion Foundation Model for Non-Invasive Assessment of Hepatocellular Carcinoma
#  Aggressiveness and Prediction of Recurrence Risk"
#
# Reproduces github.com/xiawei999000/LFM-HCC/genomic_association/{1.prepare_data.R, 2.prepare_deg.R}
# Cohort: 35 matched TCGA-LIHC primary tumors (22 High-risk vs 13 Low-risk) from risk_file.xlsx
# Design: ~ Risk_group (factor levels c("Low", "High")), contrast High vs Low
# Prefilter: rowSums(counts >= 10) >= 3
# Shrinkage: lfcShrink(dds, coef = "Risk_group_High_vs_Low", type = "apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13723727", "external")
lihc_rds <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "LIHC_clean.rds")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13723727", "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Load risk_file.csv (converted from GitHub genomic_association/risk_file.xlsx)
risk_df <- read.csv(file.path(data_dir, "risk_file.csv"), stringsAsFactors = FALSE)
risk_df$patient_id <- substr(risk_df$ID, 1, 12)
risk_df <- risk_df[!duplicated(risk_df$patient_id), ]
risk_df <- risk_df[order(risk_df$patient_id), ]
risk_df$Risk_group <- factor(risk_df$Risk_group, levels = c("Low", "High"))
rownames(risk_df) <- risk_df$patient_id

cat("Risk cohort:", nrow(risk_df), "patients (High =", sum(risk_df$Risk_group == "High"),
    ", Low =", sum(risk_df$Risk_group == "Low"), ")\n")

# 2. Assemble raw STAR unstranded counts for all 35 patients
# 34 patients from local TCGA LIHC_clean.rds (Primary Tumor, sample_type_code == "01")
# + 1 patient (TCGA-DD-A116-01A, redacted in LIHC_clean.rds) downloaded from open GDC API
lihc <- readRDS(lihc_rds)
meta <- lihc$sample_meta
prim_all <- which(meta$sample_type_code == "01")
prim_idx <- prim_all[!duplicated(meta$patient_id[prim_all])]
counts_lihc <- lihc$counts[, prim_idx, drop = FALSE]
colnames(counts_lihc) <- meta$patient_id[prim_idx]
gene_info <- lihc$gene_info

# Load TCGA-DD-A116-01A open-access GDC STAR counts
a116_df <- read.delim(
  file.path(data_dir, "TCGA-DD-A116-01A_star_counts.tsv"),
  comment.char = "#", stringsAsFactors = FALSE
)
a116_df <- a116_df[!grepl("^N_", a116_df$gene_id), ]
stopifnot(identical(a116_df$gene_id, gene_info$gene_id))

counts_all <- cbind(counts_lihc, "TCGA-DD-A116" = as.integer(a116_df$unstranded))
stopifnot(all(risk_df$patient_id %in% colnames(counts_all)))

counts_matched <- counts_all[, risk_df$patient_id, drop = FALSE]
storage.mode(counts_matched) <- "integer"
rownames(counts_matched) <- gene_info$gene_id
gene_sym_map <- setNames(gene_info$gene_name, gene_info$gene_id)

cat("Matched count matrix:", nrow(counts_matched), "genes x", ncol(counts_matched), "patients\n")

# 3. Exact prefilter from 2.prepare_deg.R: rowSums(counts >= 10) >= 3
keep <- rowSums(counts_matched >= 10) >= 3
counts_filt <- counts_matched[keep, , drop = FALSE]
cat("After prefilter rowSums(counts >= 10) >= 3:", nrow(counts_filt), "genes\n")

# 4. Run DESeq2 exactly as in 2.prepare_deg.R
dds <- DESeqDataSetFromMatrix(
  countData = counts_filt,
  colData   = risk_df,
  design    = ~ Risk_group
)
dds <- DESeq(dds)

coef_name <- resultsNames(dds)[grep("High", resultsNames(dds))]
cat("resultsNames:", paste(resultsNames(dds), collapse = ", "), "| coef:", coef_name, "\n")
cat("sum(dds$replaceable):", sum(dds$replaceable), "\n")
cat("replaceCounts in assayNames:", "replaceCounts" %in% assayNames(dds), "\n")

res_mle <- results(dds, contrast = c("Risk_group", "High", "Low"), alpha = 0.10)
res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

# Replacement-consistent fixed lfcShrink
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

# Verify paper DEG counts (padj < 0.10, |LFC| > 0.5) using res_mle$padj (as in 2.prepare_deg.R)
bug_up_pub <- sum(!is.na(res_mle$padj) & res_mle$padj < 0.10 & res_bug$log2FoldChange > 0.5)
bug_dn_pub <- sum(!is.na(res_mle$padj) & res_mle$padj < 0.10 & res_bug$log2FoldChange < -0.5)
fix_up_pub <- sum(!is.na(res_mle$padj) & res_mle$padj < 0.10 & res_fix$log2FoldChange > 0.5)
fix_dn_pub <- sum(!is.na(res_mle$padj) & res_mle$padj < 0.10 & res_fix$log2FoldChange < -0.5)
cat(sprintf("Paper cutoff (padj<0.10, |LFC|>0.5) BUGGY: %d up, %d down (%d total) | FIXED: %d up, %d down (%d total) [Paper reports: 60 up, 66 down = 126]\n",
            bug_up_pub, bug_dn_pub, bug_up_pub + bug_dn_pub,
            fix_up_pub, fix_dn_pub, fix_up_pub + fix_dn_pub))

# 5. Independent comparators: limma-voom and Wilcoxon AUC on counts(dds, normalized = TRUE)
mm <- model.matrix(~ Risk_group, data = risk_df)
v <- voom(counts(dds), mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_tt <- topTable(fit, coef = "Risk_groupHigh", number = Inf, sort.by = "none")

norm_counts <- counts(dds, normalized = TRUE)
raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
case_mask <- risk_df$Risk_group == "High"
ctrl_mask <- risk_df$Risk_group == "Low"

replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace

df <- data.frame(
  gene_id = rownames(dds),
  gene_symbol = unname(gene_sym_map[rownames(dds)]),
  baseMean = res_mle$baseMean,
  mle_lfc = res_mle$log2FoldChange,
  buggy_lfc = res_bug$log2FoldChange,
  fixed_lfc = res_fix$log2FoldChange,
  buggy_lfcSE = res_bug$lfcSE,
  fixed_lfcSE = res_fix$lfcSE,
  pvalue = res_mle$pvalue,
  padj = res_mle$padj,
  padj_bug_default = res_bug$padj,
  is_replaced = replaced_flag,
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
df$sig10 <- !is.na(df$padj) & df$padj < 0.10
df$pub_deg_bug <- df$sig10 & abs(df$buggy_lfc) > 0.5
df$pub_deg_fix <- df$sig10 & abs(df$fixed_lfc) > 0.5

n_genes_tested <- sum(!is.na(df$padj))
n_replaced <- sum(df$is_replaced)
n_total_flips <- sum(df$sign_flip)
n_sig05_flips <- sum(df$sign_flip & df$sig05)
n_sig10_flips <- sum(df$sign_flip & df$sig10)
n_sig05_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
n_sig10_delta_ge_1 <- sum(df$sig10 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
max_abs_delta_sig05 <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
max_abs_delta_sig10 <- if (any(df$sig10 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig10], na.rm = TRUE) else 0
max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

cat(sprintf("SUMMARY: n_tested=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | sig10_flips=%d | sig05_delta>=1=%d | max_delta_sig05=%.4f | max_delta_sig10=%.4f | max_delta_all=%.4f\n",
            n_genes_tested, n_replaced, n_total_flips, n_sig05_flips, n_sig10_flips,
            n_sig05_delta_ge_1, max_abs_delta_sig05, max_abs_delta_sig10, max_abs_delta_all))

add_details <- function(sub_df) {
  if (nrow(sub_df) == 0) return(sub_df)
  sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) {
    calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
  })
  sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
  sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
  sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
  sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
  sub_df
}

sig05_flips_df <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
sig10_flips_df <- add_details(df[df$sign_flip & df$sig10, ][order(-df$abs_delta[df$sign_flip & df$sig10]), ])
misclass_df <- add_details(df[df$pub_deg_bug != df$pub_deg_fix, ][order(-df$abs_delta[df$pub_deg_bug != df$pub_deg_fix]), ])

cat("\n--- padj < 0.05 SIGN FLIPS ---\n")
if (nrow(sig05_flips_df) > 0) {
  print(sig05_flips_df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced")])
} else {
  cat("None.\n")
}

cat("\n--- padj < 0.10 (paper FDR) SIGN FLIPS ---\n")
if (nrow(sig10_flips_df) > 0) {
  print(sig10_flips_df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced")])
} else {
  cat("None.\n")
}

cat("\n--- PAPER CUTOFF (padj<0.10, |LFC|>0.5) MISCLASSIFICATIONS ---\n")
cat("Total misclassified DEGs:", nrow(misclass_df), "\n")
if (nrow(misclass_df) > 0) {
  print(head(misclass_df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "padj", "pub_deg_bug", "pub_deg_fix", "voom_lfc", "wilcox_auc", "n_samples_replaced")], 20))
}

# Check paper hub genes (CD8A, CD27, CD38, EOMES, BTLA, CCR7, IL2RB)
hubs <- c("CD8A", "CD27", "CD38", "EOMES", "BTLA", "CCR7", "IL2RB")
cat("\n--- PAPER HUB GENES CHECK ---\n")
print(df[df$gene_symbol %in% hubs, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "padj", "is_replaced", "pub_deg_bug", "pub_deg_fix")])

# Also check top sig05 replaced shifts
top_sig05_shifts <- add_details(head(df[df$sig05 & df$is_replaced, ][order(-df$abs_delta[df$sig05 & df$is_replaced]), ], 15))
cat("\n--- TOP padj < 0.05 REPLACED SHIFTS ---\n")
if (nrow(top_sig05_shifts) > 0) {
  print(top_sig05_shifts[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "n_samples_replaced")])
}

out <- list(
  pmcid = "PMC13723727",
  n_samples = nrow(risk_df),
  group_sizes = as.list(table(risk_df$Risk_group)),
  n_genes_input = nrow(counts_filt),
  n_genes_tested = n_genes_tested,
  n_replaced = n_replaced,
  n_total_flips = n_total_flips,
  n_sig_flips = n_sig05_flips,
  n_sig10_flips = n_sig10_flips,
  n_sig_delta_ge_1 = n_sig05_delta_ge_1,
  n_sig10_delta_ge_1 = n_sig10_delta_ge_1,
  max_abs_delta_sig = round(max_abs_delta_sig05, 6),
  max_abs_delta_sig10 = round(max_abs_delta_sig10, 6),
  max_abs_delta_all = round(max_abs_delta_all, 6),
  voom_agree_sig05 = sprintf("%d/%d", sum(sig05_flips_df$voom_agrees_fixed), nrow(sig05_flips_df)),
  wilcox_agree_sig05 = sprintf("%d/%d", sum(sig05_flips_df$auc_agrees_fixed), nrow(sig05_flips_df)),
  voom_agree_sig10 = sprintf("%d/%d", sum(sig10_flips_df$voom_agrees_fixed), nrow(sig10_flips_df)),
  wilcox_agree_sig10 = sprintf("%d/%d", sum(sig10_flips_df$auc_agrees_fixed), nrow(sig10_flips_df)),
  paper_cutoff_check = list(
    paper_reported_up = 60,
    paper_reported_down = 66,
    paper_reported_total = 126,
    replay_buggy_up = bug_up_pub,
    replay_buggy_down = bug_dn_pub,
    replay_buggy_total = bug_up_pub + bug_dn_pub,
    replay_fixed_up = fix_up_pub,
    replay_fixed_down = fix_dn_pub,
    replay_fixed_total = fix_up_pub + fix_dn_pub,
    n_misclassified_at_pub_cutoff = nrow(misclass_df)
  ),
  sig05_flips = sig05_flips_df,
  sig10_flips = sig10_flips_df,
  misclassified_pub_degs = misclass_df,
  top_sig05_shifts = top_sig05_shifts
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote", out_json, "\n")
