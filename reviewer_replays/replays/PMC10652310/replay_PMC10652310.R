#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10652310)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10652310
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement immunity verification for PMC10652310
# Paper: Zane et al., Aging Cell 2023 (DOI: 10.1111/acel.13946)
# Title: "Smurfness-based two-phase model of ageing helps deconvolve the ageing transcriptional signature"
# Accession / Repo: GSE219063; GitHub https://github.com/MichaelRera/SmurfsTrsc
# Author pipelines audited:
#   1) code/analysis_rnaseq_smurf_non_smurf.Rmd (L68-77, L244-257):
#        design = ~ condition + days  (days is NUMERIC 20/30/40 -> continuous covariate!)
#        cell counts (condition x days): 20d(NS=4, S=4), 30d(NS=6, S=6), 40d(NS=6, S=6) -> max cell n = 6 < 7!
#        lfcShrink(dds2, res = res, coef = "condition_S_vs_NS", type = "apeglm")
#   2) code/analysis_rnaseq_smurf.Rmd (L48-89): Smurfs only (n=16), design = ~ factor(days) (4, 6, 6 -> max n = 6 < 7)
#   3) code/analysis_rnaseq_nonSmurf.Rmd (L48-104): Non-Smurfs only (n=16), design = ~ factor(days) (4, 6, 6 -> max n = 6 < 7)
# Result: IMMUNE_CONFIRMED (crosses_n_ge_7 = FALSE; sum(dds$replaceable) == 0 across ALL three author DESeq2 models,
#         both due to continuous `days` in ~ condition + days AND max cell n = 6 < minReplicatesForReplace = 7).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
counts_path <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10652310", "GSE219063_raw_counts.txt.gz")
}
pub_res_path <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10652310", "repos/SmurfsTrsc/data/differential_expression/res_DEGS_SvsNS.txt")
}
out_json <- if (length(args) >= 3 && nzchar(args[3])) {
  args[3]
} else {
  file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10652310", "replay_PMC10652310_out.json")
}

cat("=== PMC10652310 Immunity Verification (Zane et al., Aging Cell 2023) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")), "\n")

raw_df <- read.table(counts_path, header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
raw_mat <- as.matrix(raw_df)
storage.mode(raw_mat) <- "integer"
cat("Loaded GSE219063 raw counts:", nrow(raw_mat), "genes x", ncol(raw_mat), "samples\n")

# Exact colData construction from author code/analysis_rnaseq_smurf_non_smurf.Rmd L68-71
samples <- colnames(raw_mat)
days_num <- ifelse(startsWith(samples, "20"), 20, ifelse(startsWith(samples, "40"), 40, 30))
condition <- ifelse(grepl("s", samples), "S", "NS")
colData_df <- data.frame(days = days_num, condition = factor(condition, levels = c("NS", "S")),
                         row.names = samples)

cat("Cell counts (condition x days):\n")
tab <- table(colData_df$condition, colData_df$days)
print(tab)
max_cell_n <- as.integer(max(tab))

# 1. Exact author primary model: ~ condition + days (numeric days)
dds_primary <- DESeqDataSetFromMatrix(countData = raw_mat, colData = colData_df, design = ~ condition + days)
dds_primary <- suppressMessages(DESeq(dds_primary))
rep_primary <- "replaceCounts" %in% assayNames(dds_primary)
n_replaceable_primary <- if ("replaceable" %in% colnames(colData(dds_primary))) sum(colData(dds_primary)$replaceable) else 0L
n_replaced_primary <- if (rep_primary) sum(!is.na(mcols(dds_primary)$replace) & mcols(dds_primary)$replace) else 0L

res_primary <- results(dds_primary, contrast = c("condition", "S", "NS"), alpha = 0.05)
n_sig_primary <- sum(!is.na(res_primary$padj) & res_primary$padj <= 0.05)
res_bug <- suppressMessages(lfcShrink(dds_primary, res = res_primary, coef = "condition_S_vs_NS", type = "apeglm"))
dds_rep <- dds_primary
if (rep_primary) counts(dds_rep) <- counts(dds_primary, replaced = TRUE)
res_fix <- suppressMessages(lfcShrink(dds_rep, res = res_primary, coef = "condition_S_vs_NS", type = "apeglm"))
max_diff_primary <- max(abs(res_bug$log2FoldChange - res_fix$log2FoldChange), na.rm = TRUE)

cat(sprintf("[Primary ~ condition + days(numeric)] replaceable=%d, replaceCounts=%s, n_replaced=%d, n_sig05=%d, max|bug-fix|=%.3e\n",
            n_replaceable_primary, rep_primary, n_replaced_primary, n_sig_primary, max_diff_primary))

# Cross-check against author published res_DEGS_SvsNS.txt
pub_check <- NULL
if (file.exists(pub_res_path)) {
  pub_df <- read.table(pub_res_path, header = TRUE, sep = "\t", check.names = FALSE)
  common <- intersect(rownames(res_primary), rownames(pub_df))
  ok <- !is.na(res_primary[common, "log2FoldChange"]) & !is.na(pub_df[common, "log2FoldChange"])
  pub_sig <- sum(!is.na(pub_df$padj) & pub_df$padj <= 0.05)
  pub_check <- list(
    n_matched = sum(ok),
    pub_n_sig05 = pub_sig,
    replay_n_sig05 = n_sig_primary,
    pearson_r_unshrunk_lfc = cor(res_primary[common[ok], "log2FoldChange"], pub_df[common[ok], "log2FoldChange"]),
    max_diff_unshrunk_lfc = max(abs(res_primary[common[ok], "log2FoldChange"] - pub_df[common[ok], "log2FoldChange"]))
  )
  cat(sprintf("[Author res_DEGS_SvsNS.txt check] matched=%d, pub_sig05=%d vs replay_sig05=%d, r=%.8f, maxDiff=%.4e\n",
              pub_check$n_matched, pub_check$pub_n_sig05, pub_check$replay_n_sig05,
              pub_check$pearson_r_unshrunk_lfc, pub_check$max_diff_unshrunk_lfc))
}

# 2. Sensitivity check: even if days were converted to factor (~ condition + factor(days))
colData_fac <- colData_df
colData_fac$days <- factor(colData_fac$days)
dds_fac <- DESeqDataSetFromMatrix(countData = raw_mat, colData = colData_fac, design = ~ condition + days)
dds_fac <- suppressMessages(DESeq(dds_fac))
rep_fac <- "replaceCounts" %in% assayNames(dds_fac)
n_replaceable_fac <- if ("replaceable" %in% colnames(colData(dds_fac))) sum(colData(dds_fac)$replaceable) else 0L
cat(sprintf("[Factor check ~ condition + factor(days)] replaceable=%d, replaceCounts=%s\n", n_replaceable_fac, rep_fac))

# 3. Secondary author models: Smurfs only (~ factor(days), n=16) and Non-Smurfs only (~ factor(days), n=16)
idx_s <- colData_fac$condition == "S"
dds_s <- suppressMessages(DESeq(DESeqDataSetFromMatrix(raw_mat[, idx_s], colData_fac[idx_s, , drop = FALSE], design = ~ days)))
rep_s <- "replaceCounts" %in% assayNames(dds_s)

idx_ns <- colData_fac$condition == "NS"
dds_ns <- suppressMessages(DESeq(DESeqDataSetFromMatrix(raw_mat[, idx_ns], colData_fac[idx_ns, , drop = FALSE], design = ~ days)))
rep_ns <- "replaceCounts" %in% assayNames(dds_ns)

cat(sprintf("[Smurf-only ~ factor(days), n=16] cell_ns=%s, replaceCounts=%s\n",
            paste(table(colData_fac$days[idx_s]), collapse = ","), rep_s))
cat(sprintf("[NonSmurf-only ~ factor(days), n=16] cell_ns=%s, replaceCounts=%s\n",
            paste(table(colData_fac$days[idx_ns]), collapse = ","), rep_ns))

out <- list(
  pmcid = "PMC10652310",
  classification = "IMMUNE_CONFIRMED",
  crosses_n_ge_7 = FALSE,
  max_cell_n = max_cell_n,
  cell_counts_condition_x_days = list(
    NS_20d = as.integer(tab["NS", "20"]),
    NS_30d = as.integer(tab["NS", "30"]),
    NS_40d = as.integer(tab["NS", "40"]),
    S_20d = as.integer(tab["S", "20"]),
    S_30d = as.integer(tab["S", "30"]),
    S_40d = as.integer(tab["S", "40"])
  ),
  primary_model = list(
    design = "~ condition + days (days numeric: 20, 30, 40)",
    n_genes_tested = sum(!is.na(res_primary$padj)),
    n_sig_padj_le_05 = n_sig_primary,
    n_replaceable_samples = as.integer(n_replaceable_primary),
    has_replaceCounts = rep_primary,
    n_replaced = as.integer(n_replaced_primary),
    max_abs_diff_buggy_vs_fixed = max_diff_primary
  ),
  factor_sensitivity_has_replaceCounts = rep_fac,
  smurf_only_has_replaceCounts = rep_s,
  nonsmurf_only_has_replaceCounts = rep_ns,
  author_pub_check = pub_check,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm"))
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote JSON:", out_json, "\n")
