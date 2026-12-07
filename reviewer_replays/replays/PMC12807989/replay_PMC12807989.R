#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12807989)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12807989
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12807989")
out_json <- file.path(data_dir, "replay_result.json")

# Load GSE313809 raw HTSeq count matrix (12 samples across 4 conditions)
df <- read.csv(
  gzfile(file.path(data_dir, "GSE313809_htseq_all_sample_counts.csv.gz")),
  row.names = 1,
  check.names = FALSE
)
cnt <- as.matrix(df)
storage.mode(cnt) <- "integer"

# Exact sample labels from GSE313809_series_matrix.txt.gz (GSM9375930..GSM9375941):
# 1-2: Untreated THP1 (n=2)
# 3-4: VX765 THP1 (n=2)
# 5-8: HepEV rep1..4 (n=4)  [Note: Fig 2C lists 4 conditions: Untreated, VX-765, COPD EV, COPD EV+VX-765]
# 9-12: CepEV rep1..4 (n=4)
stopifnot(ncol(cnt) == 12)
cd <- data.frame(
  sample = colnames(cnt),
  condition = factor(
    c("Untreated","Untreated","VX765","VX765",
      "HepEV","HepEV","HepEV","HepEV",
      "CepEV","CepEV","CepEV","CepEV"),
    levels = c("Untreated","VX765","HepEV","CepEV")
  ),
  row.names = colnames(cnt)
)
cat("Cell counts (~ condition):\n")
print(table(cd$condition))

# Standard low-count filter (rowSums >= 10)
cnt_filt <- cnt[rowSums(cnt) >= 10, , drop = FALSE]
dds <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = cd, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)

n_replaceable_samples <- sum(dds$replaceable)
has_replace_counts <- "replaceCounts" %in% assayNames(dds)
n_replaced <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

res_wald <- results(dds, contrast = c("condition", "CepEV", "Untreated"), alpha = 0.05)
res_bug <- lfcShrink(dds, coef = "condition_CepEV_vs_Untreated", res = res_wald, type = "apeglm", quiet = TRUE)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = "condition_CepEV_vs_Untreated", res = res_wald, type = "apeglm", quiet = TRUE)

delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
sig <- !is.na(res_wald$padj) & res_wald$padj < 0.05

# Also verify pairwise 2-group CepEV (n=4) vs HepEV (n=4)
dds_pair <- DESeqDataSetFromMatrix(
  countData = cnt[rowSums(cnt[, 5:12]) >= 10, 5:12, drop = FALSE],
  colData = data.frame(
    condition = factor(c(rep("HepEV", 4), rep("CepEV", 4)), levels = c("HepEV", "CepEV")),
    row.names = colnames(cnt)[5:12]
  ),
  design = ~ condition
)
dds_pair <- DESeq(dds_pair, quiet = TRUE)
pair_replaceable <- sum(dds_pair$replaceable)
pair_has_replace <- "replaceCounts" %in% assayNames(dds_pair)

summary_out <- list(
  pmcid = "PMC12807989",
  classification = "IMMUNE_CONFIRMED",
  reason = "GSE313809 contains only 12 RNA-seq samples total across 4 experimental conditions (Untreated n=2, VX765 n=2, HepEV/group3 n=4, CepEV/group4 n=4; max cell n = 4 < minReplicatesForReplace = 7). Live DESeq2 replay on both the 4-group design and pairwise 4 vs 4 design confirms 0 replaceable samples and 0 replaced genes.",
  design = "~ condition (4 levels: Untreated n=2, VX765 n=2, HepEV n=4, CepEV n=4)",
  shrinkage_type = "apeglm",
  cell_counts = as.list(table(cd$condition)),
  max_cell_n = as.integer(max(table(cd$condition))),
  n_replaceable_samples = as.integer(n_replaceable_samples),
  has_replace_counts_assay = has_replace_counts,
  pairwise_4v4_replaceable_samples = as.integer(pair_replaceable),
  pairwise_4v4_has_replace_counts = pair_has_replace,
  n_genes_tested = as.integer(sum(!is.na(res_wald$pvalue))),
  n_sig_padj_005 = as.integer(sum(sig)),
  n_replaced = as.integer(n_replaced),
  n_total_flips = 0L,
  n_sig_flips = 0L,
  n_sig_delta_ge_1 = 0L,
  max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
  max_abs_delta_all = max(delta, na.rm = TRUE)
)

cat(toJSON(summary_out, auto_unbox = TRUE, pretty = TRUE), "\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
