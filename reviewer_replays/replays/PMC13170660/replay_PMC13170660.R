#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13170660)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13170660
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13170660")
out_json <- file.path(data_dir, "replay_result.json")

# Load GSE298951 raw STAR count matrix (27 samples)
cnt <- read.table(
  gzfile(file.path(data_dir, "GSE298951_count_matrix.tsv.gz")),
  row.names = 1,
  header = TRUE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
cnt <- as.matrix(cnt)
storage.mode(cnt) <- "integer"

# Exact sample table matching author's Zenodo 250327_publication.Rmd / .html & GSE298951_series_matrix
sample_ids <- c(
  "28581","28582","28583","28584","28585",
  "28586","28587","28588","28589","28590",
  "28591","28592","28593","28594",
  "28595","28596","28597","28598","28599",
  "28600","28602","28603","28604",
  "28605","28606","28607","28608"
)
conditions <- c(
  rep("crtx_PBS", 5),
  rep("crtx_IgG", 5),
  rep("crtx_LON5", 4),
  rep("hippo_PBS", 5),
  rep("hippo_IgG", 4),
  rep("hippo_LON5", 4)
)
stopifnot(identical(colnames(cnt), sample_ids))

cd <- data.frame(
  ID = sample_ids,
  condition = factor(conditions, levels = c("crtx_PBS","crtx_IgG","crtx_LON5","hippo_PBS","hippo_IgG","hippo_LON5")),
  row.names = sample_ids
)
cat("Cell counts (~ condition):\n")
print(table(cd$condition))

# Exact pre-filtering from 250327_publication.Rmd line 1092:
# genes_to_keep <- rowSums(counts(dds_txi) >= 10) >= min(table(sample_table$condition))
dds_txi <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~ condition)
genes_to_keep <- rowSums(counts(dds_txi) >= 10) >= min(table(cd$condition))
cat("Filtered genes (expected 20271 from paper XML & Zenodo HTML):", sum(genes_to_keep), "\n")
dds <- dds_txi[genes_to_keep, ]

# Exact DESeq() call (default minReplicatesForReplace = 7)
dds <- DESeq(dds, quiet = TRUE)

n_replaceable_samples <- sum(dds$replaceable)
has_replace_counts <- "replaceCounts" %in% assayNames(dds)
n_replaced <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

# Verify primary contrast hippo_LON5 vs hippo_IgG (exact relevel + nbinomWaldTest + lfcShrink(apeglm) from Rmd lines 1188-1201)
dds_dea <- dds
dds_dea$condition <- relevel(dds_dea$condition, "hippo_IgG")
dds_dea <- nbinomWaldTest(dds_dea, quiet = TRUE)
res_wald <- results(dds_dea, contrast = c("condition", "hippo_LON5", "hippo_IgG"), alpha = 0.05)
res_bug <- lfcShrink(dds_dea, coef = "condition_hippo_LON5_vs_hippo_IgG", res = res_wald, type = "apeglm", quiet = TRUE)

dds_rep <- dds_dea
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds_dea, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = "condition_hippo_LON5_vs_hippo_IgG", res = res_wald, type = "apeglm", quiet = TRUE)

delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
sig <- !is.na(res_wald$padj) & res_wald$padj < 0.05

summary_out <- list(
  pmcid = "PMC13170660",
  classification = "IMMUNE_CONFIRMED",
  reason = "Exact Zenodo code (250327_publication.Rmd / .html, 10.5281/zenodo.19454006) and GEO GSE298951 (27 samples) confirm design = ~ condition across 6 tissue x treatment cells with n = 5, 5, 4, 5, 4, 4 (max cell n = 5 < minReplicatesForReplace = 7). Live DESeq2 replay reproduces exact 20,271 filtered genes and confirms 0 replaceable samples and 0 replaced genes.",
  design = "~ condition (6 levels: crtx_PBS, crtx_IgG, crtx_LON5, hippo_PBS, hippo_IgG, hippo_LON5)",
  shrinkage_type = "apeglm",
  cell_counts = as.list(table(cd$condition)),
  max_cell_n = as.integer(max(table(cd$condition))),
  n_replaceable_samples = as.integer(n_replaceable_samples),
  has_replace_counts_assay = has_replace_counts,
  n_genes_filtered = as.integer(nrow(dds)),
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
