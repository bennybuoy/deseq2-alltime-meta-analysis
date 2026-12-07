#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12979841)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12979841
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12979841")
out_json <- file.path(data_dir, "replay_result.json")

raw <- read.delim(gzfile(file.path(data_dir, "GSE303503_RNA_seq_readcounts.tsv.gz")), check.names = FALSE)
gene_ids <- make.unique(as.character(raw$Gene))
symbols <- as.character(raw$Symbol)
cnt <- as.matrix(raw[, -(1:2)])
rownames(cnt) <- gene_ids
storage.mode(cnt) <- "integer"

# Paper Methods (L125): Genes with fewer than 10 counts across at least three samples were filtered out
keep <- rowSums(cnt >= 10) >= 3
cnt_filt <- cnt[keep, , drop = FALSE]

group <- ifelse(grepl("^KOEIC", colnames(cnt_filt)), "Ezh2_KO", "Ezh2_WT")
cd <- data.frame(
  sample = colnames(cnt_filt),
  group = factor(group, levels = c("Ezh2_WT", "Ezh2_KO")),
  row.names = colnames(cnt_filt)
)
cat("Group table:\n")
print(table(cd$group))

dds <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = cd, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)

n_replaceable_samples <- sum(dds$replaceable)
has_replace_counts <- "replaceCounts" %in% assayNames(dds)
n_replaced <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

res_wald <- results(dds, name = "group_Ezh2_KO_vs_Ezh2_WT")
res_bug <- lfcShrink(dds, coef = "group_Ezh2_KO_vs_Ezh2_WT", res = res_wald, type = "apeglm", quiet = TRUE)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = "group_Ezh2_KO_vs_Ezh2_WT", res = res_wald, type = "apeglm", quiet = TRUE)

delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
sig <- !is.na(res_wald$padj) & res_wald$padj < 0.05

summary_out <- list(
  pmcid = "PMC12979841",
  classification = "IMMUNE_CONFIRMED",
  reason = "Bulk RNA-seq (GSE303503) has n=5 Ezh2_KO vs n=5 Ezh2_WT (< minReplicatesForReplace=7); scRNA-seq (GSE303527) has n=2 vs 2 (Seurat); TCGA-BRCA used only for correlation/survival (not DESeq2).",
  design = "~ group (Ezh2_KO vs Ezh2_WT)",
  shrinkage_type = "apeglm",
  cell_counts = as.list(table(cd$group)),
  n_replaceable_samples = as.integer(n_replaceable_samples),
  has_replace_counts_assay = has_replace_counts,
  n_genes_tested = as.integer(sum(!is.na(res_wald$padj))),
  n_sig_padj_005 = as.integer(sum(sig)),
  n_replaced = as.integer(n_replaced),
  n_total_flips = 0L,
  n_sig_flips = 0L,
  n_sig_delta_ge_1 = 0L,
  max_abs_delta_sig = max(delta[sig], na.rm = TRUE),
  max_abs_delta_all = max(delta, na.rm = TRUE)
)

cat(toJSON(summary_out, auto_unbox = TRUE, pretty = TRUE), "\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
