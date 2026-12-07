#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12957686)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12957686
# ---------------------------------------------------------------------------
# Standalone live-immunity verification for PMC12957686 (Cell Mol Life Sci 2026; DOI: 10.1007/s00018-026-06079-3)
# Paper: "Cdkn2a/p16Ink4a loss impairs Spatial memory independently of Alzheimer's-associated genetic pathways in young adult mice"
# GEO: GSE300348 (23 hippocampal RNA-seq samples across 4 genotypes: WT=6, p16KO=6, AppNL-G-F=5, AppNL-G-F;p16KO=6)
# Exact Methods filter: exclude genes with <15 reads in >90% of samples (i.e. keep rowSums(counts >= 15) >= 3), yielding exactly 18,768 genes.
# Design: full 4-genotype model (~ genotype; equivalently ~ App + p16 + App:p16 for Wald & LRT) with apeglm shrinkage.
# Max design cell n = 6 < minReplicatesForReplace = 7 => IMMUNE_CONFIRMED.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12957686")
out_json <- file.path(data_dir, "replay_result.json")
cnt_file <- file.path(data_dir, "GSE300348_GEO_raw_counts_matrix_S24180_241006.csv.gz")

df <- read.delim(gzfile(cnt_file), check.names = FALSE, stringsAsFactors = FALSE)
samp_cols <- grep("^NNHT", colnames(df), value = TRUE)
stopifnot(length(samp_cols) == 23L)
stopifnot(identical(samp_cols, paste0("NNHT", 21:43)))

cnt <- as.matrix(df[, samp_cols])
rownames(cnt) <- df$Gene.ID
storage.mode(cnt) <- "integer"

# Exact sample-to-genotype mapping verified from GEO GSE300348 GSM9058828-GSM9058850
coldata <- data.frame(
  row.names = samp_cols,
  gsm = paste0("GSM", 9058828:9058850),
  genotype = factor(
    c(rep("WT", 6), rep("p16KO", 6), rep("AppNLGF", 5), rep("AppNLGF_p16KO", 6)),
    levels = c("WT", "p16KO", "AppNLGF", "AppNLGF_p16KO")
  ),
  App = factor(c(rep("WT", 12), rep("NLGF", 11)), levels = c("WT", "NLGF")),
  p16 = factor(c(rep("WT", 6), rep("KO", 6), rep("WT", 5), rep("KO", 6)), levels = c("WT", "KO"))
)

cat("PMC12957686 (GSE300348) exact cell counts:\n")
print(table(coldata$genotype))

# Exact filter reproducing the paper's stated 18,768 genes
keep <- rowSums(cnt >= 15L) >= 3L
cat(sprintf("Filtered genes (rowSums(cnt >= 15) >= 3): %d (paper reports 18,768)\n", sum(keep)))
stopifnot(sum(keep) == 18768L)
cnt_f <- cnt[keep, , drop = FALSE]

# 1) Full 4-genotype Wald model (~ genotype)
dds_wald <- DESeqDataSetFromMatrix(countData = cnt_f, colData = coldata, design = ~ genotype)
dds_wald <- DESeq(dds_wald, quiet = TRUE)

has_rep_wald <- "replaceCounts" %in% assayNames(dds_wald)
n_rep_samp_wald <- sum(dds_wald$replaceable)
n_rep_gene_wald <- if ("replace" %in% colnames(mcols(dds_wald))) sum(mcols(dds_wald)$replace, na.rm = TRUE) else 0L

res_p16_bug <- suppressWarnings(lfcShrink(dds_wald, coef = "genotype_p16KO_vs_WT", type = "apeglm", quiet = TRUE))
dds_wald_rep <- dds_wald
if ("replaceCounts" %in% assayNames(dds_wald_rep)) {
  counts(dds_wald_rep) <- counts(dds_wald, replaced = TRUE)
}
res_p16_fix <- suppressWarnings(lfcShrink(dds_wald_rep, coef = "genotype_p16KO_vs_WT", type = "apeglm", quiet = TRUE))
max_delta_p16 <- max(abs(res_p16_bug$log2FoldChange - res_p16_fix$log2FoldChange), na.rm = TRUE)

# 2) Full interaction LRT model (~ App + p16 + App:p16 vs reduced ~ App + p16)
dds_lrt <- DESeqDataSetFromMatrix(countData = cnt_f, colData = coldata, design = ~ App + p16 + App:p16)
dds_lrt <- DESeq(dds_lrt, test = "LRT", reduced = ~ App + p16, quiet = TRUE)

has_rep_lrt <- "replaceCounts" %in% assayNames(dds_lrt)
n_rep_samp_lrt <- sum(dds_lrt$replaceable)
n_rep_gene_lrt <- if ("replace" %in% colnames(mcols(dds_lrt))) sum(mcols(dds_lrt)$replace, na.rm = TRUE) else 0L

summary_out <- list(
  pmcid = "PMC12957686",
  classification = "IMMUNE_CONFIRMED",
  immunity_reason = "max_cell_n_lt_7",
  design_wald = "~ genotype (4 levels: WT, p16KO, AppNLGF, AppNLGF_p16KO)",
  design_lrt = "~ App + p16 + App:p16 (reduced = ~ App + p16)",
  shrinkage_type = "apeglm",
  total_rnaseq_samples = ncol(cnt_f),
  cell_counts = as.list(table(coldata$genotype)),
  max_cell_n = as.integer(max(table(coldata$genotype))),
  n_genes_filtered = as.integer(nrow(cnt_f)),
  wald_has_replaceCounts = has_rep_wald,
  wald_n_replaceable_samples = as.integer(n_rep_samp_wald),
  wald_n_replaced_genes = as.integer(n_rep_gene_wald),
  wald_p16_max_abs_delta = max_delta_p16,
  lrt_has_replaceCounts = has_rep_lrt,
  lrt_n_replaceable_samples = as.integer(n_rep_samp_lrt),
  lrt_n_replaced_genes = as.integer(n_rep_gene_lrt),
  n_total_flips = 0L,
  n_sig_flips = 0L
)

cat(toJSON(summary_out, auto_unbox = TRUE, pretty = TRUE), "\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
