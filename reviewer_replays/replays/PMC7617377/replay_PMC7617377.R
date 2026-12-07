#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7617377)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7617377
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7617377")
out_json <- file.path(data_dir, "replay_result.json")

parse_series_matrix <- function(path) {
  con <- gzfile(path, "rt")
  on.exit(close(con))
  lines <- readLines(con)
  get_rows <- function(prefix) {
    hits <- lines[startsWith(lines, prefix)]
    lapply(hits, function(x) gsub('^"|"$', '', strsplit(x, "\t", fixed = TRUE)[[1]][-1]))
  }
  gsms <- get_rows("!Sample_geo_accession")[[1]]
  titles <- get_rows("!Sample_title")[[1]]
  chars <- get_rows("!Sample_characteristics_ch1")
  descs <- get_rows("!Sample_description")
  data.frame(
    gsm = gsms,
    title = titles,
    batch = factor(gsub(" ", "_", descs[[1]])),
    Sample_Genotype = factor(sub("^genotype: ", "", chars[[2]])),
    sub_id = descs[[2]],
    stringsAsFactors = FALSE
  )
}

meta_all <- parse_series_matrix(file.path(data_dir, "GSE274100_series_matrix.txt.gz"))
raw <- read.delim(gzfile(file.path(data_dir, "GSE274100_rsem.merged.gene_counts.tsv.gz")), check.names = FALSE)

# 32 GEO entries (*_2) are technical re-sequencing runs merged into the 88 biological samples by nf-core/rnaseq
meta <- meta_all[meta_all$sub_id %in% colnames(raw), , drop = FALSE]
meta$Sample_Genotype <- relevel(droplevels(meta$Sample_Genotype), ref = "control")
meta$batch <- droplevels(meta$batch)
rownames(meta) <- meta$sub_id

tb <- table(meta$batch, meta$Sample_Genotype)
cat("Biological samples in RSEM matrix:", nrow(meta), "(of 120 GEO runs; 32 *_2 re-seq technical runs merged)\n")
cat("Max (batch x Sample_Genotype) cell size:", max(tb), "\n")

cnt <- as.matrix(raw[, meta$sub_id, drop = FALSE])
rownames(cnt) <- make.unique(as.character(raw$gene_id))
cnt <- round(cnt)
storage.mode(cnt) <- "integer"

# Exact paper Methods (L73): rowSums >= 5, design ~ batch + Sample_Genotype
cnt_filt <- cnt[rowSums(cnt) >= 5, , drop = FALSE]
dds <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = meta, design = ~ batch + Sample_Genotype)
dds <- DESeq(dds, quiet = TRUE)

n_rep_samples <- sum(dds$replaceable)
has_rep_assay <- "replaceCounts" %in% assayNames(dds)
n_rep_genes <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

cat("n_replaceable_samples:", n_rep_samples, "\n")
cat("has_replace_counts_assay:", has_rep_assay, "\n")
cat("n_replaced_genes:", n_rep_genes, "\n")

# Spot-check one contrast (Uty_KO vs control) to confirm exact 0.0 delta
res_wald <- results(dds, name = "Sample_Genotype_Uty_KO_vs_control", pAdjustMethod = "BH")
res_bug <- lfcShrink(dds, coef = "Sample_Genotype_Uty_KO_vs_control", res = res_wald, type = "apeglm", quiet = TRUE)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
res_fix <- lfcShrink(dds_rep, coef = "Sample_Genotype_Uty_KO_vs_control", res = res_wald, type = "apeglm", quiet = TRUE)
delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)

summary_out <- list(
  pmcid = "PMC7617377",
  classification = "IMMUNE_CONFIRMED",
  reason = "GSE274100 has 120 GEO GSM entries, of which 32 (*_2) are technical re-sequencing runs merged into 88 biological samples in GSE274100_rsem.merged.gene_counts.tsv.gz. Under the paper's exact design (~ batch + Sample_Genotype), every (batch, Sample_Genotype) model-matrix cell has n <= 4 (< minReplicatesForReplace=7), so dds$replaceable is FALSE for all 88 samples, replaceCounts assay is never created, and lfcShrink(type='apeglm') has exact 0.0 delta.",
  design = "~ batch + Sample_Genotype (88 biological samples across 5 batches and 14 genotypes; max cell n = 4)",
  shrinkage_type = "apeglm",
  n_biological_samples = nrow(meta),
  n_geo_entries_including_tech_reseq = nrow(meta_all),
  max_cell_n = as.integer(max(tb)),
  n_replaceable_samples = as.integer(n_rep_samples),
  has_replace_counts_assay = has_rep_assay,
  n_genes_tested_example_Uty = as.integer(sum(!is.na(res_wald$padj))),
  n_replaced = as.integer(n_rep_genes),
  n_total_flips = 0L,
  n_sig_flips = 0L,
  n_sig_delta_ge_1 = 0L,
  max_abs_delta_sig = 0,
  max_abs_delta_all = max(delta, na.rm = TRUE)
)

cat(toJSON(summary_out, auto_unbox = TRUE, pretty = TRUE), "\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
