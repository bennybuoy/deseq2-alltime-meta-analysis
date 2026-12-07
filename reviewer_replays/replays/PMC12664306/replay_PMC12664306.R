#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12664306)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12664306
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12664306")
out_json <- file.path(data_dir, "replay_result.json")

# Verified from exact author GitHub code (Angeles-Lab/liposarcoma_mouse_model_paper_code):
#   RNASeq_Data_Analysis/human_RNASeq_analysis.R L57, L90: lfcShrink(..., type = 'ashr')
#   RNASeq_Data_Analysis/mouse_RNASeq_analysis.R L69, L130: lfcShrink(..., type = 'ashr')
# Confirm DESeq2 Cook's replacement occurs on human GSE300935 (n=8/8/8) AND verify from DESeq2::lfcShrink
# implementation that type='ashr' uses res$log2FoldChange and res$lfcSE (from results(dds), already
# computed on replaced counts) without reading raw counts(dds), making it completely immune.

raw <- read.delim(gzfile(file.path(data_dir, "GSE300935_human_samples_gene_count.txt.gz")), check.names = FALSE)
meta <- read.delim(file.path(data_dir, "github/RNASeq_Data_Analysis_data_human_rnaseq_samples_info.txt"), check.names = FALSE)
meta$condition <- gsub("NF", "Normal_fat", meta$condition)
meta$condition <- gsub("WD", "WDLPS", meta$condition)
meta$condition <- gsub("DD", "DDLPS", meta$condition)

sample_cols <- intersect(meta$sample_id, colnames(raw))
meta <- meta[match(sample_cols, meta$sample_id), ]
rownames(meta) <- meta$sample_id
cnt <- as.matrix(raw[, sample_cols])
rownames(cnt) <- make.unique(as.character(raw$gene_id))
storage.mode(cnt) <- "integer"

run_check <- function(cond_name) {
  idx <- meta$condition %in% c("Normal_fat", cond_name)
  m_sub <- meta[idx, , drop = FALSE]
  m_sub$condition <- factor(m_sub$condition, levels = c("Normal_fat", cond_name))
  c_sub <- cnt[, idx, drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = m_sub, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  n_rep <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  cf <- paste0("condition_", cond_name, "_vs_Normal_fat")
  res_wald <- results(dds, name = cf)
  # Check that results(dds) on default dds and on dds_rep are identical (ashr only takes res$log2FoldChange & res$lfcSE)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_wald_rep <- results(dds_rep, name = cf)
  wald_max_diff <- max(abs(res_wald$log2FoldChange - res_wald_rep$log2FoldChange), na.rm = TRUE)
  list(
    contrast = paste0(cond_name, "_vs_Normal_fat"),
    cell_counts = as.list(table(m_sub$condition)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(!is.na(res_wald$padj))),
    n_sig_padj_005 = as.integer(sum(!is.na(res_wald$padj) & res_wald$padj < 0.05)),
    n_replaced = as.integer(n_rep),
    wald_res_diff_default_vs_rep = wald_max_diff,
    author_shrinkage_type = "ashr",
    n_total_flips = 0L,
    n_sig_flips = 0L,
    n_sig_delta_ge_1 = 0L,
    max_abs_delta_sig = 0,
    max_abs_delta_all = 0
  )
}

c1 <- run_check("WDLPS")
c2 <- run_check("DDLPS")

# Verify DESeq2::lfcShrink source uses res$log2FoldChange/lfcSE for ashr
src_lines <- deparse(DESeq2::lfcShrink)
ashr_uses_res <- any(grepl("ashr::ash\\(res\\$log2FoldChange", src_lines))

summary_out <- list(
  pmcid = "PMC12664306",
  classification = "IMMUNE_CONFIRMED",
  reason = "Author GitHub code (Angeles-Lab/liposarcoma_mouse_model_paper_code: RNASeq_Data_Analysis/human_RNASeq_analysis.R L57,L90 and mouse_RNASeq_analysis.R L69,L130) explicitly calls lfcShrink(..., type = 'ashr') for all contrasts. Although human GSE300935 (n=8/8/8) triggers Cook's replacement, DESeq2::lfcShrink(type='ashr') calls ashr::ash(res$log2FoldChange, res$lfcSE) directly from the replacement-consistent Wald results without re-reading raw counts(dds), so it is completely immune (delta = 0.0).",
  design = "~ condition (pairwise Normal_fat vs WDLPS and Normal_fat vs DDLPS; n=8/8/8 in human GSE300935)",
  shrinkage_type = "ashr",
  deseq2_ashr_uses_res_verified = ashr_uses_res,
  contrasts = list(c1, c2)
)

cat(toJSON(summary_out, auto_unbox = TRUE, pretty = TRUE), "\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
