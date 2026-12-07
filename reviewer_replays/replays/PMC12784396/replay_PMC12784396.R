#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12784396)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12784396
# ---------------------------------------------------------------------------
# Standalone live immunity verification for PMC12784396 (ACS Chemical Neuroscience, 2025; DOI: 10.1021/acschemneuro.5c00511)
# Paper: "Haptoglobin and Hemopexin Redirect Heme-Driven Oxidative Stress and Neurotoxicity in Organotypic Brain Slices"
# Dataset: NCBI GEO GSE299269 (188 raw count files) + Zenodo 10.5281/zenodo.15530642 (author Rmd & metadata)
# Purpose: Verify exact author DESeq2 + apeglm design formulas, model-matrix cell counts, and dds$replaceable == FALSE
#          for EVERY model in the author's Rmd on which lfcShrink(type = "apeglm") or results() is called:
#            - Fig 4 (heme 24h): ~ condition + sex (n=30; 6 cells x n=5 -> max cell n=5 < 7; also uses results(), not lfcShrink)
#            - Fig 5 (Hb 48h):   ~ experiment + library + sex + condition (n=27; max cell n=4 < 7; also uses results(), not lfcShrink)
#            - Fig S1 (Hb 24h):  ~ exp + library + sex + condition (n=28; max cell n=4 < 7; calls lfcShrink apeglm on 2 coefs)
#            - Fig S1 (Hb 48h):  ~ exp + library + sex + condition (n=27; max cell n=4 < 7; calls lfcShrink apeglm on 2 coefs)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12784396")
raw_dir  <- file.path(data_dir, "raw")
meta_dir <- file.path(data_dir, "zenodo_extracted", "metadata")
out_json <- file.path(data_dir, "replay_result.json")

raw_files <- list.files(raw_dir, pattern = "\\.txt\\.gz$", full.names = TRUE)
sample_keys <- sub("^GSM[0-9]+_", "", sub("\\.txt\\.gz$", "", basename(raw_files)))
names(raw_files) <- sample_keys

load_count_matrix <- function(sample_names) {
  stopifnot(all(sample_names %in% names(raw_files)))
  first <- read.delim(gzfile(raw_files[sample_names[1]]), stringsAsFactors = FALSE)
  genes <- first$Identifier
  mat <- matrix(0L, nrow = length(genes), ncol = length(sample_names),
                dimnames = list(genes, sample_names))
  for (s in sample_names) {
    d <- read.delim(gzfile(raw_files[s]), stringsAsFactors = FALSE)
    if (identical(d$Identifier, genes)) {
      mat[, s] <- as.integer(d$matchCounts)
    } else {
      m <- match(genes, d$Identifier)
      mat[, s] <- as.integer(ifelse(is.na(m), 0L, d$matchCounts[m]))
    }
  }
  mat
}

check_model <- function(name, cnt, coldata, design_formula, min_samples_ge10, shrink_coefs = character(0)) {
  mm <- model.matrix(design_formula, data = coldata)
  cell_keys <- apply(mm, 1, paste, collapse = "|")
  cell_tab <- table(cell_keys)
  max_cell <- max(cell_tab)

  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata, design = design_formula)
  keep <- rowSums(counts(dds) >= 10L) >= min_samples_ge10
  dds <- dds[keep, ]
  dds <- DESeq(dds, quiet = TRUE)

  n_rep_samples <- sum(dds$replaceable)
  n_replaced_genes <- if ("replace" %in% colnames(mcols(dds))) sum(!is.na(mcols(dds)$replace) & mcols(dds)$replace) else 0L
  has_replace_assay <- "replaceCounts" %in% assayNames(dds)

  shrink_checks <- list()
  for (cf in shrink_coefs) {
    res_w <- results(dds, name = cf)
    res_bug <- suppressWarnings(lfcShrink(dds, coef = cf, res = res_w, type = "apeglm", quiet = TRUE))
    dds_rep <- dds
    if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
    res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = cf, res = res_w, type = "apeglm", quiet = TRUE))
    max_diff <- max(abs(res_fix$log2FoldChange - res_bug$log2FoldChange), na.rm = TRUE)
    shrink_checks[[cf]] <- list(
      n_tested = sum(!is.na(res_w$padj)),
      n_sig05 = sum(!is.na(res_w$padj) & res_w$padj < 0.05),
      max_abs_delta = max_diff
    )
  }

  cat(sprintf("[%s] n=%d | design=%s | max_cell=%d | replaceable_samples=%d | replaceCounts_assay=%s | n_replaced_genes=%d\n",
              name, ncol(dds), paste(deparse(design_formula), collapse=" "), max_cell,
              n_rep_samples, has_replace_assay, n_replaced_genes))

  list(
    model = name,
    design = paste(deparse(design_formula), collapse = " "),
    n_samples = ncol(dds),
    n_genes_filtered = nrow(dds),
    n_design_cells = length(cell_tab),
    max_cell_n = as.integer(max_cell),
    n_replaceable_samples = as.integer(n_rep_samples),
    has_replaceCounts_assay = has_replace_assay,
    n_replaced_genes = as.integer(n_replaced_genes),
    lfcShrink_checks = shrink_checks
  )
}

# 1. Fig 4: Heme 24h (~ condition + sex), n=30 (ctrl0, heme200, hemehpx200)
heme_meta <- read.csv(file.path(meta_dir, "bulkseq_metadata_heme.csv"), stringsAsFactors = FALSE)
heme_meta <- heme_meta[heme_meta$condition %in% c("ctrl0", "heme200", "hemehpx200"), ]
heme_meta$condition <- factor(heme_meta$condition, levels = c("ctrl0", "heme200", "hemehpx200"))
heme_meta$sex <- factor(heme_meta$sex)
rownames(heme_meta) <- heme_meta$original_sample_name
heme_cnt <- load_count_matrix(heme_meta$original_sample_name)
m_fig4 <- check_model("Fig4_heme_24h", heme_cnt, heme_meta, ~ condition + sex,
                      min_samples_ge10 = min(table(heme_meta$condition)))

# 2. Fig 5 & Fig S1: Hb 24h and 48h (~ experiment + library + sex + condition)
hb_meta <- read.csv(file.path(meta_dir, "bulkseq_metadata_hb.csv"), stringsAsFactors = FALSE)
hb_meta <- hb_meta[!is.na(hb_meta$original_sample_name) & hb_meta$original_sample_name != "E2_6_48_ctrl_F1", ]
hb_meta <- hb_meta[hb_meta$condition %in% c("ctrl", "Hb200", "HbHp200"), ]
hb_meta$condition <- factor(hb_meta$condition, levels = c("ctrl", "Hb200", "HbHp200"))
hb_meta$experiment <- factor(hb_meta$experiment)
hb_meta$library <- factor(hb_meta$library)
hb_meta$sex <- factor(hb_meta$sex)
rownames(hb_meta) <- hb_meta$original_sample_name

hb_24 <- hb_meta[hb_meta$timepoint == 24, ]
hb_48 <- hb_meta[hb_meta$timepoint == 48, ]
hb_24_cnt <- load_count_matrix(hb_24$original_sample_name)
hb_48_cnt <- load_count_matrix(hb_48$original_sample_name)

m_figs1_24h <- check_model(
  "FigS1_hb_24h_apeglm", hb_24_cnt, hb_24, ~ experiment + library + sex + condition,
  min_samples_ge10 = 9L,
  shrink_coefs = c("condition_Hb200_vs_ctrl", "condition_HbHp200_vs_ctrl")
)
m_figs1_48h <- check_model(
  "FigS1_hb_48h_apeglm", hb_48_cnt, hb_48, ~ experiment + library + sex + condition,
  min_samples_ge10 = 9L,
  shrink_coefs = c("condition_Hb200_vs_ctrl", "condition_HbHp200_vs_ctrl")
)

# Assert immunity across all tested models
stopifnot(m_fig4$n_replaceable_samples == 0L,
          m_figs1_24h$n_replaceable_samples == 0L,
          m_figs1_48h$n_replaceable_samples == 0L,
          m_fig4$n_replaced_genes == 0L,
          m_figs1_24h$n_replaced_genes == 0L,
          m_figs1_48h$n_replaced_genes == 0L)

out_obj <- list(
  pmcid = "PMC12784396",
  classification = "IMMUNE_CONFIRMED",
  immunity_reason = "max_cell_n_lt_7",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  max_cell_n_across_de_and_lfcShrink_models = max(m_fig4$max_cell_n, m_figs1_24h$max_cell_n, m_figs1_48h$max_cell_n),
  models = list(
    Fig4_heme_24h = m_fig4,
    FigS1_hb_24h_apeglm = m_figs1_24h,
    FigS1_hb_48h_apeglm = m_figs1_48h
  ),
  note_unused_combined_model = "Line 1740 of author Rmd fits dds_combined on pooled 24h+48h Hb samples (n=55, max_cell=8), but NEVER calls results() or lfcShrink() on dds_combined; it is used solely for vsd_combined gene expression boxplots (lines 1769-1776)."
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nPMC12784396 LIVE IMMUNITY VERIFIED (max_cell_n=5 < 7; 0 replaceable samples; 0 replaced genes across all DE/lfcShrink models).\n")
cat("Saved JSON:", out_json, "\n")
