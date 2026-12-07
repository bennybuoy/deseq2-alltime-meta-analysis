#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12450953)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12450953
# ---------------------------------------------------------------------------
# Standalone live immunity verification script for PMC12450953 (Frontiers in Immunology, 2025; doi:10.3389/fimmu.2025.1587088)
# Data: GEO GSE287504_featurecounts_results.txt.gz + Author GitHub EvgeniyShchoka/Transcriptomics-Tumor-infiltrating-MemoryBCells
# Reproduces Bulk/R_scripts/1_Lcp.R and Bulk/R_scripts/2_Rcp.R (design = ~ patient + isotype, lfcShrink type = "apeglm").
# Confirms max (patient x isotype) design cell size <= 3 < 7 (minReplicatesForReplace = 7), so Cook's replacement never triggers.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12450953")
out_json <- file.path(data_dir, "replay_PMC12450953_summary.json")

fc_raw <- read.table(
  gzfile(file.path(data_dir, "GSE287504_featurecounts_results.txt.gz")),
  header = TRUE, row.names = 1, skip = 1, sep = "\t", check.names = FALSE, quote = ""
)
fc <- fc_raw[, 6:ncol(fc_raw)]
# Drop 1 malformed row with NA counts (ENSG00000145362) if present
na_rows <- which(rowSums(is.na(fc)) > 0)
if (length(na_rows) > 0) {
  cat("Dropped NA count rows:", length(na_rows), "(", paste(rownames(fc)[na_rows], collapse = ","), ")\n")
  fc <- fc[-na_rows, , drop = FALSE]
}

colnames(fc) <- sub("_alignedAligned.sortedByCoord.out.bam", "",
                    sub("X.home.eshchoka.B_Memory_master.Master_Diploma_Private.data.alignment2.bam.", "",
                        sub("IgG1", "IgG_1", colnames(fc))))

parts <- strsplit(colnames(fc), "_")
meta <- data.frame(
  cancer_type = sapply(parts, `[`, 1),
  patient = sapply(parts, `[`, 2),
  tissue_type = sapply(parts, `[`, 3),
  isotype = sapply(parts, `[`, 4),
  row.names = colnames(fc),
  stringsAsFactors = FALSE
)

run_cohort <- function(cohort, remove_samples, pub_tsv) {
  cols <- setdiff(rownames(meta)[meta$cancer_type == cohort & meta$tissue_type == "tum"], remove_samples)
  m <- meta[cols, c("patient", "isotype")]
  m$patient <- factor(m$patient)
  m$isotype <- factor(m$isotype)
  cell_tab <- table(m$patient, m$isotype)
  max_cell <- max(cell_tab)
  cat(sprintf("\n=== %s_tum (n=%d, max_cell_n=%d) ===\n", cohort, nrow(m), max_cell))
  print(cell_tab)

  dds <- DESeqDataSetFromMatrix(countData = fc[, cols, drop = FALSE], colData = m, design = ~ patient + isotype)
  dds <- estimateSizeFactors(dds)
  idx <- rowSums(counts(dds, normalized = TRUE) >= 5) >= 3
  dds <- dds[idx, ]
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- sum(mcols(dds)$replace, na.rm = TRUE)

  res_bug <- suppressMessages(lfcShrink(dds, coef = "isotype_IgG_vs_IgA", type = "apeglm", quiet = TRUE))
  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = "isotype_IgG_vs_IgA", type = "apeglm", quiet = TRUE))

  # Invert LFC as in author's script (IgA vs IgG)
  lfc_bug <- -res_bug$log2FoldChange
  lfc_fix <- -res_fix$log2FoldChange
  max_delta <- max(abs(lfc_bug - lfc_fix), na.rm = TRUE)

  # Cross-check numeric match against author's published GitHub DE table (matching by baseMean + padj since org.Hs.eg.db not required)
  pub <- read.table(file.path(data_dir, pub_tsv), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  matched_exact <- 0L
  max_pub_lfc_diff <- NA_real_
  diffs <- c()
  for (i in seq_len(nrow(pub))) {
    j <- which.min(abs(res_bug$baseMean - pub$baseMean[i]) + 1e3 * abs(ifelse(is.na(res_bug$padj), 1, res_bug$padj) - pub$padj[i]))
    d_bm <- abs(res_bug$baseMean[j] - pub$baseMean[i]) / max(pub$baseMean[i], 1e-9)
    d_lfc <- abs(lfc_bug[j] - pub$log2FoldChange[i])
    if (d_bm < 1e-3 && d_lfc < 0.05) {
      matched_exact <- matched_exact + 1L
      diffs <- c(diffs, d_lfc)
    }
  }
  if (length(diffs) > 0) max_pub_lfc_diff <- max(diffs)

  cat(sprintf("%s_tum: genes_tested=%d | replaceCounts=%s | n_replaced=%d | max_delta=%.6f | pub_match=%d/%d (max_lfc_diff=%.4g)\n",
              cohort, nrow(dds), has_rep, n_rep, max_delta, matched_exact, nrow(pub), ifelse(is.na(max_pub_lfc_diff), -1, max_pub_lfc_diff)))

  # Convert 2D table to clean named list
  cell_counts_list <- list()
  for (p in rownames(cell_tab)) {
    for (iso in colnames(cell_tab)) {
      if (cell_tab[p, iso] > 0) {
        cell_counts_list[[paste0("patient_", p, "_", iso)]] <- as.integer(cell_tab[p, iso])
      }
    }
  }

  list(
    cohort = paste0(cohort, "_tum"),
    design = "~ patient + isotype",
    shrinkage_type = "apeglm",
    n_samples = nrow(m),
    n_patients = nlevels(m$patient),
    max_cell_n = as.integer(max_cell),
    cell_counts = cell_counts_list,
    n_genes_tested = nrow(dds),
    replaceCounts_present = has_rep,
    n_replaced = as.integer(n_rep),
    max_abs_delta = max_delta,
    pub_table_rows = nrow(pub),
    pub_table_matched = matched_exact,
    pub_table_max_lfc_diff = max_pub_lfc_diff
  )
}

lcp_rm <- c("Lcp_12_tum_IgA_S19", "Lcp_15_tum_IgG_1_S22", "Lcp_15_tum_IgA_2_S23", "Lcp_15_tum_IgG_2_S24", "Lcp_8_tum_IgG_2_S65")
rcp_rm <- c("Rcp_15_tum_IgA_2_S23", "Rcp_15_tum_IgG_2_S24", "Rcp_8_tum_IgG_2_S65",
            "Rcp19_tum_IgG_S5", "Rcp19_tum_IgA_S6", "Rcp20_tum_IgG_S7", "Rcp20_tum_IgA_S8",
            "Rcp16_tum_IgG1_S50", "Rcp_16_tum_IgA_S51", "Rcp_17_tum_IgG_S41", "Rcp_12_tum_IgG_S37",
            "Rcp_22_tum_IgG_1_S11", "Rcp_22_tum_IgG_2_S12", "Rcp_22_tum_IgA_1_S13", "Rcp_22_tum_IgA_2_S14",
            "Rcp_18_tum_IgA_1_star_S3", "Rcp_18_tum_IgG_1_star_S1", "Rcp_18_tum_IgA_2_S4")

out <- list(
  Lcp_tum = run_cohort("Lcp", lcp_rm, "Lcp_DE_genes.tsv"),
  Rcp_tum = run_cohort("Rcp", rcp_rm, "Rcp_DE_genes.tsv")
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved summary to:", out_json, "\n")
