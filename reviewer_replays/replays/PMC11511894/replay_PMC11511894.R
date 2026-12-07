#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11511894)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11511894
# ---------------------------------------------------------------------------
# Standalone replay script for PMC11511894 (Scientific Reports 2024, 10.1038/s41598-024-76591-8)
# Data: DepMap 21Q1 Public (Figshare 13681534: CCLE_RNAseq_reads.csv, CCLE_mutations_hotspot.csv, sample_info.csv)
# Exact PMC11511894 Methods:
#   - RAS (KRAS/NRAS/HRAS) mutant vs WT cell lines per tumor type (Achilles CRISPR-matched cell lines)
#   - Filter: rowSums(counts) >= 10
#   - All DESeq2 defaults (~ ras_status), lfcShrink(..., type = "apeglm") (DESeq2 default)
#   - Paper DEG cutoff: |log2FC| > 0.58 & padj < 0.05
# Usage: Rscript replay_PMC11511894.R [data_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11511894")
}

sinfo_path <- file.path(data_dir, "sample_info.csv")
rna_path   <- file.path(data_dir, "CCLE_RNAseq_reads.csv")
mut_path   <- file.path(data_dir, "CCLE_mutations_hotspot.csv")
stopifnot(file.exists(sinfo_path), file.exists(rna_path), file.exists(mut_path))

cat("Loading DepMap 21Q1 metadata, hotspot mutations, and RSEM read counts...\n")
sinfo <- read.csv(sinfo_path, stringsAsFactors = FALSE, check.names = FALSE)
sinfo$tissue <- ifelse(
  grepl("_", sinfo$CCLE_Name),
  sub("^[^_]+_", "", sinfo$CCLE_Name),
  sinfo$lineage
)
sinfo$has_crispr <- !is.na(sinfo$Achilles_n_replicates) & nzchar(as.character(sinfo$Achilles_n_replicates))

# Read only RAS columns + DepMap_ID from CCLE_mutations_hotspot.csv
mut_hdr <- strsplit(readLines(mut_path, n = 1), ",")[[1]]
mut_hdr <- gsub('^"|"$', "", mut_hdr)
ras_cols <- match(c("KRAS", "NRAS", "HRAS"), mut_hdr)
stopifnot(!any(is.na(ras_cols)))
col_classes <- rep("NULL", length(mut_hdr))
col_classes[1] <- "character"
col_classes[ras_cols] <- "numeric"
mut_df <- read.csv(mut_path, colClasses = col_classes, check.names = FALSE, stringsAsFactors = FALSE)
colnames(mut_df)[1] <- "DepMap_ID"
mut_df$RAS_mut <- (mut_df$KRAS > 0) | (mut_df$NRAS > 0) | (mut_df$HRAS > 0)

# Merge metadata
meta <- merge(sinfo[, c("DepMap_ID", "CCLE_Name", "lineage", "tissue", "has_crispr")],
              mut_df[, c("DepMap_ID", "KRAS", "NRAS", "HRAS", "RAS_mut")],
              by = "DepMap_ID")

# Read RNA-seq counts (cell lines x genes -> transpose to genes x cell lines)
rna_df <- read.csv(rna_path, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
rna_mat <- t(as.matrix(rna_df))
storage.mode(rna_mat) <- "double"
counts_all <- round(rna_mat)
storage.mode(counts_all) <- "integer"
rm(rna_df, rna_mat); gc()
cat(sprintf("Loaded counts_all: %d genes x %d cell lines\n", nrow(counts_all), ncol(counts_all)))

meta <- meta[meta$DepMap_ID %in% colnames(counts_all) & meta$has_crispr, , drop = FALSE]
cat(sprintf("Matched CRISPR+RNAseq+Hotspot cell lines: %d\n", nrow(meta)))

tissues_to_run <- c(
  "LARGE_INTESTINE",
  "LUNG",
  "HAEMATOPOIETIC_AND_LYMPHOID_TISSUE",
  "BILIARY_TRACT",
  "SKIN",
  "ENDOMETRIUM"
)

run_tissue <- function(tname) {
  sub_meta <- meta[meta$tissue == tname, , drop = FALSE]
  sub_meta$ras_status <- factor(ifelse(sub_meta$RAS_mut, "RAS_mut", "WT"), levels = c("WT", "RAS_mut"))
  rownames(sub_meta) <- sub_meta$DepMap_ID
  n_mut <- sum(sub_meta$ras_status == "RAS_mut")
  n_wt  <- sum(sub_meta$ras_status == "WT")
  cat(sprintf("\n================ Tissue: %s (RAS_mut=%d, WT=%d) ================\n", tname, n_mut, n_wt))

  cts <- counts_all[, sub_meta$DepMap_ID, drop = FALSE]
  keep <- rowSums(cts) >= 10L
  cts <- cts[keep, , drop = FALSE]
  cat(sprintf("Genes passing rowSums>=10: %d\n", nrow(cts)))

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = sub_meta, design = ~ ras_status)
  dds <- DESeq(dds)

  coef_name <- "ras_status_RAS_mut_vs_WT"
  res_mle <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # limma-voom
  dge <- calcNormFactors(DGEList(counts = cts))
  dm <- model.matrix(~ ras_status, data = sub_meta)
  v <- voom(dge, dm, plot = FALSE)
  tt_voom <- topTable(eBayes(lmFit(v, dm)), coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- tt_voom[rownames(dds), "logFC"]

  # Wilcoxon AUC on normalized counts
  norm_cts <- counts(dds, normalized = TRUE)
  idx_case <- which(sub_meta$ras_status == "RAS_mut")
  idx_ctrl <- which(sub_meta$ras_status == "WT")
  calc_auc <- function(x) {
    r <- rank(x)
    (sum(r[idx_case]) - length(idx_case) * (length(idx_case) + 1) / 2) / (length(idx_case) * length(idx_ctrl))
  }

  b_lfc <- res_buggy$log2FoldChange
  f_lfc <- res_fixed$log2FoldChange
  m_lfc <- res_mle$log2FoldChange
  padj  <- res_mle$padj
  delta <- f_lfc - b_lfc

  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig   <- valid & !is.na(padj) & (padj < 0.05)
  total_flips_idx <- which(valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0))
  sig_flips_idx   <- which(sig & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0))
  sig_d1_idx      <- which(sig & (abs(delta) >= 1.0))

  # Paper's exact DEG criteria: |log2FC| > 0.58 & padj < 0.05
  deg_buggy <- sig & (abs(b_lfc) > 0.58)
  deg_fixed <- sig & (abs(f_lfc) > 0.58)
  deg_discordant <- sum(deg_buggy != deg_fixed)

  sig_flips_df <- if (length(sig_flips_idx) > 0) {
    ord <- sig_flips_idx[order(-abs(delta[sig_flips_idx]))]
    aucs <- vapply(ord, function(i) calc_auc(norm_cts[i, ]), numeric(1))
    data.frame(
      gene = rownames(dds)[ord],
      baseMean = round(res_mle$baseMean[ord], 2),
      padj = signif(padj[ord], 4),
      mle_lfc = round(m_lfc[ord], 4),
      buggy_lfc = round(b_lfc[ord], 4),
      fixed_lfc = round(f_lfc[ord], 4),
      delta = round(delta[ord], 4),
      replaced = replaced_flag[ord],
      voom_lfc = round(voom_lfc[ord], 4),
      voom_agrees_fixed = sign(voom_lfc[ord]) == sign(f_lfc[ord]),
      wilcox_auc = round(aucs, 4),
      wilcox_agrees_fixed = ((aucs > 0.5) & (f_lfc[ord] > 0)) | ((aucs < 0.5) & (f_lfc[ord] < 0)),
      stringsAsFactors = FALSE
    )
  } else data.frame()

  voom_ag <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilc_ag <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L
  max_d_sig <- if (any(sig)) max(abs(delta[sig]), na.rm = TRUE) else 0

  cat(sprintf(
    "%s: tested=%d | replaced=%d | sig=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | deg_0.58_discord=%d | voom=%d/%d | wilcox=%d/%d\n",
    tname, sum(valid), sum(replaced_flag), sum(sig), length(total_flips_idx), length(sig_flips_idx),
    length(sig_d1_idx), max_d_sig, deg_discordant, voom_ag, nrow(sig_flips_df), wilc_ag, nrow(sig_flips_df)
  ))
  if (nrow(sig_flips_df) > 0) print(head(sig_flips_df, 10))

  list(
    tissue = tname,
    n_ras_mut = n_mut,
    n_wt = n_wt,
    n_genes_tested = sum(valid),
    n_sig = sum(sig),
    n_replaced = sum(replaced_flag),
    n_total_flips = length(total_flips_idx),
    n_sig_flips = length(sig_flips_idx),
    n_sig_delta_ge_1 = length(sig_d1_idx),
    max_abs_delta_sig = round(max_d_sig, 4),
    n_deg_buggy_058 = sum(deg_buggy),
    n_deg_fixed_058 = sum(deg_fixed),
    n_deg_058_discordant = deg_discordant,
    voom_agree_sig_flips = voom_ag,
    wilcox_agree_sig_flips = wilc_ag,
    sig_flips = head(sig_flips_df, 50)
  )
}

results_list <- lapply(tissues_to_run, run_tissue)
names(results_list) <- tissues_to_run

out <- list(
  pmcid = "PMC11511894",
  cohort = "DepMap 21Q1 Public (CCLE_RNAseq_reads + CCLE_mutations_hotspot, Achilles CRISPR-matched)",
  design = "~ ras_status",
  shrinkage = "apeglm",
  tissues = results_list
)

out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_path, "\n")
