#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10243058)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10243058
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10243058
# Paper: Niccolai et al. (2023), Biology of Sex Differences 14:37 (DOI: 10.1186/s13293-023-00523-w)
# Title: "Breast cancer: the first comparative evaluation of oncobiome composition between males and females"
# Data: NCBI GEO GSE212891 (GSE212891_otutable.txt.gz + GSE212891_taxa.txt.gz)
# Design: Unpaired 10M vs 10F across taxonomic ranks (tax_glom equivalent: OTU, Genus, Family, Order, Class, Phylum):
#   1) MH_vs_FH (10 male non-pathological adjacent vs 10 female non-pathological adjacent; Table S1)
#   2) MT_vs_FT (10 male tumor vs 10 female tumor; Table S2)
#   (Paired MT_vs_MH uses ~ patient + tissue -> max cell n=1, immune)
# Method: DESeq2 + lfcShrink(..., type = "apeglm")
# Environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10243058")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10243058_out.json")

cat("=== PMC10243058 Replay: GSE212891 Breast Oncobiome (10M vs 10F) ===\n")
otu_df <- read.delim(gzfile(file.path(data_dir, "GSE212891_otutable.txt.gz")),
                     header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
rownames(otu_df) <- otu_df[[1]]
otu_mat <- as.matrix(otu_df[, -1, drop = FALSE])
storage.mode(otu_mat) <- "integer"

taxa_df <- read.delim(gzfile(file.path(data_dir, "GSE212891_taxa.txt.gz")),
                      header = FALSE, stringsAsFactors = FALSE)
colnames(taxa_df) <- c("OTU", "taxonomy")
rownames(taxa_df) <- taxa_df$OTU
tax_split <- strsplit(taxa_df[rownames(otu_mat), "taxonomy"], ";")
ranks <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus")
tax_mat <- do.call(rbind, lapply(tax_split, function(x) {
  out <- rep(NA_character_, 6)
  n <- min(length(x), 6)
  if (n > 0) out[seq_len(n)] <- trimws(x[seq_len(n)])
  out
}))
colnames(tax_mat) <- ranks
rownames(tax_mat) <- rownames(otu_mat)

# Drop PC control column; keep the 40 breast tissue samples (01..10 FH/FT/MH/MT)
tissue_cols <- grep("^[0-9]{2}(FH|FT|MH|MT)$", colnames(otu_mat), value = TRUE)
otu_mat <- otu_mat[, tissue_cols, drop = FALSE]
cat("Loaded OTU matrix:", nrow(otu_mat), "OTUs x", ncol(otu_mat), "tissue samples\n")

# Aggregate counts at each taxonomic rank (exact phyloseq::tax_glom equivalent)
glom_matrix <- function(mat, tax_m, rank_name) {
  if (rank_name == "OTU") return(mat)
  col_idx <- match(rank_name, colnames(tax_m))
  # Build full lineage key up to rank_name to avoid collapsing distinct clades with identical leaf labels,
  # while excluding NA/empty labels as phyloseq::tax_glom(..., NArm=TRUE) does
  leaf <- tax_m[, col_idx]
  keep <- !is.na(leaf) & nzchar(leaf)
  sub_m <- mat[keep, , drop = FALSE]
  sub_t <- tax_m[keep, seq_len(col_idx), drop = FALSE]
  key <- apply(sub_t, 1, paste, collapse = ";")
  agg <- rowsum(sub_m, group = key, reorder = TRUE)
  storage.mode(agg) <- "integer"
  # Use leaf name (disambiguated if duplicated)
  leaf_u <- sapply(strsplit(rownames(agg), ";"), function(z) z[length(z)])
  if (any(duplicated(leaf_u))) {
    leaf_u <- make.unique(leaf_u, sep = "_")
  }
  rownames(agg) <- leaf_u
  agg
}

calc_wilcox_auc <- function(vals, idx_case, idx_ctrl) {
  x <- vals[idx_case]; y <- vals[idx_ctrl]
  r <- rank(c(x, y))
  n1 <- length(x); n0 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_contrast_rank <- function(mat_full, case_sfx, ctrl_sfx, label, sf_mode = "auto") {
  cols_case <- grep(paste0(case_sfx, "$"), colnames(mat_full), value = TRUE)
  cols_ctrl <- grep(paste0(ctrl_sfx, "$"), colnames(mat_full), value = TRUE)
  sub_m <- mat_full[, c(cols_ctrl, cols_case), drop = FALSE]
  sub_m <- sub_m[rowSums(sub_m) > 0, , drop = FALSE]
  col_df <- data.frame(
    group = factor(c(rep(ctrl_sfx, length(cols_ctrl)), rep(case_sfx, length(cols_case))),
                   levels = c(ctrl_sfx, case_sfx)),
    row.names = colnames(sub_m)
  )
  dds <- DESeqDataSetFromMatrix(countData = sub_m, colData = col_df, design = ~ group)
  sf_used <- "ratio"
  if (sf_mode == "poscounts") {
    dds <- DESeq(dds, sfType = "poscounts", quiet = TRUE)
    sf_used <- "poscounts"
  } else {
    dds <- tryCatch({
      DESeq(dds, quiet = TRUE)
    }, error = function(e) {
      sf_used <<- "poscounts"
      DESeq(dds, sfType = "poscounts", quiet = TRUE)
    })
  }
  coef_name <- paste0("group_", case_sfx, "_vs_", ctrl_sfx)
  res_mle <- results(dds, name = coef_name)
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  rep_flag <- rowSums(raw_c != rep_c) > 0

  # limma-voom comparator
  dge <- tryCatch(calcNormFactors(DGEList(counts = sub_m)), error = function(e) DGEList(counts = sub_m))
  mm <- model.matrix(~ group, data = col_df)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_lfc <- fit$coefficients[rownames(dds), paste0("group", case_sfx)]

  # Wilcoxon AUC
  norm_c <- counts(dds, normalized = TRUE)
  idx_case <- which(col_df$group == case_sfx)
  idx_ctrl <- which(col_df$group == ctrl_sfx)

  padj <- res_bug$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_mle <- res_mle$log2FoldChange
  delta <- lfc_fix - lfc_bug
  abs_delta <- abs(delta)

  tested <- !is.na(padj)
  sig05 <- tested & (padj < 0.05)
  flips_all <- tested & !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & !is.na(abs_delta) & (abs_delta >= 1)

  sig_flip_idx <- which(flips_sig)
  voom_fix <- 0L; wilcox_fix <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (k in seq_along(ord)) {
      j <- ord[k]
      g <- rownames(dds)[j]
      vl <- unname(voom_lfc[g])
      auc <- calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl)
      if (!is.na(vl) && sign(vl) == sign(lfc_fix[j])) voom_fix <- voom_fix + 1L
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (ws == sign(lfc_fix[j])) wilcox_fix <- wilcox_fix + 1L
      top_flips[[length(top_flips) + 1]] <- list(
        taxon = g, baseMean = unname(res_mle$baseMean[j]), padj = unname(padj[j]),
        mle_lfc = unname(lfc_mle[j]), lfc_buggy = unname(lfc_bug[j]),
        lfc_fixed = unname(lfc_fix[j]), abs_delta = unname(abs_delta[j]),
        voom_lfc = vl, wilcox_auc = auc
      )
    }
  }

  sig_idx <- which(sig05)
  max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0

  # Save published marker checks for Genus MH vs FH
  pub_check <- list()
  for (mk in c("Bacteroides", "Peptoniphilus", "Clavibacter", "Comamonas", "Neisseria", "Veillonella", "Haemophilus", "Acinetobacter", "Actinomyces", "Prevotella", "Halomonas")) {
    if (mk %in% rownames(dds)) {
      j <- match(mk, rownames(dds))
      pub_check[[mk]] <- list(padj = unname(padj[j]), lfc_buggy = unname(lfc_bug[j]), lfc_fixed = unname(lfc_fix[j]), replaced = isTRUE(rep_flag[j]))
    }
  }

  cat(sprintf("%-22s | sf=%-9s features=%4d tested=%4d sig05=%3d repl=%3d flips=%3d sig_flips=%2d sig_d1=%2d maxD_sig=%.4f | voom=%d/%d auc=%d/%d\n",
              label, sf_used, nrow(dds), sum(tested), sum(sig05), sum(rep_flag),
              sum(flips_all), length(sig_flip_idx), sum(sig_d1), max_d_sig,
              voom_fix, length(sig_flip_idx), wilcox_fix, length(sig_flip_idx)))

  list(
    label = label,
    sf_type = sf_used,
    n_features = nrow(dds),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced = sum(rep_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_all = max_d_all,
    max_abs_delta_sig = max_d_sig,
    voom_fixed = voom_fix,
    voom_total = length(sig_flip_idx),
    wilcox_fixed = wilcox_fix,
    wilcox_total = length(sig_flip_idx),
    top_sig_flips = top_flips,
    pub_markers = pub_check
  )
}

results_all <- list()
for (rk in c("Genus", "Family", "Order", "Class", "Phylum", "OTU")) {
  gm <- glom_matrix(otu_mat, tax_mat, rk)
  results_all[[paste0("MH_vs_FH_", rk)]] <- run_contrast_rank(gm, "MH", "FH", paste0("MH_vs_FH_", rk))
  results_all[[paste0("MT_vs_FT_", rk)]] <- run_contrast_rank(gm, "MT", "FT", paste0("MT_vs_FT_", rk))
}

out <- list(
  pmcid = "PMC10243058",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_otus_raw = nrow(otu_mat),
  n_samples = ncol(otu_mat),
  results = results_all
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Wrote:", out_json, "\n")
