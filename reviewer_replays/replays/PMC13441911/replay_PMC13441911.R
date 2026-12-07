#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13441911)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13441911
# ---------------------------------------------------------------------------
# Standalone replay script for PMC13441911 (Nature 2026, 10.1038/s41586-026-10679-1)
# Data: GEO GSE328363_cx_p4_diet_seurat_RNA_assay.rds (P4 cortex snMultiome, 56,260 nuclei, 69 mice, 12 genotypes)
# Exact author pipeline from git.ista.ac.at/research-sofware/mouseome R/_utility_functions_analysis_DE.R:
#   - Pseudobulk sum per (sample, genotype, sex) within final_annotation cell-type cluster
#   - Remove mitochondrial genes (^mt-)
#   - Expression filter (pooled sexes): rowSums(pb > 30) >= 2
#   - DESeq2_per_cluster_muts (Methods comparison types 2 & 3):
#       (3) WT vs all mutants collectively (~ sex + genotype, N=69: 6 WT vs 63 mutants; M/F mutants cells n>=30 >= 7)
#       (2) Single mutant vs all other mutants excluding WT (~ sex + genotype, N=63: 6 mut vs 57 other mutants; M/F cells n>=27 >= 7)
#   - DESeq(dds, test = "Wald", fitType = "local") + lfcShrink(dds, res, type = "apeglm", coef = ...)
# Usage: Rscript replay_PMC13441911.R [data_dir]

suppressPackageStartupMessages({
  library(Matrix)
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
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13441911")
}

rds_path <- file.path(data_dir, "GSE328363_cx_p4_diet_seurat_RNA_assay.rds")
stopifnot(file.exists(rds_path))

cat("Loading GSE328363_cx_p4_diet_seurat_RNA_assay.rds via pure base-R attr()...\n")
sr <- readRDS(rds_path)
meta <- attr(sr, "meta.data")
cts_sparse <- attr(attr(sr, "assays")[["RNA"]], "counts")
rm(sr); gc()

cat(sprintf("Loaded %d genes x %d cells\n", nrow(cts_sparse), ncol(cts_sparse)))
meta$genotype_clean <- sub("[ ]*[-+/y]+$", "", as.character(meta$genotype))
cat("Cleaned genotypes:", paste(sort(unique(meta$genotype_clean)), collapse = ", "), "\n")
meta$sample <- as.character(meta$sample)
meta$sex <- as.character(meta$sex)
meta$final_annotation <- as.character(meta$final_annotation)

# Remove mitochondrial genes (mouse ^mt-)
non_mt <- !grepl("^mt-", rownames(cts_sparse), ignore.case = TRUE)
cat(sprintf("Removing %d mitochondrial genes\n", sum(!non_mt)))
cts_sparse <- cts_sparse[non_mt, , drop = FALSE]

# Helper: fast pseudobulk aggregation for one cell type (matches Libra::to_pseudobulk sums)
make_pseudobulk <- function(ct_name, min_cells = 30L) {
  idx <- which(meta$final_annotation == ct_name)
  sub_meta <- meta[idx, c("sample", "genotype_clean", "sex"), drop = FALSE]
  samps <- unique(sub_meta$sample)
  # Count cells per sample & drop samples with 0 cells
  cell_counts <- table(sub_meta$sample)
  # Check Libra min_cells per genotype (sum of cells per genotype >= min_cells)
  gt_counts <- table(sub_meta$genotype_clean)
  cat(sprintf("Celltype '%s': %d total cells across %d samples (min genotype cells = %d)\n",
              ct_name, length(idx), length(samps), min(gt_counts)))
  s_factor <- factor(sub_meta$sample, levels = samps)
  mm <- sparse.model.matrix(~ 0 + s_factor)
  colnames(mm) <- samps
  pb <- as.matrix(cts_sparse[, idx, drop = FALSE] %*% mm)
  storage.mode(pb) <- "integer"
  # Sample-level metadata
  smeta <- unique(sub_meta[, c("sample", "genotype_clean", "sex")])
  rownames(smeta) <- smeta$sample
  smeta <- smeta[samps, , drop = FALSE]
  smeta$n_cells <- as.integer(cell_counts[samps])
  list(pb = pb, meta = smeta)
}

run_mut_vs_others <- function(ct_name, target_gt, pb_obj) {
  pb <- pb_obj$pb
  smeta <- pb_obj$meta

  # Author filter: rowSums(pb > 30) >= 2 (pooled sexes)
  keep <- rowSums(pb > 30L) >= 2L
  pb <- pb[keep, , drop = FALSE]

  # Author DESeq2_per_cluster_muts subsetting:
  # WT vs all mutants; or single mutant vs all other mutants (excluding WT)
  if (target_gt == "WT") {
    cmeta <- smeta
  } else {
    cmeta <- smeta[smeta$genotype_clean != "WT", , drop = FALSE]
  }
  cpb <- pb[, cmeta$sample, drop = FALSE]
  cmeta$grp <- ifelse(cmeta$genotype_clean == target_gt, target_gt, "mutants")
  cmeta$grp <- factor(cmeta$grp, levels = c("mutants", target_gt))
  cmeta$sex <- factor(cmeta$sex, levels = c("M", "F"))

  label <- sprintf("%s__%s_vs_mutants", gsub("[^A-Za-z0-9]+", "_", ct_name), target_gt)
  n_tgt <- sum(cmeta$grp == target_gt)
  n_oth <- sum(cmeta$grp == "mutants")
  cell_tab <- table(cmeta$sex, cmeta$grp)
  cat(sprintf("\n--- %s | %s=%d vs mutants=%d (cells: M=%d/%d, F=%d/%d) | genes=%d ---\n",
              label, target_gt, n_tgt, n_oth,
              cell_tab["M", target_gt], cell_tab["M", "mutants"],
              cell_tab["F", target_gt], cell_tab["F", "mutants"], nrow(cpb)))

  dds <- DESeqDataSetFromMatrix(countData = cpb, colData = cmeta, design = ~ sex + grp)
  dds <- DESeq(dds, test = "Wald", fitType = "local", quiet = TRUE)

  coef_name <- paste0("grp_", target_gt, "_vs_mutants")
  stopifnot(coef_name %in% resultsNames(dds))

  res_mle <- results(dds, name = coef_name, alpha = 0.05)
  res_buggy <- lfcShrink(dds = dds, res = res_mle, type = "apeglm", coef = coef_name, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds = dds_rep, res = res_mle, type = "apeglm", coef = coef_name, quiet = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # limma-voom (~ sex + grp)
  dge <- calcNormFactors(DGEList(counts = cpb))
  dm <- model.matrix(~ sex + grp, data = cmeta)
  v <- voom(dge, dm, plot = FALSE)
  tt_voom <- topTable(eBayes(lmFit(v, dm)), coef = ncol(dm), number = Inf, sort.by = "none")
  voom_lfc <- tt_voom[rownames(dds), "logFC"]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cts <- counts(dds, normalized = TRUE)
  idx_case <- which(cmeta$grp == target_gt)
  idx_ctrl <- which(cmeta$grp == "mutants")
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
  max_d_all <- if (any(valid)) max(abs(delta[valid]), na.rm = TRUE) else 0

  cat(sprintf(
    "  tested=%d | replaced=%d | sig=%d | tot_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f | voom=%d/%d | wilcox=%d/%d\n",
    sum(valid), sum(replaced_flag), sum(sig), length(total_flips_idx), length(sig_flips_idx),
    length(sig_d1_idx), max_d_sig, max_d_all, voom_ag, nrow(sig_flips_df), wilc_ag, nrow(sig_flips_df)
  ))
  if (nrow(sig_flips_df) > 0) print(head(sig_flips_df, 10))

  top_sig_delta_idx <- which(sig & abs(delta) > 0.05)
  top_sig_deltas_df <- if (length(top_sig_delta_idx) > 0) {
    ord <- head(top_sig_delta_idx[order(-abs(delta[top_sig_delta_idx]))], 10)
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
      stringsAsFactors = FALSE
    )
  } else data.frame()

  list(
    label = label,
    cell_type = ct_name,
    target_genotype = target_gt,
    n_target = n_tgt,
    n_mutants = n_oth,
    n_genes_tested = sum(valid),
    n_sig = sum(sig),
    n_replaced = sum(replaced_flag),
    n_total_flips = length(total_flips_idx),
    n_sig_flips = length(sig_flips_idx),
    n_sig_delta_ge_1 = length(sig_d1_idx),
    max_abs_delta_sig = round(max_d_sig, 4),
    max_abs_delta_all = round(max_d_all, 4),
    voom_agree_sig_flips = voom_ag,
    wilcox_agree_sig_flips = wilc_ag,
    sig_flips = head(sig_flips_df, 50),
    top_sig_deltas = top_sig_deltas_df
  )
}

cell_types <- c("Layer II/IV", "Layer V/VI DLCPN", "Layer V/VI CThPN", "Astrocytes (immature)", "Int MGE (Sst)", "OPCs")
pb_cache <- lapply(setNames(cell_types, cell_types), make_pseudobulk)

results_list <- list()
# Comparison type (3): WT vs all mutants across all 6 flagship cell types
for (ct in cell_types) {
  r <- run_mut_vs_others(ct, "WT", pb_cache[[ct]])
  results_list[[r$label]] <- r
}
# Comparison type (2): All 10 dual-sex single mutants vs all other mutants in top 3 cortical excitatory layers
all_dual_sex_muts <- c("Ash1l", "Bckdk", "Cul3", "Hnrnpu", "Kdm6b", "Kmt5b", "Setd5", "Trip12", "Usp7", "Wac")
for (ct in c("Layer II/IV", "Layer V/VI DLCPN", "Layer V/VI CThPN")) {
  for (gt in all_dual_sex_muts) {
    r <- run_mut_vs_others(ct, gt, pb_cache[[ct]])
    results_list[[r$label]] <- r
  }
}

out <- list(
  pmcid = "PMC13441911",
  cohort = "GEO GSE328363 P4 cortex snMultiome pseudobulk (56,260 nuclei, 69 mice, 12 genotypes)",
  design = "~ sex + genotype (DESeq2_per_cluster_muts, fitType='local')",
  shrinkage = "apeglm",
  contrasts = results_list
)

out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_path, "\n")
