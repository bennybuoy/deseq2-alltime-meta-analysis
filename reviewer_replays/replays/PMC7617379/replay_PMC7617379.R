#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7617379)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7617379
# ---------------------------------------------------------------------------
# Standalone replay script for PMC7617379 (Cancer Research, 2025; doi:10.1158/0008-5472.CAN-24-2330)
# Datasets: GSE263080 (KPC organoids & PSCs, n=44) and GSE263081 (KvPC organoids & PSCs, n=35)
# Pipeline in paper: Salmon v1.4.0 (Ensembl GRCm39 release 109) -> tximport -> DESeq2 -> lfcShrink (Zhu et al. 2019 = apeglm)
# Tests default buggy lfcShrink (unreplaced counts, ❌) vs fixed lfcShrink (replaced counts, ✅).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7617379")
out_json <- file.path(data_dir, "replay_PMC7617379_summary.json")

calc_wilcox_auc <- function(x_case, x_ctrl) {
  # P(case > ctrl) + 0.5 * P(case == ctrl); >0.5 means case > ctrl (positive LFC)
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case)
  n0 <- length(x_ctrl)
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_contrast <- function(label, gse, counts_mat, lengths_mat, gene_names, sub_meta, prefilter_min_count = 0L) {
  cat(sprintf("\n================ %s (%s) ================\n", label, gse))
  samps <- sub_meta$gsm
  cts <- counts_mat[, samps, drop = FALSE]
  lens <- lengths_mat[, samps, drop = FALSE]

  # Keep genes with positive total counts (or optional standard DESeq2 prefilter >= min_count in >= smallest group)
  if (prefilter_min_count > 0L) {
    min_grp <- min(table(sub_meta$cell_line))
    keep <- rowSums(round(cts) >= prefilter_min_count) >= min_grp & apply(lens, 1, function(z) all(z > 0))
  } else {
    keep <- rowSums(round(cts)) > 0 & apply(lens, 1, function(z) all(z > 0))
  }
  cts <- cts[keep, , drop = FALSE]
  lens <- lens[keep, , drop = FALSE]
  gnames <- gene_names[rownames(cts)]

  coldata <- data.frame(
    condition = factor(sub_meta$cell_line, levels = c("WT", "KO")),
    row.names = samps
  )
  cell_counts <- as.list(table(coldata$condition))
  cat("Cell counts:", paste(names(cell_counts), unlist(cell_counts), sep = "=", collapse = ", "), "\n")

  txi <- list(counts = cts, length = lens, countsFromAbundance = "no")
  dds <- suppressMessages(DESeqDataSetFromTximport(txi, colData = coldata, design = ~ condition))
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))

  has_replace <- "replaceCounts" %in% assayNames(dds)
  n_replaced <- sum(mcols(dds)$replace, na.rm = TRUE)
  cat(sprintf("Expressed genes: %d | replaceCounts present: %s | n_replaced: %d\n",
              nrow(dds), has_replace, n_replaced))

  res_mle <- results(dds, name = "condition_KO_vs_WT")
  res_bug <- suppressMessages(lfcShrink(dds, coef = "condition_KO_vs_WT", type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if (has_replace) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = "condition_KO_vs_WT", type = "apeglm", quiet = TRUE))

  # Verify normalizationFactors preserved
  stopifnot(all.equal(normalizationFactors(dds), normalizationFactors(dds_rep)) == TRUE)

  padj <- res_bug$padj
  pval <- res_bug$pvalue
  lfc_mle <- res_mle$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  delta <- lfc_bug - lfc_fix
  abs_delta <- abs(delta)

  n_genes_non_na_p <- sum(!is.na(pval))
  n_genes_tested <- sum(!is.na(padj))
  sig_idx <- which(!is.na(padj) & padj < 0.05)

  flip_mask <- !is.na(lfc_bug) & !is.na(lfc_fix) &
    (lfc_bug * lfc_fix < 0)
  sig_flip_idx <- intersect(which(flip_mask), sig_idx)
  sig_d1_idx <- intersect(which(!is.na(abs_delta) & abs_delta >= 1), sig_idx)
  sig_d05_idx <- intersect(which(!is.na(abs_delta) & abs_delta >= 0.5), sig_idx)

  max_abs_delta_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0
  max_abs_delta_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0

  # limma-voom on same rounded integer counts (and same expressed gene set)
  int_cts <- round(cts)
  mode(int_cts) <- "integer"
  # Filter very low counts for voom stability only if needed? Keep all expressed genes with rowSums>=10 for clean voom fit, or all expressed
  design_mat <- model.matrix(~ condition, data = coldata)
  v <- voom(int_cts, design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  limma_lfc <- fit$coefficients[, "conditionKO"]
  limma_p <- fit$p.value[, "conditionKO"]
  limma_padj <- p.adjust(limma_p, method = "BH")

  # Wilcoxon AUC on counts(dds, normalized = TRUE) (original unreplaced normalized counts)
  norm_cts <- counts(dds, normalized = TRUE)
  ko_cols <- which(coldata$condition == "KO")
  wt_cols <- which(coldata$condition == "WT")

  inspect_idx <- sort(unique(c(sig_flip_idx, sig_d1_idx)))
  # Also inspect top 5 largest |delta| among sig genes
  if (length(sig_idx) > 0) {
    top_sig <- sig_idx[order(abs_delta[sig_idx], decreasing = TRUE)[seq_len(min(5, length(sig_idx)))]]
    inspect_idx <- sort(unique(c(inspect_idx, top_sig)))
  }

  gene_details <- list()
  limma_agree_fix_flips <- 0L
  limma_agree_bug_flips <- 0L
  wilcox_agree_fix_flips <- 0L
  wilcox_agree_bug_flips <- 0L
  wilcox_tied_flips <- 0L

  for (idx in inspect_idx) {
    gid <- rownames(dds)[idx]
    gn <- unname(gnames[gid])
    auc <- calc_wilcox_auc(norm_cts[idx, ko_cols], norm_cts[idx, wt_cols])
    llfc <- unname(limma_lfc[idx])
    is_flip <- idx %in% sig_flip_idx
    if (is_flip) {
      if (sign(llfc) == sign(lfc_fix[idx])) limma_agree_fix_flips <- limma_agree_fix_flips + 1L
      else if (sign(llfc) == sign(lfc_bug[idx])) limma_agree_bug_flips <- limma_agree_bug_flips + 1L

      w_sign <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (w_sign == sign(lfc_fix[idx])) wilcox_agree_fix_flips <- wilcox_agree_fix_flips + 1L
      else if (w_sign == sign(lfc_bug[idx])) wilcox_agree_bug_flips <- wilcox_agree_bug_flips + 1L
      else wilcox_tied_flips <- wilcox_tied_flips + 1L
    }
    gene_details[[length(gene_details) + 1]] <- list(
      gene_id = gid,
      gene_name = gn,
      replaced = isTRUE(mcols(dds)$replace[idx]),
      is_sig_flip = is_flip,
      baseMean = unname(res_bug$baseMean[idx]),
      pvalue = unname(pval[idx]),
      padj = unname(padj[idx]),
      lfc_mle_replaced = unname(lfc_mle[idx]),
      lfc_bug_apeglm = unname(lfc_bug[idx]),
      lfc_fix_apeglm = unname(lfc_fix[idx]),
      delta_bug_minus_fix = unname(delta[idx]),
      abs_delta = unname(abs_delta[idx]),
      limma_voom_lfc = llfc,
      limma_voom_padj = unname(limma_padj[idx]),
      wilcox_auc_norm = auc,
      limma_agrees_with = if (sign(llfc) == sign(lfc_fix[idx])) "fixed" else if (sign(llfc) == sign(lfc_bug[idx])) "buggy" else "neither",
      wilcox_agrees_with = if ((auc > 0.5 && lfc_fix[idx] > 0) || (auc < 0.5 && lfc_fix[idx] < 0)) "fixed" else if ((auc > 0.5 && lfc_bug[idx] > 0) || (auc < 0.5 && lfc_bug[idx] < 0)) "buggy" else "tie",
      ko_raw_counts = as.numeric(int_cts[idx, ko_cols]),
      wt_raw_counts = as.numeric(int_cts[idx, wt_cols]),
      ko_norm_counts = round(as.numeric(norm_cts[idx, ko_cols]), 2),
      wt_norm_counts = round(as.numeric(norm_cts[idx, wt_cols]), 2)
    )
  }

  cat(sprintf("n_genes_tested (non-NA padj)=%d | n_sig (padj<0.05)=%d | n_replaced=%d\n",
              n_genes_tested, length(sig_idx), n_replaced))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | n_sig_delta_ge_0.5=%d\n",
              sum(flip_mask), length(sig_flip_idx), length(sig_d1_idx), length(sig_d05_idx)))
  cat(sprintf("max_abs_delta_all=%.4f | max_abs_delta_sig=%.4f\n", max_abs_delta_all, max_abs_delta_sig))
  if (length(sig_flip_idx) > 0) {
    cat(sprintf("Sig-flip agreement -> limma-voom: %d/%d fixed, %d/%d buggy | Wilcoxon AUC: %d/%d fixed, %d/%d buggy, %d ties\n",
                limma_agree_fix_flips, length(sig_flip_idx), limma_agree_bug_flips, length(sig_flip_idx),
                wilcox_agree_fix_flips, length(sig_flip_idx), wilcox_agree_bug_flips, length(sig_flip_idx), wilcox_tied_flips))
    cat("Significant sign-flipped genes:\n")
    for (gd in gene_details) {
      if (gd$is_sig_flip) {
        cat(sprintf("  %s (%s): padj=%.3g | MLE=%.3f | bug(X)=%.3f | fix(OK)=%.3f | |d|=%.3f | limma=%.3f | AUC=%.3f\n",
                    gd$gene_name, gd$gene_id, gd$padj, gd$lfc_mle_replaced, gd$lfc_bug_apeglm,
                    gd$lfc_fix_apeglm, gd$abs_delta, gd$limma_voom_lfc, gd$wilcox_auc_norm))
      }
    }
  } else if (length(sig_d1_idx) > 0) {
    cat("Significant |delta|>=1 genes (no sign flip):\n")
    for (gd in gene_details) {
      if (gd$abs_delta >= 1) {
        cat(sprintf("  %s (%s): padj=%.3g | MLE=%.3f | bug(X)=%.3f | fix(OK)=%.3f | |d|=%.3f | limma=%.3f | AUC=%.3f\n",
                    gd$gene_name, gd$gene_id, gd$padj, gd$lfc_mle_replaced, gd$lfc_bug_apeglm,
                    gd$lfc_fix_apeglm, gd$abs_delta, gd$limma_voom_lfc, gd$wilcox_auc_norm))
      }
    }
  }

  list(
    contrast = label,
    gse = gse,
    design = "~ condition",
    coef = "condition_KO_vs_WT",
    shrinkage_type = "apeglm",
    cell_counts = cell_counts,
    n_samples = nrow(coldata),
    n_genes_expressed = nrow(dds),
    n_genes_non_na_pvalue = n_genes_non_na_p,
    n_genes_tested = n_genes_tested,
    n_sig_padj_lt_0_05 = length(sig_idx),
    replaceCounts_present = has_replace,
    n_replaced = n_replaced,
    n_total_flips = sum(flip_mask),
    n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = length(sig_d1_idx),
    n_sig_delta_ge_0_5 = length(sig_d05_idx),
    max_abs_delta_all = max_abs_delta_all,
    max_abs_delta_sig = max_abs_delta_sig,
    sig_flip_comparator_agreement = list(
      limma_voom_agrees_fixed = limma_agree_fix_flips,
      limma_voom_agrees_buggy = limma_agree_bug_flips,
      wilcoxon_auc_agrees_fixed = wilcox_agree_fix_flips,
      wilcoxon_auc_agrees_buggy = wilcox_agree_bug_flips,
      wilcoxon_auc_ties = wilcox_tied_flips
    ),
    highlighted_genes = gene_details
  )
}

load_gse <- function(gse) {
  meta <- read.csv(file.path(data_dir, sprintf("%s_metadata.csv", gse)), stringsAsFactors = FALSE)
  cts_df <- read.table(file.path(data_dir, sprintf("%s_gene_counts.tsv", gse)),
                       header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  len_df <- read.table(file.path(data_dir, sprintf("%s_gene_lengths.tsv", gse)),
                       header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  gnames <- setNames(cts_df$gene_name, cts_df$gene_id)
  cts_mat <- as.matrix(cts_df[, -(1:2)])
  rownames(cts_mat) <- cts_df$gene_id
  len_mat <- as.matrix(len_df[, -1])
  rownames(len_mat) <- len_df$gene_id
  list(meta = meta, counts = cts_mat, lengths = len_mat, gene_names = gnames)
}

g80 <- load_gse("GSE263080")
g81 <- load_gse("GSE263081")

results_list <- list()

results_list[["GSE263080_KPC_Fibroblast_Coculture"]] <- run_contrast(
  "KPC_Fibroblast_Coculture_KO_vs_WT", "GSE263080",
  g80$counts, g80$lengths, g80$gene_names,
  subset(g80$meta, cell_type == "Fibroblast" & treatment == "Coculture")
)

results_list[["GSE263080_KPC_Organoid_Coculture"]] <- run_contrast(
  "KPC_Organoid_Coculture_KO_vs_WT", "GSE263080",
  g80$counts, g80$lengths, g80$gene_names,
  subset(g80$meta, cell_type == "Organoid" & treatment == "Coculture")
)

results_list[["GSE263080_KPC_Organoid_Monoculture"]] <- run_contrast(
  "KPC_Organoid_Monoculture_KO_vs_WT", "GSE263080",
  g80$counts, g80$lengths, g80$gene_names,
  subset(g80$meta, cell_type == "Organoid" & treatment == "Monoculture")
)

# Sensitivity: standard DESeq2 vignette prefilter (rowSums(counts >= 10) >= smallest group size = 4)
results_list[["GSE263080_KPC_Organoid_Monoculture_prefilter10"]] <- run_contrast(
  "KPC_Organoid_Monoculture_KO_vs_WT_prefilter10", "GSE263080",
  g80$counts, g80$lengths, g80$gene_names,
  subset(g80$meta, cell_type == "Organoid" & treatment == "Monoculture"),
  prefilter_min_count = 10L
)

# Check published paper marker genes (Fig 5B: Il1a upregulated in KPC Smad4-KO organoids; Smad4 downregulated)
check_markers <- function(gdata, label, ct, tr) {
  sub <- subset(gdata$meta, cell_type == ct & treatment == tr)
  samps <- sub$gsm
  cts <- gdata$counts[, samps, drop = FALSE]
  lens <- gdata$lengths[, samps, drop = FALSE]
  keep <- rowSums(round(cts)) > 0 & apply(lens, 1, function(z) all(z > 0))
  coldata <- data.frame(condition = factor(sub$cell_line, levels = c("WT", "KO")), row.names = samps)
  dds <- suppressMessages(DESeq(DESeqDataSetFromTximport(
    list(counts = cts[keep, ], length = lens[keep, ], countsFromAbundance = "no"),
    colData = coldata, design = ~ condition
  ), quiet = TRUE))
  res <- results(dds, name = "condition_KO_vs_WT")
  out <- list()
  for (mk in c("Smad4", "Il1a")) {
    gid <- names(gdata$gene_names)[which(gdata$gene_names == mk)[1]]
    if (!is.na(gid) && gid %in% rownames(res)) {
      out[[mk]] <- list(gene_id = gid, lfc_mle = unname(res[gid, "log2FoldChange"]), padj = unname(res[gid, "padj"]))
    }
  }
  cat(sprintf("Marker check [%s]: Smad4 LFC=%.3f (padj=%.3g), Il1a LFC=%.3f (padj=%.3g)\n",
              label, out$Smad4$lfc_mle, out$Smad4$padj, out$Il1a$lfc_mle, out$Il1a$padj))
  out
}

results_list[["published_marker_checks"]] <- list(
  KPC_Organoid_Monoculture = check_markers(g80, "KPC_Organoid_Monoculture", "Organoid", "Monoculture"),
  KPC_Organoid_Coculture = check_markers(g80, "KPC_Organoid_Coculture", "Organoid", "Coculture")
)

results_list[["GSE263081_KvPC_Fibroblast_Coculture"]] <- run_contrast(
  "KvPC_Fibroblast_Coculture_KO_vs_WT", "GSE263081",
  g81$counts, g81$lengths, g81$gene_names,
  subset(g81$meta, cell_type == "Fibroblast" & treatment == "Coculture")
)

results_list[["GSE263081_KvPC_Organoid_Coculture"]] <- run_contrast(
  "KvPC_Organoid_Coculture_KO_vs_WT", "GSE263081",
  g81$counts, g81$lengths, g81$gene_names,
  subset(g81$meta, cell_type == "Organoid" & treatment == "Coculture")
)

results_list[["GSE263081_KvPC_Organoid_Monoculture"]] <- run_contrast(
  "KvPC_Organoid_Monoculture_KO_vs_WT", "GSE263081",
  g81$counts, g81$lengths, g81$gene_names,
  subset(g81$meta, cell_type == "Organoid" & treatment == "Monoculture")
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(results_list, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved summary to:", out_json, "\n")
