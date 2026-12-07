#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12403600)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12403600
# ---------------------------------------------------------------------------
# Standalone replay script for PMC12403600
# Pizzagalli et al., Mobile DNA (2025-09-02), DOI: 10.1186/s13100-025-00370-z
# "Transposable element dynamics in glioblastoma stem cells: insights from locus-specific quantification"
#
# Data: GEO GSE119834 / SRA SRP161553 (42 patient-derived glioblastoma stem cells, GSCs)
#   - Raw gene-level RNA-seq counts from recount3 (SRP161553 GENCODE v26; fragment counts = round(bp_sum / avg_mapped_len))
#   - Exact TE-defined Cluster assignments (Cluster1 n=26, Cluster2 n=16) extracted from
#     published Supplementary Material 1 (13100_2025_370_MOESM1_ESM.pdf, Supp Fig 1B & 2B).
# Design: ~ cluster (Cluster2 vs Cluster1; purely categorical, n=26 vs n=16, both >= 7)
# Shrinkage: DESeq2 lfcShrink(..., coef="cluster_Cluster2_vs_Cluster1", type="apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(BiocParallel)
  library(jsonlite)
})

register(MulticoreParam(workers = 2))

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12403600")
out_json <- file.path(base_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Load exact 42-sample cluster table (Cluster1 n=26, Cluster2 n=16)
cl <- read.delim(file.path(base_dir, "pmc12403600_clusters.tsv"), stringsAsFactors = FALSE)
stopifnot(nrow(cl) == 42)
cat("Cluster counts:\n")
print(table(cl$cluster))

# 2. Load recount3 metadata & QC for SRP161553 (GSE119834)
sra <- read.delim(gzfile(file.path(base_dir, "sra.sra.SRP161553.MD.gz")), stringsAsFactors = FALSE)
qc  <- read.delim(gzfile(file.path(base_dir, "sra.recount_qc.SRP161553.MD.gz")), stringsAsFactors = FALSE)

sra$gsc_id <- sub("^GSM\\d+:\\s+(GSC\\d+)\\s+\\[.*$", "\\1", sra$experiment_title)
sra_gsc <- sra[sra$gsc_id %in% cl$gsc_id, ]
stopifnot(nrow(sra_gsc) == 42)

meta <- merge(cl, sra_gsc[, c("external_id", "gsc_id", "experiment_title", "library_layout")], by = "gsc_id")
meta <- merge(meta, qc[, c("external_id", "star.average_mapped_length", "star.average_input_read_length")], by = "external_id")
meta <- meta[order(meta$gsc_id), ]
rownames(meta) <- meta$external_id
meta$cluster <- factor(meta$cluster, levels = c("Cluster1", "Cluster2"))

# 3. Load recount3 gene base-pair sums & convert to integer fragment read counts
gs <- read.delim(gzfile(file.path(base_dir, "sra.gene_sums.SRP161553.G026.gz")),
                 skip = 2, check.names = FALSE, stringsAsFactors = FALSE)
rownames(gs) <- gs$gene_id
mat_bp <- as.matrix(gs[, meta$external_id, drop = FALSE])
# Paired-end libraries: star.average_mapped_length is combined mapped bases per read pair (~253 bp),
# so bp_sum / star.average_mapped_length gives integer fragment counts (recount3::compute_read_counts).
counts_all <- round(sweep(mat_bp, 2, meta$star.average_mapped_length, "/"))
storage.mode(counts_all) <- "integer"

# 4. Parse GENCODE v26 GTF for gene_id -> gene_name mapping
gtf <- read.delim(gzfile(file.path(base_dir, "human.gene_sums.G026.gtf.gz")),
                  header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
gid  <- sub('.*gene_id "([^"]+)".*', '\\1', gtf$V9)
gnam <- sub('.*gene_name "([^"]+)".*', '\\1', gtf$V9)
gtyp <- sub('.*gene_type "([^"]+)".*', '\\1', gtf$V9)
sym_map  <- setNames(gnam, gid)
type_map <- setNames(gtyp, gid)

# Published shrunken log2FC values reported in PMC12403600 Results text (Cluster 2 vs Cluster 1)
pub_genes <- data.frame(
  symbol = c("FN1", "SERPINE1", "GFPT2", "PTN", "SOX5", "SOX6", "SOX11", "P4HA2", "COL6A1", "PYGB", "B3GALT1", "NCEH1"),
  pub_lfc = c(5.52, 2.53, 1.93, -1.61, -1.06, -1.11, -1.38, 1.86, 2.71, 1.20, -1.63, 1.49),
  stringsAsFactors = FALSE
)

run_audit <- function(counts_mat, label, keep_mask) {
  cat("\n============================================================\n")
  cat("Audit:", label, "| genes retained:", sum(keep_mask), "\n")
  cm <- counts_mat[keep_mask, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = cm, colData = meta, design = ~ cluster)
  dds <- DESeq(dds, parallel = TRUE, quiet = TRUE)

  coef_name <- "cluster_Cluster2_vs_Cluster1"
  stopifnot(coef_name %in% resultsNames(dds))

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", parallel = TRUE, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", parallel = TRUE, quiet = TRUE)

  # limma-voom comparator
  mm <- model.matrix(~ cluster, data = meta)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "clusterCluster2", number = Inf, sort.by = "none")

  norm_c <- counts(dds, normalized = TRUE)
  raw_c  <- counts(dds, replaced = FALSE)
  rep_c  <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- meta$cluster == "Cluster2"
  ctrl_mask <- meta$cluster == "Cluster1"

  df <- data.frame(
    gene_id = rownames(dds),
    symbol = unname(sym_map[rownames(dds)]),
    gene_type = unname(type_map[rownames(dds)]),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    is_replaced = !is.na(mcols(dds)$replace) & mcols(dds)$replace,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$sig_lfc1_bug <- df$sig05 & !is.na(df$buggy_lfc) & abs(df$buggy_lfc) > 1
  df$sig_lfc1_fix <- df$sig05 & !is.na(df$fixed_lfc) & abs(df$fixed_lfc) > 1

  n_genes_input <- nrow(df)
  n_genes_tested <- sum(!is.na(df$padj))
  n_replaceable_samples <- sum(dds$replaceable)
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_lfc1_flips <- sum(df$sign_flip & (df$sig_lfc1_bug | df$sig_lfc1_fix))
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("n_input=%d | n_tested=%d | n_sig05=%d | n_replaceable_samples=%d | n_replaced=%d\n",
              n_genes_input, n_genes_tested, sum(df$sig05), n_replaceable_samples, n_replaced))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_lfc1_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_lfc1_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  # Evaluate Wilcoxon AUC & limma-voom agreement on significant sign-flips (and sig |delta| >= 1)
  sig_flip_df <- df[df$sign_flip & df$sig05, , drop = FALSE]
  sig_flip_df <- sig_flip_df[order(sig_flip_df$padj), , drop = FALSE]

  voom_agree_fix <- NA_integer_
  voom_agree_bug <- NA_integer_
  wilcox_agree_fix <- NA_integer_
  wilcox_agree_bug <- NA_integer_
  wilcox_ties <- NA_integer_
  flip_records <- list()

  if (nrow(sig_flip_df) > 0) {
    sig_flip_df$wilcox_auc <- sapply(sig_flip_df$gene_id, function(g) {
      calc_wilcox_auc(norm_c[g, case_mask], norm_c[g, ctrl_mask])
    })
    sig_flip_df$wilcox_dir <- ifelse(sig_flip_df$wilcox_auc > 0.5, 1, ifelse(sig_flip_df$wilcox_auc < 0.5, -1, 0))
    sig_flip_df$voom_agrees_with <- ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$fixed_lfc), "fixed",
                                    ifelse(sign(sig_flip_df$voom_lfc) == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))
    sig_flip_df$wilcox_agrees_with <- ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$fixed_lfc), "fixed",
                                      ifelse(sig_flip_df$wilcox_dir == sign(sig_flip_df$buggy_lfc), "buggy", "tie"))

    # Add outlier count summary for each flipped gene
    sig_flip_df$n_outlier_samples <- sapply(sig_flip_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sig_flip_df$max_raw_outlier <- sapply(sig_flip_df$gene_id, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else max(raw_c[g, w])
    })
    sig_flip_df$replaced_val_at_max <- sapply(sig_flip_df$gene_id, function(g) {
      w <- which(raw_c[g, ] != rep_c[g, ])
      if (length(w) == 0) NA_real_ else round(rep_c[g, w[which.max(raw_c[g, w])]], 1)
    })

    voom_agree_fix <- sum(sig_flip_df$voom_agrees_with == "fixed")
    voom_agree_bug <- sum(sig_flip_df$voom_agrees_with == "buggy")
    wilcox_agree_fix <- sum(sig_flip_df$wilcox_agrees_with == "fixed")
    wilcox_agree_bug <- sum(sig_flip_df$wilcox_agrees_with == "buggy")
    wilcox_ties <- sum(sig_flip_df$wilcox_agrees_with == "tie")

    cat(sprintf("Comparator agreement on %d sig05 sign-flips: limma-voom agrees with FIXED %d/%d (buggy %d); Wilcoxon AUC agrees with FIXED %d/%d (buggy %d, ties %d)\n",
                nrow(sig_flip_df), voom_agree_fix, nrow(sig_flip_df), voom_agree_bug,
                wilcox_agree_fix, nrow(sig_flip_df), wilcox_agree_bug, wilcox_ties))
    print(head(sig_flip_df[, c("gene_id", "symbol", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "n_outlier_samples", "max_raw_outlier", "replaced_val_at_max")], 25))

    flip_records <- lapply(seq_len(min(nrow(sig_flip_df), 50)), function(i) as.list(sig_flip_df[i, ]))
  }

  # Published 12-gene validation match
  pub_check <- pub_genes
  pub_check$gene_id <- sapply(pub_check$symbol, function(s) {
    idx <- which(df$symbol == s)
    if (length(idx) == 0) NA_character_ else df$gene_id[idx[which.max(df$baseMean[idx])]]
  })
  pub_check$buggy_lfc <- sapply(pub_check$gene_id, function(g) if (is.na(g)) NA_real_ else df$buggy_lfc[df$gene_id == g])
  pub_check$fixed_lfc <- sapply(pub_check$gene_id, function(g) if (is.na(g)) NA_real_ else df$fixed_lfc[df$gene_id == g])
  pub_check$mle_lfc   <- sapply(pub_check$gene_id, function(g) if (is.na(g)) NA_real_ else df$mle_lfc[df$gene_id == g])
  pub_check$padj      <- sapply(pub_check$gene_id, function(g) if (is.na(g)) NA_real_ else df$padj[df$gene_id == g])
  pub_check$is_replaced <- sapply(pub_check$gene_id, function(g) if (is.na(g)) NA else df$is_replaced[df$gene_id == g])

  r_pub_bug <- cor(pub_check$pub_lfc, pub_check$buggy_lfc, use = "complete.obs")
  rho_pub_bug <- cor(pub_check$pub_lfc, pub_check$buggy_lfc, use = "complete.obs", method = "spearman")
  mae_pub_bug <- mean(abs(pub_check$pub_lfc - pub_check$buggy_lfc), na.rm = TRUE)
  cat(sprintf("\nPublished 12-gene LFC cross-check: Pearson r=%.4f, Spearman rho=%.4f, MAE=%.3f, sign_match=%d/12\n",
              r_pub_bug, rho_pub_bug, mae_pub_bug,
              sum(sign(pub_check$pub_lfc) == sign(pub_check$buggy_lfc), na.rm = TRUE)))
  print(pub_check)

  list(
    label = label,
    n_genes_input = n_genes_input,
    n_genes_tested = n_genes_tested,
    n_sig05 = sum(df$sig05),
    n_sig_lfc1_buggy = sum(df$sig_lfc1_bug),
    n_sig_lfc1_fixed = sum(df$sig_lfc1_fix),
    n_replaceable_samples = n_replaceable_samples,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_lfc1_flips = n_sig_lfc1_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agrees_with_fixed = voom_agree_fix,
    voom_agrees_with_buggy = voom_agree_bug,
    wilcox_agrees_with_fixed = wilcox_agree_fix,
    wilcox_agrees_with_buggy = wilcox_agree_bug,
    wilcox_ties = wilcox_ties,
    published_12gene_check = list(
      pearson_r = r_pub_bug,
      spearman_rho = rho_pub_bug,
      mae = mae_pub_bug,
      sign_agreement = sum(sign(pub_check$pub_lfc) == sign(pub_check$buggy_lfc), na.rm = TRUE),
      genes = pub_check
    ),
    sig_flips = flip_records
  )
}

res_primary <- run_audit(counts_all, "primary_rowSums_ge_10", rowSums(counts_all) >= 10)
res_nonzero <- run_audit(counts_all, "sensitivity_rowSums_gt_0", rowSums(counts_all) > 0)

out <- list(
  pmcid = "PMC12403600",
  doi = "10.1186/s13100-025-00370-z",
  dataset = "GSE119834 / SRP161553 (recount3 G026)",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ cluster",
  contrast = "cluster_Cluster2_vs_Cluster1",
  cell_counts = list(Cluster1 = sum(meta$cluster == "Cluster1"), Cluster2 = sum(meta$cluster == "Cluster2")),
  primary = res_primary,
  sensitivity_nonzero = res_nonzero
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON to:", out_json, "\n")
