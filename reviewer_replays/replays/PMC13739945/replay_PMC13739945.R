#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13739945)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13739945
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay for PMC13739945
# Paper: Acta Neuropathologica (2026), DOI 10.1007/s00401-026-03113-3
# "CALB1 expression in meningioma: associations with progression-free survival and chromosome arm 6q loss"
# Data: GSE189672 (110 primary meningiomas raw counts + clinical metadata) + Springer ESM3 (exact 6q loss IDATs) + GSE189521 (IDAT->sample map)
# Design (Methods, "Statistical analysis"):
#   "DESeq2 analyses used raw RNA sequencing counts and included sequencing batch.
#    Tumors with segmental or whole-arm 6q loss were compared with all remaining eligible tumours
#    and, separately, within the 1p/22q-codeleted subgroup. Focal or mixed alterations precluding
#    group assignment were excluded. Wald-test p values were Benjamini-Hochberg-adjusted within
#    each genome-wide comparison. apeglm-shrunken log2 fold changes were used for visualisation and ranking."

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13739945")

# Load pre-mapped metadata (built from GSE189672_Clinical_data.xlsx + 401_2026_3113_MOESM3_ESM.xlsx + GSE189521_idat_map.tsv)
meta <- read.delim(file.path(data_dir, "pmc13739945_sample_meta.tsv"), stringsAsFactors = FALSE)

# Load raw RNA-seq count matrix
raw_df <- read.csv(gzfile(file.path(data_dir, "GSE189672_RNAseq_raw_counts.csv.gz")),
                   row.names = 1, check.names = FALSE)
cts_all <- as.matrix(raw_df)
stopifnot(all(cts_all == floor(cts_all)), all(cts_all >= 0))
storage.mode(cts_all) <- "integer"

# Helper: Wilcoxon AUC on normalized counts (group1 = case / loss6q vs group0 = control / other)
calc_wilcox_auc <- function(norm_mat, is_case) {
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

# Helper: run buggy vs fixed replay on a subset
run_replay <- function(cts_sub, meta_sub, label, min_filter = "none") {
  cat("\n========================================\n")
  cat("Analysis:", label, "| filter:", min_filter, "\n")
  meta_sub$batch <- factor(meta_sub$batch, levels = c("Illumina", "Tempus"))
  meta_sub$grp6q <- factor(meta_sub$grp6q, levels = c("other", "loss6q"))
  rownames(meta_sub) <- meta_sub$rna_col
  cts_sub <- cts_sub[, rownames(meta_sub), drop = FALSE]

  # Optional standard edgeR/DESeq2 prefilter sensitivity check
  if (min_filter == "rowsum_ge_10") {
    keep <- rowSums(cts_sub) >= 10
    cts_sub <- cts_sub[keep, , drop = FALSE]
  } else if (min_filter == "filterByExpr") {
    keep <- edgeR::filterByExpr(cts_sub, group = meta_sub$grp6q)
    cts_sub <- cts_sub[keep, , drop = FALSE]
  }

  cell_tab <- table(batch = meta_sub$batch, grp6q = meta_sub$grp6q)
  print(cell_tab)

  dds <- DESeqDataSetFromMatrix(countData = cts_sub, colData = meta_sub, design = ~ batch + grp6q)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "grp6q_loss6q_vs_other"
  stopifnot(coef_name %in% resultsNames(dds))

  res_wald <- results(dds, name = coef_name)
  n_replaced <- sum(mcols(dds)$replace, na.rm = TRUE)
  replaced_genes <- rownames(dds)[which(mcols(dds)$replace)]
  has_rep_assay <- "replaceCounts" %in% assayNames(dds)

  # BUGGY (default DESeq2 lfcShrink uses raw counts, ignoring Cook's replacement!)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # FIXED (substitute Cook's-replaced counts before lfcShrink)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Sanity check: padj must be identical
  stopifnot(all.equal(res_buggy$padj, res_fixed$padj))

  df <- data.frame(
    gene = rownames(res_buggy),
    baseMean = res_buggy$baseMean,
    lfc_wald = res_wald$log2FoldChange,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    padj = res_buggy$padj,
    replaced = rownames(res_buggy) %in% replaced_genes,
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_buggy - df$lfc_fixed
  df$abs_delta <- abs(df$delta)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) & (sign(df$lfc_buggy) != sign(df$lfc_fixed)) & (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$paper_sig <- !is.na(df$padj) & df$padj < 0.01 & abs(df$lfc_buggy) > 2

  n_genes_tested <- sum(!is.na(df$padj))
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  # limma-voom comparator
  dge <- DGEList(counts = cts_sub)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ batch + grp6q, data = meta_sub)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "grp6qloss6q", number = Inf, sort.by = "none")
  df$voom_lfc <- tt[df$gene, "logFC"]
  df$voom_padj <- tt[df$gene, "adj.P.Val"]

  # Wilcoxon AUC on counts(dds, normalized=TRUE)
  norm_cts <- counts(dds, normalized = TRUE)
  df$wilcox_auc <- calc_wilcox_auc(norm_cts, meta_sub$grp6q == "loss6q")
  # direction: AUC > 0.5 means higher in loss6q (+1), AUC < 0.5 means lower (-1)
  df$wilcox_dir <- sign(df$wilcox_auc - 0.5)

  # Check CALB1 (ENSG00000104327), NKX2-5 (ENSG00000183072), SOX11 (ENSG00000176887)
  spotlight <- df[grepl("^(ENSG00000104327|ENSG00000183072|ENSG00000176887)", df$gene), ]

  sig_flips_df <- df[df$sign_flip & df$sig, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]

  # Agreement on sig_flips (if any)
  agree_fixed_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sign(sig_flips_df$voom_lfc)) else 0
  agree_buggy_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sign(sig_flips_df$voom_lfc)) else 0
  agree_fixed_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sig_flips_df$wilcox_dir) else 0
  agree_buggy_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sig_flips_df$wilcox_dir) else 0

  # Also check replaced & sig genes overall
  rep_sig <- df[df$replaced & df$sig, ]
  rep_sig <- rep_sig[order(-rep_sig$abs_delta), ]

  cat(sprintf("n_genes_input=%d n_genes_tested=%d n_replaced=%d has_rep_assay=%s\n",
              nrow(df), n_genes_tested, n_replaced, has_rep_assay))
  cat(sprintf("n_total_flips=%d n_sig_flips=%d n_sig_delta_ge_1=%d max_abs_delta_sig=%.4f max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("Sig-flip agreement: fixed_vs_voom=%d/%d, buggy_vs_voom=%d/%d, fixed_vs_wilcox=%d/%d, buggy_vs_wilcox=%d/%d\n",
                agree_fixed_voom, nrow(sig_flips_df), agree_buggy_voom, nrow(sig_flips_df),
                agree_fixed_wilcox, nrow(sig_flips_df), agree_buggy_wilcox, nrow(sig_flips_df)))
    cat("Top sig flips:\n")
    print(head(sig_flips_df[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 15))
  } else {
    cat("No sig flips. Top replaced sig genes by abs_delta:\n")
    print(head(rep_sig[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 10))
  }
  cat("Spotlight genes (CALB1, NKX2-5, SOX11):\n")
  print(spotlight[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","replaced")])

  list(
    label = label,
    min_filter = min_filter,
    n_samples = nrow(meta_sub),
    cell_counts = as.list(setNames(as.integer(cell_tab), paste(rep(rownames(cell_tab), ncol(cell_tab)), rep(colnames(cell_tab), each = nrow(cell_tab)), sep = "_"))),
    n_genes_input = nrow(df),
    n_genes_tested = n_genes_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agreement_fixed_sig_flips = agree_fixed_voom,
    voom_agreement_buggy_sig_flips = agree_buggy_voom,
    wilcox_agreement_fixed_sig_flips = agree_fixed_wilcox,
    wilcox_agreement_buggy_sig_flips = agree_buggy_wilcox,
    top_sig_flips = head(sig_flips_df[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 20),
    top_sig_shifts = head(rep_sig[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 10),
    spotlight = spotlight[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","replaced")]
  )
}

# 1. Primary comparison: all eligible tumors (n = 109; focal 6q loss DCC42 excluded)
meta_all <- meta[meta$grp6q != "focal_excl", ]
res_all_unfilt <- run_replay(cts_all, meta_all, "all_eligible_6q_loss_vs_other", "none")
flush.console()

# 2. 1p/22q-codeleted subgroup (n = 26; focal 6q loss DCC42 excluded)
meta_1p22q <- meta[meta$grp6q != "focal_excl" & meta$ch1p_loss == "Y" & meta$ch22_loss == "Y", ]
res_1p22q_unfilt <- run_replay(cts_all, meta_1p22q, "1p22q_codeleted_6q_loss_vs_other", "none")
flush.console()

out <- list(
  pmcid = "PMC13739945",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  runs = list(
    all_eligible = res_all_unfilt,
    sub_1p22q = res_1p22q_unfilt
  )
)
write_json(out, file.path(data_dir, "replay_PMC13739945_out.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC13739945_out.json\n")
