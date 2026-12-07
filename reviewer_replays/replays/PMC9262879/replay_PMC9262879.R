#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9262879)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9262879
# ---------------------------------------------------------------------------
# Replay audit of PMC9262879 (Nature Communications 2022, DOI: 10.1038/s41467-022-31414-0)
# Title: Mutations in DNA polymerase delta subunit 1 co-segregate with CMD2-type resistance to Cassava Mosaic Geminiviruses
# Data: Source Data MOESM10_ESM.zip (figure_data/SupFig5_data/{RNAseq4,RNAseq10}/quant/*/quant.sf) + verbatim sup_fig_5_code.R
# Design: RNAseq4 (Exp 1): ~ genotype (3 WT resistant vs 9 FEC susceptible [n=9 >= 7]); RNAseq10 (Exp 2): ~ resistant (4 res vs 6 sus, excl. line 3604)
# Shrinkage: default lfcShrink(dds, "genotype_WT_vs_FEC") -> apeglm

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
supfig5_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9262879", "ext/figure_data/SupFig5_data")
out_json    <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9262879", "replay_output.json")

cat("=== Replay PMC9262879 (Nat Commun 2022; Source Data MOESM10 SupFig5_data) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# Sum Salmon quant.sf NumReads to gene level matching tximport(..., countsFromAbundance="no")
# exactly as in sup_fig_5_code.R: geneid = sub("(^[^.]+[.][^.]+)(.+$)", "\\1", Name)
read_salmon_gene_counts <- function(quant_dirs, sample_names) {
  files <- file.path(quant_dirs, "quant.sf")
  stopifnot(all(file.exists(files)))
  first <- read.table(files[1], sep = "\t", header = TRUE, stringsAsFactors = FALSE)
  geneid <- sub("(^[^.]+[.][^.]+)(.+$)", "\\1", first$Name)
  genes <- sort(unique(geneid))
  mat <- matrix(0, nrow = length(genes), ncol = length(files),
                dimnames = list(genes, sample_names))
  for (j in seq_along(files)) {
    q <- read.table(files[j], sep = "\t", header = TRUE, stringsAsFactors = FALSE)
    gid <- sub("(^[^.]+[.][^.]+)(.+$)", "\\1", q$Name)
    agg <- tapply(q$NumReads, gid, sum)
    mat[names(agg), j] <- as.numeric(agg)
  }
  cnt <- round(mat)
  storage.mode(cnt) <- "integer"
  cnt
}

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_audit <- function(cnt_mat, col_df, design_fml, coef_name, case_mask, ctrl_mask,
                      filter_after_deseq = TRUE, label = "primary") {
  cat(sprintf("\n--- %s (%d genes x %d samples; case=%d, ctrl=%d; filter_after=%s) ---\n",
              label, nrow(cnt_mat), ncol(cnt_mat), sum(case_mask), sum(ctrl_mask), filter_after_deseq))
  if (filter_after_deseq) {
    # Exact sup_fig_5_code.R order: DESeq() first, then rowSums >= 50, then lfcShrink()
    dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = col_df, design = design_fml)
    dds <- DESeq(dds, quiet = TRUE)
    dds <- dds[rowSums(counts(dds)) >= 50, ]
  } else {
    cnt_f <- cnt_mat[rowSums(cnt_mat) >= 50, , drop = FALSE]
    dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = col_df, design = design_fml)
    dds <- DESeq(dds, quiet = TRUE)
  }

  stopifnot(coef_name %in% resultsNames(dds))
  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if (has_rep) counts(dds, replaced = TRUE) else raw_c
  replaced_flag <- rowSums(raw_c != rep_c) > 0

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = raw_c))
  des <- model.matrix(design_fml, data = as.data.frame(colData(dds)))
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- setNames(as.numeric(tt[rownames(raw_c), "logFC"]), rownames(raw_c))

  norm_c <- counts(dds, normalized = TRUE)
  idx1 <- which(case_mask); idx0 <- which(ctrl_mask)

  tested <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig05 <- tested & (res_mle$padj < 0.05)
  delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
  flips_all <- tested & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  flips_sig <- sig05 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
  sig_d1 <- sig05 & (abs(delta) >= 1)

  flip_idx <- which(flips_sig)
  n_flips_sig <- length(flip_idx)
  voom_fix <- NA_integer_; wilcox_fix <- NA_integer_; wilcox_ties <- NA_integer_
  top_flips <- data.frame()

  if (n_flips_sig > 0) {
    aucs <- sapply(flip_idx, function(i) calc_auc(norm_c[i, idx1], norm_c[i, idx0]))
    s_fix <- sign(res_fix$log2FoldChange[flip_idx])
    s_voom <- sign(voom_lfc[flip_idx])
    s_auc <- sign(aucs - 0.5)
    voom_fix <- sum(s_voom == s_fix, na.rm = TRUE)
    wilcox_fix <- sum(s_auc == s_fix, na.rm = TRUE)
    wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)
    top_flips <- data.frame(
      gene = rownames(dds)[flip_idx],
      baseMean = as.numeric(res_mle$baseMean[flip_idx]),
      mle_lfc = as.numeric(res_mle$log2FoldChange[flip_idx]),
      buggy_lfc = as.numeric(res_bug$log2FoldChange[flip_idx]),
      fixed_lfc = as.numeric(res_fix$log2FoldChange[flip_idx]),
      delta_lfc = as.numeric(delta[flip_idx]),
      padj = as.numeric(res_mle$padj[flip_idx]),
      voom_lfc = as.numeric(voom_lfc[flip_idx]),
      wilcox_auc = as.numeric(aucs),
      stringsAsFactors = FALSE
    )
    top_flips <- top_flips[order(top_flips$padj, -abs(top_flips$delta_lfc)), ]
  }

  # Also inspect non-sig flips and QTL candidate genes (Sup Fig 5: POLD1 Manes.12G077400 etc.)
  qtl_genes <- c("Manes.12G076100", "Manes.12G076200", "Manes.12G076300", "Manes.12G076301",
                 "Manes.12G077400", "Manes.12G077600", "Manes.12G077800")
  q_idx <- match(qtl_genes, rownames(dds))
  q_ok <- !is.na(q_idx)
  qtl_df <- data.frame(
    gene = qtl_genes[q_ok],
    buggy_lfc = as.numeric(res_bug$log2FoldChange[q_idx[q_ok]]),
    fixed_lfc = as.numeric(res_fix$log2FoldChange[q_idx[q_ok]]),
    padj = as.numeric(res_mle$padj[q_idx[q_ok]]),
    replaced = replaced_flag[q_idx[q_ok]],
    stringsAsFactors = FALSE
  )

  max_d_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
  max_d_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_sig05=%d | has_rep=%s | n_replaced=%d | flips_all=%d | flips_sig05=%d | sig_d>=1=%d | max|d|_sig=%.4f | max|d|_all=%.4f\n",
              sum(tested), sum(sig05), has_rep, sum(replaced_flag), sum(flips_all), n_flips_sig, sum(sig_d1), max_d_sig, max_d_all))
  if (n_flips_sig > 0) {
    cat(sprintf("Comparators on %d sig05 flips: voom FIXED %d/%d | Wilcox FIXED %d/%d (ties %d)\n",
                n_flips_sig, voom_fix, n_flips_sig, wilcox_fix, n_flips_sig, wilcox_ties))
    print(head(top_flips, 15))
  }
  print(qtl_df)

  list(
    label = label,
    coef = coef_name,
    n_samples = ncol(dds),
    n_case = sum(case_mask),
    n_ctrl = sum(ctrl_mask),
    n_genes_input = nrow(dds),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    has_replace_counts = has_rep,
    n_replaced = sum(replaced_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = n_flips_sig,
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = max_d_sig,
    max_abs_delta_all = max_d_all,
    voom_fixed = voom_fix,
    voom_total = n_flips_sig,
    wilcox_fixed = wilcox_fix,
    wilcox_total = n_flips_sig,
    wilcox_ties = wilcox_ties,
    qtl_genes_check = qtl_df,
    top_sig_flips = head(top_flips, 25)
  )
}

# Experiment 1: RNAseq4 (3 WT res vs 9 FEC sus -> exact sup_fig_5_code.R)
dirs4 <- sort(list.files(file.path(supfig5_dir, "RNAseq4/quant"), full.names = TRUE))
stopifnot(length(dirs4) == 12)
bn4 <- basename(dirs4)
geno4 <- ifelse(grepl("_res_", bn4), "WT", "FEC")
stopifnot(sum(geno4 == "WT") == 3, sum(geno4 == "FEC") == 9)
snames4 <- paste0(geno4, "_", ave(seq_along(geno4), geno4, FUN = seq_along))
cnt4 <- read_salmon_gene_counts(dirs4, snames4)
col4 <- data.frame(genotype = factor(geno4, levels = c("FEC", "WT")), row.names = snames4)

r4_exact <- run_audit(cnt4, col4, ~ genotype, "genotype_WT_vs_FEC",
                      col4$genotype == "WT", col4$genotype == "FEC",
                      filter_after_deseq = TRUE, label = "RNAseq4_exact_supfig5_3WT_vs_9FEC")
r4_prefilt <- run_audit(cnt4, col4, ~ genotype, "genotype_WT_vs_FEC",
                        col4$genotype == "WT", col4$genotype == "FEC",
                        filter_after_deseq = FALSE, label = "RNAseq4_prefilt_3WT_vs_9FEC")

# Experiment 2: RNAseq10 (4 res vs 6 sus after excluding line 3604 -> max cell n=6 < 7)
dirs10 <- sort(list.files(file.path(supfig5_dir, "RNAseq10/quant"), full.names = TRUE))
dirs10 <- dirs10[!grepl("3604", basename(dirs10))]
stopifnot(length(dirs10) == 10)
bn10 <- basename(dirs10)
res10 <- ifelse(grepl("_res_", bn10), "res", "sus")
stopifnot(sum(res10 == "res") == 4, sum(res10 == "sus") == 6)
cnt10 <- read_salmon_gene_counts(dirs10, bn10)
col10 <- data.frame(resistant = factor(res10, levels = c("sus", "res")), row.names = bn10)
r10 <- run_audit(cnt10, col10, ~ resistant, "resistant_res_vs_sus",
                 col10$resistant == "res", col10$resistant == "sus",
                 filter_after_deseq = TRUE, label = "RNAseq10_exact_4res_vs_6sus")

out <- list(
  pmcid = "PMC9262879",
  doi = "10.1038/s41467-022-31414-0",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    RNAseq4_exact = r4_exact,
    RNAseq4_prefilt = r4_prefilt,
    RNAseq10_exact = r10
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
