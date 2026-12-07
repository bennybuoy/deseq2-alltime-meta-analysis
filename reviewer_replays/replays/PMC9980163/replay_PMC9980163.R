#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9980163)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9980163
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-Replacement Split-Brain Replay: PMC9980163
# ==============================================================================
# Paper:      "Identification of astrocyte regulators by nucleic acid cytometry"
#             (Clark et al., Nature 2023)
# PMCID:      PMC9980163
# DOI:        10.1038/s41586-022-05613-0
# Data:       GEO GSE198971 (GSE198971_RAW.tar -> 22 bulk FIND-seq Kallisto
#             quantifications, GSM5988826..GSM5988847, abundance.tsv)
#             - EAE Aqp4+ astrocytes: n = 12 (6 Edem1+, 6 Edem1-)
#             - Naive/healthy WT Aqp4+ astrocytes: n = 10 (4 Edem1+, 6 Edem1-)
# Designs:    1) Primary (Fig. 2f: naive vs EAE Aqp4+ astrocytes): ~ disease
#                lfcShrink(dds, coef = "disease_EAE_vs_healthy", type = "apeglm")
#             2) Sensitivity 1 (additive disease + edem1): ~ edem1 + disease
#                lfcShrink(dds, coef = "disease_EAE_vs_healthy", type = "apeglm")
#             3) Sensitivity 2 (all Edem1+ vs Edem1-): ~ disease + edem1
#                lfcShrink(dds, coef = "edem1_Positive_vs_Negative", type = "apeglm")
# Validation: limma-voom & Wilcoxon rank-sum AUC on DESeq2 normalized counts
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9980163")

cat("=== Environment ===\n")
cat(sprintf("R: %s | DESeq2: %s | apeglm: %s | limma: %s | tximport_avail: %s\n",
            R.version.string, as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")), as.character(packageVersion("limma")),
            requireNamespace("tximport", quietly = TRUE)))

# 1. Exact 22-sample FIND-seq metadata from GEO GSE198971 (GSM5988826..GSM5988847)
coldata <- data.frame(
  gsm = paste0("GSM", 5988826:5988847),
  disease = factor(c(rep("EAE", 12), rep("healthy", 10)), levels = c("healthy", "EAE")),
  edem1 = factor(c(
    "Positive", "Positive", "Negative", "Negative", "Positive", "Positive",
    "Negative", "Negative", "Positive", "Positive", "Negative", "Negative",
    "Positive", "Negative", "Negative", "Positive", "Positive", "Negative",
    "Negative", "Positive", "Negative", "Negative"
  ), levels = c("Negative", "Positive")),
  row.names = paste0("GSM", 5988826:5988847),
  stringsAsFactors = FALSE
)
cat("Design table (disease x edem1):\n")
print(table(coldata$disease, coldata$edem1))

files <- file.path(data_dir, "findseq", "extracted", coldata$gsm, "abundance.tsv")
names(files) <- coldata$gsm
# Note: GEO GSE198971_RAW.tar contains a 45-byte empty archive for GSM5988835
# (TCCTGAGC_TATCCTCT.tar.gz), leaving 21 valid bulk FIND-seq libraries (11 EAE vs 10 healthy).
valid_idx <- file.exists(files) & (file.info(files)$size > 1000)
if (any(!valid_idx)) {
  cat("Excluding empty/missing GEO archives:", paste(names(files)[!valid_idx], collapse = ", "), "\n")
  files <- files[valid_idx]
  coldata <- coldata[valid_idx, , drop = FALSE]
}
stopifnot(length(files) >= 20)
cat("Valid design table (disease x edem1):\n")
print(table(coldata$disease, coldata$edem1))

# Build tx2gene directly from GENCODE target_id headers in abundance.tsv:
# ENSMUST...|ENSMUSG...|...|...|tx_name|gene_symbol|length|biotype|
first_ab <- read.delim(files[1], stringsAsFactors = FALSE)
parts <- strsplit(first_ab$target_id, "\\|")
ensg <- vapply(parts, function(x) if (length(x) >= 2) x[2] else x[1], character(1))
sym  <- vapply(parts, function(x) if (length(x) >= 6) x[6] else x[1], character(1))
tx2gene <- data.frame(TXNAME = first_ab$target_id, GENEID = ensg, stringsAsFactors = FALSE)
gene_sym <- setNames(sym[!duplicated(ensg)], ensg[!duplicated(ensg)])

# Load gene-level counts via tximport if installed, else direct sum of est_counts (identical to countsFromAbundance="no")
use_txi <- requireNamespace("tximport", quietly = TRUE)
if (use_txi) {
  txi <- tximport::tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreTxVersion = FALSE)
  raw_mat <- round(txi$counts)
} else {
  mats <- lapply(files, function(f) {
    df <- read.delim(f, stringsAsFactors = FALSE)
    rowsum(df$est_counts, group = ensg)[, 1]
  })
  raw_mat <- round(do.call(cbind, mats))
  colnames(raw_mat) <- names(files)
  txi <- NULL
}
storage.mode(raw_mat) <- "integer"
cat(sprintf("Aggregated matrix: %d genes x %d samples (tximport=%s)\n", nrow(raw_mat), ncol(raw_mat), use_txi))

# Standard low-count filter ("removing genes with low read counts": rowSums >= 10)
keep_genes <- rowSums(raw_mat) >= 10
cat(sprintf("After rowSums >= 10 filter: %d genes retained\n", sum(keep_genes)))

run_contrast <- function(design_formula, coef_name, voom_coef, group_col, num_lvl, den_lvl, label) {
  cat(sprintf("\n=== Running %s (%s | coef=%s) ===\n", label, deparse(design_formula), coef_name))
  if (use_txi) {
    dds <- DESeqDataSetFromTximport(txi, colData = coldata, design = design_formula)
    dds <- dds[keep_genes, ]
  } else {
    dds <- DESeqDataSetFromMatrix(countData = raw_mat[keep_genes, , drop = FALSE],
                                  colData = coldata, design = design_formula)
  }
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = coef_name)
  res_bug  <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  if (sum(!is.na(mcols(dds)$replace) & mcols(dds)$replace) > 0) {
    dds_rep <- dds
    if ("replaceCounts" %in% assayNames(dds_rep)) {
      counts(dds_rep) <- counts(dds, replaced = TRUE)
    }
    res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  } else {
    res_fix <- res_bug
  }

  # Validation 1: limma-voom on same filtered count matrix and design
  cm <- counts(dds, normalized = FALSE)
  des <- model.matrix(design_formula, data = coldata)
  v <- voom(cm, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  voom_lfc <- tt[rownames(dds), "logFC"]

  # Validation 2: Wilcoxon rank-sum AUC on DESeq2 normalized counts
  nc <- counts(dds, normalized = TRUE)
  idx1 <- which(as.character(coldata[[group_col]]) == num_lvl)
  idx0 <- which(as.character(coldata[[group_col]]) == den_lvl)
  n1 <- length(idx1); n0 <- length(idx0)
  wilcox_auc <- vapply(seq_len(nrow(nc)), function(i) {
    x <- nc[i, idx1]; y <- nc[i, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
  names(wilcox_auc) <- rownames(nc)
  wilcox_dir <- ifelse(wilcox_auc > 0.5, 1, ifelse(wilcox_auc < 0.5, -1, 0))

  replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
  flips <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  sig05 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.05)
  sig10 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.10)
  sig05_flips <- flips & sig05
  sig10_flips <- flips & sig10

  sig_idx <- which(sig05_flips)
  tot_idx <- which(flips)
  voom_sig_fixed <- sum(sign(voom_lfc[sig_idx]) == sign(res_fix$log2FoldChange[sig_idx]), na.rm = TRUE)
  voom_tot_fixed <- sum(sign(voom_lfc[tot_idx]) == sign(res_fix$log2FoldChange[tot_idx]), na.rm = TRUE)
  wilcox_sig_nz <- sum(wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_sig_fixed <- sum(wilcox_dir[sig_idx] == sign(res_fix$log2FoldChange[sig_idx]) & wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_tot_nz <- sum(wilcox_dir[tot_idx] != 0, na.rm = TRUE)
  wilcox_tot_fixed <- sum(wilcox_dir[tot_idx] == sign(res_fix$log2FoldChange[tot_idx]) & wilcox_dir[tot_idx] != 0, na.rm = TRUE)

  top_flips <- if (length(sig_idx) > 0) {
    ord <- sig_idx[order(-delta[sig_idx])]
    lapply(head(ord, 20), function(i) {
      gid <- rownames(dds)[i]
      list(
        gene = gid,
        symbol = unname(gene_sym[gid]),
        baseMean = signif(as.numeric(res_bug$baseMean[i]), 6),
        pvalue = signif(as.numeric(res_bug$pvalue[i]), 6),
        padj = signif(as.numeric(res_bug$padj[i]), 6),
        wald_lfc = signif(as.numeric(res_wald$log2FoldChange[i]), 6),
        bug_lfc = signif(as.numeric(res_bug$log2FoldChange[i]), 6),
        fix_lfc = signif(as.numeric(res_fix$log2FoldChange[i]), 6),
        abs_delta = signif(as.numeric(delta[i]), 6),
        voom_lfc = signif(as.numeric(voom_lfc[i]), 6),
        wilcox_auc = signif(as.numeric(wilcox_auc[i]), 6),
        voom_agrees_fix = sign(voom_lfc[i]) == sign(res_fix$log2FoldChange[i]),
        wilcox_agrees_fix = (wilcox_dir[i] != 0) && (wilcox_dir[i] == sign(res_fix$log2FoldChange[i]))
      )
    })
  } else list()

  macro_idx <- sig_idx[abs(res_bug$log2FoldChange[sig_idx]) >= 0.05]
  macro_flips <- if (length(macro_idx) > 0) {
    ord_m <- macro_idx[order(-delta[macro_idx])]
    lapply(head(ord_m, 15), function(i) {
      gid <- rownames(dds)[i]
      list(
        gene = gid,
        symbol = unname(gene_sym[gid]),
        baseMean = signif(as.numeric(res_bug$baseMean[i]), 6),
        pvalue = signif(as.numeric(res_bug$pvalue[i]), 6),
        padj = signif(as.numeric(res_bug$padj[i]), 6),
        wald_lfc = signif(as.numeric(res_wald$log2FoldChange[i]), 6),
        bug_lfc = signif(as.numeric(res_bug$log2FoldChange[i]), 6),
        fix_lfc = signif(as.numeric(res_fix$log2FoldChange[i]), 6),
        abs_delta = signif(as.numeric(delta[i]), 6),
        voom_lfc = signif(as.numeric(voom_lfc[i]), 6),
        wilcox_auc = signif(as.numeric(wilcox_auc[i]), 6),
        voom_agrees_fix = sign(voom_lfc[i]) == sign(res_fix$log2FoldChange[i]),
        wilcox_agrees_fix = (wilcox_dir[i] != 0) && (wilcox_dir[i] == sign(res_fix$log2FoldChange[i]))
      )
    })
  } else list()

  out <- list(
    label = label,
    design = deparse(design_formula),
    coef = coef_name,
    n_samples = ncol(dds),
    n_group_num = n1,
    n_group_den = n0,
    n_genes_tested = nrow(dds),
    n_replaced = sum(replaced),
    n_sig05_total = sum(sig05),
    n_sig05_replaced = sum(sig05 & replaced),
    n_total_flips = sum(flips),
    n_sig_flips_005 = sum(sig05_flips),
    n_sig_flips_010 = sum(sig10_flips),
    n_sig_delta_ge_1 = sum(sig05 & (delta >= 1.0)),
    max_abs_delta_all = round(max(delta[ok], na.rm = TRUE), 4),
    max_abs_delta_sig = if (any(sig05)) round(max(delta[sig05], na.rm = TRUE), 4) else 0,
    voom_sig_fixed = voom_sig_fixed,
    voom_sig_total = length(sig_idx),
    voom_all_flips_fixed = voom_tot_fixed,
    voom_all_flips_total = length(tot_idx),
    wilcox_sig_fixed = wilcox_sig_fixed,
    wilcox_sig_total = wilcox_sig_nz,
    wilcox_all_flips_fixed = wilcox_tot_fixed,
    wilcox_all_flips_total = wilcox_tot_nz,
    n_macro_sig_flips_bug_ge_005 = length(macro_idx),
    top_sig_flips = top_flips,
    top_macro_sig_flips = macro_flips
  )
  cat(sprintf("[%s] nG=%d | rep=%d | sig05=%d (rep=%d) | tot_flips=%d | sig05_flips=%d | sig10_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom_sig=%d/%d | wilcox_sig=%d/%d\n",
              label, out$n_genes_tested, out$n_replaced, out$n_sig05_total, out$n_sig05_replaced,
              out$n_total_flips, out$n_sig_flips_005, out$n_sig_flips_010, out$n_sig_delta_ge_1,
              out$max_abs_delta_sig, out$voom_sig_fixed, out$voom_sig_total,
              out$wilcox_sig_fixed, out$wilcox_sig_total))
  out
}

res_primary <- run_contrast(~ disease, "disease_EAE_vs_healthy", "diseaseEAE",
                            "disease", "EAE", "healthy", "primary_EAE_vs_healthy_Aqp4pos")
res_adj     <- run_contrast(~ edem1 + disease, "disease_EAE_vs_healthy", "diseaseEAE",
                            "disease", "EAE", "healthy", "sensitivity_EAE_vs_healthy_adj_edem1")
res_edem1   <- run_contrast(~ disease + edem1, "edem1_Positive_vs_Negative", "edem1Positive",
                            "edem1", "Positive", "Negative", "sensitivity_Edem1pos_vs_neg_adj_disease")

summary_obj <- list(
  pmcid = "PMC9980163",
  doi = "10.1038/s41586-022-05613-0",
  use_tximport = use_txi,
  versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  primary_EAE_vs_healthy = res_primary,
  sensitivity_adj_edem1 = res_adj,
  sensitivity_edem1_pos_vs_neg = res_edem1
)

cat("\nJSON_SUMMARY_START\n")
cat(toJSON(summary_obj, auto_unbox = TRUE, pretty = TRUE, digits = NA))
cat("\nJSON_SUMMARY_END\n")
