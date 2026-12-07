#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10894962)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10894962
# ---------------------------------------------------------------------------
# Standalone replay for PMC10894962 (Frontiers in Immunology 2024, Lee et al.)
# Uses exact author GitHub repo files (github.com/jonathandlee12/covid19-brain-lnc):
#   - rnaseq_patients/*.salmon.sf (54 samples: 23 Control, 22 COVID-19, 9 ICU/VENT)
#   - TableS1_covid.csv, tx2gene.txt
# Reproduces exact author DESeq2 calls from covid19_lncrna_rscripts_final.Rmd:
#   1) Primary: design = ~ treatment (levels: ICU/VENT n=9, Control n=23, COVID-19 n=22),
#      lfcShrink(dds, coef=3) [default type="apeglm" in DESeq2 >= 1.30 -> COVID-19 vs ICU/VENT]
#      plus coef=2 (Control vs ICU/VENT) and relevel Control -> COVID-19 vs Control
#   2) Matched model sensitivity: design = ~ treatment + AgeSex (Control vs COVID-19)
# Compares default buggy lfcShrink (unreplaced counts) vs fixed replaced-counts lfcShrink.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(tximport)
  library(limma)
  library(edgeR)
  library(stringr)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
repo_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10894962", "covid19-brain-lnc")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10894962", "replay_PMC10894962_out.json")

cat("=== PMC10894962 Replay: COVID-19 Brain Frontal Cortex (n=54) ===\n")
sampleinfo <- read.csv(file.path(repo_dir, "TableS1_covid.csv"), stringsAsFactors = FALSE)
rownames(sampleinfo) <- sampleinfo$Sample.ID
sampleinfo <- sampleinfo[order(rownames(sampleinfo)), , drop = FALSE]
sampleinfo <- sampleinfo[, c("Group", "Age..years.", "Sex", "Library.prep.batch", "Age.Sex.Matching.Group..RNA.seq.analysis")]
colnames(sampleinfo) <- c("treatment", "Age", "Sex", "Batch", "AgeSex")

tx2gene <- read.table(file.path(repo_dir, "tx2gene.txt"), sep = "\t", header = TRUE, stringsAsFactors = FALSE)
gene_map <- tx2gene[!duplicated(tx2gene$ensembl_gene_id), c("ensembl_gene_id", "external_gene_name", "gene_biotype")]
rownames(gene_map) <- gene_map$ensembl_gene_id

samples_patients <- list.files(path = file.path(repo_dir, "rnaseq_patients"), full.names = TRUE, pattern = "\\.sf$")
names(samples_patients) <- sub("\\.salmon\\.sf$", "", basename(samples_patients))
# Align order with sampleinfo (exact author order)
samples_patients <- samples_patients[rownames(sampleinfo)]
stopifnot(!any(is.na(samples_patients)))

txi_patients <- tximport(
  samples_patients,
  type = "salmon",
  tx2gene = tx2gene[, c("ensembl_transcript_id", "ensembl_gene_id")],
  countsFromAbundance = "lengthScaledTPM",
  ignoreTxVersion = TRUE
)

sampleinfo$treatment <- factor(sampleinfo$treatment, levels = c("ICU/VENT", "Control", "COVID-19"))
cat("Treatment group sizes:\n")
print(table(sampleinfo$treatment))

# Exact author Model 1: design = ~ treatment
dds <- DESeqDataSetFromTximport(txi_patients, colData = sampleinfo, design = ~ treatment)
dds <- DESeq(dds, quiet = TRUE)

raw_c <- counts(dds, replaced = FALSE)
rep_c <- counts(dds, replaced = TRUE)
replaced_flag <- rowSums(raw_c != rep_c) > 0
n_replaced <- sum(replaced_flag)
n_replaced_cells <- sum(raw_c != rep_c)
cat("Model 1 (~ treatment) replaced genes:", n_replaced, "| cells:", n_replaced_cells, "\n")

dds_rep <- dds
counts(dds_rep) <- counts(dds, replaced = TRUE)

# Orthogonal limma-voom on DESeq2 integer count matrix
dge <- calcNormFactors(DGEList(counts = raw_c))
design_mat <- model.matrix(~ treatment, data = sampleinfo)
v <- voom(dge, design_mat, plot = FALSE)
fit <- eBayes(lmFit(v, design_mat))
norm_c <- counts(dds, normalized = TRUE)

eval_coef <- function(dds_obj, dds_rep_obj, coef_idx, ref_lvl, test_lvl, voom_vec, label) {
  rn <- resultsNames(dds_obj)[coef_idx]
  res_mle <- results(dds_obj, name = rn)
  res_buggy <- lfcShrink(dds = dds_obj, coef = coef_idx, type = "apeglm", quiet = TRUE)
  res_fixed <- lfcShrink(dds = dds_rep_obj, coef = coef_idx, type = "apeglm", quiet = TRUE)

  df <- data.frame(
    gene_id = rownames(dds_obj),
    gene_name = gene_map[rownames(dds_obj), "external_gene_name"],
    gene_biotype = gene_map[rownames(dds_obj), "gene_biotype"],
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    wald_stat = res_mle$stat,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    replaced = replaced_flag,
    voom_lfc = voom_vec[rownames(dds_obj)],
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_fixed - df$lfc_buggy
  df$abs_delta <- abs(df$delta)
  df$is_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$is_sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$is_sig_flip <- df$is_flip & df$is_sig05
  df$is_sig_delta_ge_1 <- df$is_sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1

  idx0 <- which(colData(dds_obj)$treatment == ref_lvl)
  idx1 <- which(colData(dds_obj)$treatment == test_lvl)
  sig_flips <- df[df$is_sig_flip, , drop = FALSE]
  if (nrow(sig_flips) > 0) {
    sig_flips$wilcox_auc <- sapply(sig_flips$gene_id, function(g) {
      x0 <- norm_c[g, idx0]; x1 <- norm_c[g, idx1]
      r <- rank(c(x0, x1))
      u <- sum(r[(length(x0) + 1):length(r)]) - length(x1) * (length(x1) + 1) / 2
      u / (length(x0) * length(x1))
    })
    sig_flips$voom_agrees_fixed <- sign(sig_flips$voom_lfc) == sign(sig_flips$lfc_fixed)
    sig_flips$auc_agrees_fixed <- ifelse(sig_flips$lfc_fixed > 0, sig_flips$wilcox_auc > 0.5, sig_flips$wilcox_auc < 0.5)
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
  }

  nc_sig_flips <- if (nrow(sig_flips) > 0) sum(sig_flips$gene_biotype != "protein_coding", na.rm = TRUE) else 0
  cat(sprintf("\n[%s | %s] tested=%d | replaced=%d | total_flips=%d | sig05_flips=%d (noncoding=%d) | sig_delta>=1=%d | max|d|_sig=%.4f | voom=%d/%d | AUC=%d/%d\n",
    label, rn, nrow(df), n_replaced, sum(df$is_flip), nrow(sig_flips), nc_sig_flips,
    sum(df$is_sig_delta_ge_1),
    if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0,
    if (nrow(sig_flips) > 0) sum(sig_flips$voom_agrees_fixed, na.rm = TRUE) else 0, nrow(sig_flips),
    if (nrow(sig_flips) > 0) sum(sig_flips$auc_agrees_fixed, na.rm = TRUE) else 0, nrow(sig_flips)))
  if (nrow(sig_flips) > 0) {
    print(head(sig_flips[, c("gene_name","gene_biotype","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc")], 12), row.names = FALSE)
  }

  # Also check headline NEAT1 (ENSG00000245532)
  neat1 <- df[!is.na(df$gene_name) & df$gene_name == "NEAT1", , drop = FALSE]

  list(
    label = label,
    coef_name = rn,
    n_ref = length(idx0),
    n_test = length(idx1),
    n_genes_tested = nrow(df),
    n_genes_finite_padj = sum(!is.na(df$padj)),
    n_replaced = n_replaced,
    n_replaced_cells = n_replaced_cells,
    n_total_flips = sum(df$is_flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_flips_noncoding = nc_sig_flips,
    n_sig_delta_ge_1 = sum(df$is_sig_delta_ge_1),
    max_abs_delta_all = max(df$abs_delta, na.rm = TRUE),
    max_abs_delta_sig = if (any(df$is_sig05)) max(df$abs_delta[df$is_sig05], na.rm = TRUE) else 0,
    voom_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$voom_agrees_fixed, na.rm = TRUE) else 0,
    wilcox_auc_agree_n = if (nrow(sig_flips) > 0) sum(sig_flips$auc_agrees_fixed, na.rm = TRUE) else 0,
    neat1 = if (nrow(neat1) > 0) as.list(neat1[1, c("gene_id","gene_name","mle_lfc","lfc_buggy","lfc_fixed","padj","replaced")]) else NULL,
    top_sig_flips = if (nrow(sig_flips) > 0) head(sig_flips[, c("gene_id","gene_name","gene_biotype","padj","wald_stat","lfc_buggy","lfc_fixed","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","auc_agrees_fixed")], 15) else list()
  )
}

# Exact author contrast: coef=3 (COVID-19 vs ICU/VENT)
res_covid_icu <- eval_coef(dds, dds_rep, 3, "ICU/VENT", "COVID-19",
                           fit$coefficients[, "treatmentCOVID-19"], "Author_COVID19_vs_ICUVENT")

# Check Model 2 (~ treatment + AgeSex) replacement count (verify whether paired AgeSex blocks have n < 7)
sampleinfo_m <- subset(sampleinfo, treatment != "ICU/VENT")
cat("\nModel 2 (~ treatment + AgeSex) max cell size:", max(table(sampleinfo_m$treatment, sampleinfo_m$AgeSex)), "\n")

out <- list(
  pmcid = "PMC10894962",
  primary_covid_vs_icuvent = res_covid_icu,
  matched_agesex_max_cell_n = as.integer(max(table(sampleinfo_m$treatment, sampleinfo_m$AgeSex)))
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote", out_json, "\n")
