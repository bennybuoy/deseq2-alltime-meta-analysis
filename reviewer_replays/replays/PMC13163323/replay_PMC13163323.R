#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13163323)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13163323
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay for PMC13163323
# Paper: IJMS 2026, 27(9), 4132; DOI 10.3390/ijms27094132
# "A Post-GWAS Analysis of the Shared Genetic Architecture Between COVID-19 and Coronary Artery Disease"
# Data: GEO GSE202805 (80 PBMC samples: 42 acute COVID-19 vs 38 healthy+convalescent)
# Methods (Section 4.3):
#   - Raw non-normalized gene count matrix (GSE202805_genecounts_20220406.txt.gz; 60,603 genes x 80 samples)
#   - COVID-19 = acute (mild n=4 + moderate n=6 + severe n=32 = 42); Healthy = healthy (10) + convalescent (28) = 38
#   - Pre-filter: >= 5 counts in >= 5 samples
#   - VST (blind=TRUE) PCA on top 500 most variable genes; exclude intermixing samples (PC1 > 0 for COVID-19: 6 samples;
#     PC1 < 0 for Healthy: 1 sample) -> 36 COVID-19 vs 37 Healthy (n = 73)
#   - DESeq2 (~ condition) with reference level = Healthy, lfcShrink(type="apeglm")
#   - Published Table 5: DMTN (ENSG00000158856: baseMean=2198.67, log2FC=2.42, padj=1.60e-25)
#                        PIWIL2 (ENSG00000197181: baseMean=8.71, log2FC=-2.18, padj=4.21e-2)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13163323")

# Parse GSE202805 series matrix
lines <- readLines(gzfile(file.path(data_dir, "GSE202805_series_matrix.txt.gz")))
titles <- gsub("\"", "", strsplit(grep("^!Sample_title", lines, value = TRUE)[1], "\t")[[1]][-1])
chars <- grep("^!Sample_characteristics_ch1", lines, value = TRUE)
groups <- gsub("\"", "", gsub("group: ", "", strsplit(grep("group:", chars, value = TRUE)[1], "\t")[[1]][-1]))
sevs <- gsub("\"", "", gsub("disease severity: ", "", strsplit(grep("disease severity:", chars, value = TRUE)[1], "\t")[[1]][-1]))

meta80 <- data.frame(
  sample = titles,
  orig_group = groups,
  severity = sevs,
  condition = factor(ifelse(groups == "acute", "COVID19", "Healthy"), levels = c("Healthy", "COVID19")),
  stringsAsFactors = FALSE
)
rownames(meta80) <- meta80$sample

# Load raw featureCounts matrix
raw <- read.delim(gzfile(file.path(data_dir, "GSE202805_genecounts_20220406.txt.gz")), check.names = FALSE)
cts80 <- as.matrix(raw[, 7:ncol(raw)])
colnames(cts80) <- sub("\\.bam$", "", colnames(cts80))
rownames(cts80) <- raw$Geneid
cts80 <- cts80[, rownames(meta80)]
stopifnot(all(cts80 == floor(cts80)), all(cts80 >= 0))
storage.mode(cts80) <- "integer"

# PCA outlier identification on all 80 samples (using pre-filtered >=5 in >=5)
keep80 <- rowSums(cts80 >= 5) >= 5
dds_pca <- DESeqDataSetFromMatrix(cts80[keep80, ], meta80, ~ condition)
vsd_pca <- vst(dds_pca, blind = TRUE)
pca_df <- plotPCA(vsd_pca, intgroup = "condition", ntop = 500, returnData = TRUE)

# Identify the exact 6 COVID-19 samples with PC1 > 0 and 1 Healthy sample with PC1 < 0
excl_covid <- pca_df$name[pca_df$condition == "COVID19" & pca_df$PC1 > 0]
excl_healthy <- pca_df$name[pca_df$condition == "Healthy" & pca_df$PC1 < 0]
cat("Excluded COVID19 (n=", length(excl_covid), "): ", paste(excl_covid, collapse = ", "), "\n", sep = "")
cat("Excluded Healthy (n=", length(excl_healthy), "): ", paste(excl_healthy, collapse = ", "), "\n", sep = "")
stopifnot(length(excl_covid) == 6, length(excl_healthy) == 1)

keep_samps73 <- setdiff(rownames(meta80), c(excl_covid, excl_healthy))
meta73 <- meta80[keep_samps73, , drop = FALSE]
cts73 <- cts80[, keep_samps73, drop = FALSE]

calc_wilcox_auc <- function(norm_mat, is_case) {
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

run_deseq_replay <- function(cts_in, meta_in, label, prefilter = TRUE) {
  cat("\n========================================\n")
  cat("Analysis:", label, "| prefilter:", prefilter, "| n=", nrow(meta_in), "\n")
  print(table(meta_in$condition))
  if (prefilter) {
    keep <- rowSums(cts_in >= 5) >= 5
    cts_in <- cts_in[keep, , drop = FALSE]
  }
  dds <- DESeqDataSetFromMatrix(countData = cts_in, colData = meta_in, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "condition_COVID19_vs_Healthy"
  stopifnot(coef_name %in% resultsNames(dds))

  res_wald <- results(dds, name = coef_name)
  n_replaced <- sum(mcols(dds)$replace, na.rm = TRUE)
  replaced_genes <- rownames(dds)[which(mcols(dds)$replace)]

  # BUGGY default lfcShrink (reads raw counts)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # FIXED lfcShrink (substitutes Cook's-replaced counts)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  stopifnot(all.equal(res_buggy$padj, res_fixed$padj))

  df <- data.frame(
    gene = rownames(res_buggy),
    baseMean = res_buggy$baseMean,
    lfc_wald = res_wald$log2FoldChange,
    lfcSE_wald = res_wald$lfcSE,
    stat_wald = res_wald$stat,
    pvalue = res_wald$pvalue,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    padj = res_buggy$padj,
    replaced = rownames(res_buggy) %in% replaced_genes,
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_buggy - df$lfc_fixed
  df$abs_delta <- abs(df$delta)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05

  # limma-voom comparator
  dge <- DGEList(counts = cts_in)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ condition, data = meta_in)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "conditionCOVID19", number = Inf, sort.by = "none")
  df$voom_lfc <- tt[df$gene, "logFC"]
  df$voom_padj <- tt[df$gene, "adj.P.Val"]

  # Wilcoxon AUC comparator on normalized counts
  norm_cts <- counts(dds, normalized = TRUE)
  df$wilcox_auc <- calc_wilcox_auc(norm_cts, meta_in$condition == "COVID19")
  df$wilcox_dir <- sign(df$wilcox_auc - 0.5)

  n_genes_tested <- sum(!is.na(df$padj))
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0

  # Paper thresholds check (padj < 0.05 & |lfc| >= 1, and |lfc| >= 0.5)
  n_deg_wald_1 <- sum(df$sig & abs(df$lfc_wald) >= 1, na.rm = TRUE)
  n_deg_buggy_1 <- sum(df$sig & abs(df$lfc_buggy) >= 1, na.rm = TRUE)
  n_deg_fixed_1 <- sum(df$sig & abs(df$lfc_fixed) >= 1, na.rm = TRUE)

  sig_flips_df <- df[df$sign_flip & df$sig, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]
  agree_fixed_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sign(sig_flips_df$voom_lfc)) else 0
  agree_buggy_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sign(sig_flips_df$voom_lfc)) else 0
  agree_fixed_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sig_flips_df$wilcox_dir) else 0
  agree_buggy_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sig_flips_df$wilcox_dir) else 0

  # Check Table 5 spotlight genes: DMTN (ENSG00000158856), PIWIL2 (ENSG00000197181), PIGK (ENSG00000142892)
  spotlight <- df[grepl("^(ENSG00000158856|ENSG00000197181|ENSG00000142892)", df$gene), ]

  cat(sprintf("n_genes_input=%d n_genes_tested=%d n_replaced=%d\n", nrow(df), n_genes_tested, n_replaced))
  cat(sprintf("n_total_flips=%d n_sig_flips=%d n_sig_delta_ge_1=%d max_abs_delta_sig=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("DEGs (padj<0.05 & |LFC|>=1): wald=%d (up=%d,dn=%d), buggy_apeglm=%d, fixed_apeglm=%d\n",
              n_deg_wald_1, sum(df$sig & df$lfc_wald >= 1, na.rm=TRUE), sum(df$sig & df$lfc_wald <= -1, na.rm=TRUE),
              n_deg_buggy_1, n_deg_fixed_1))
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("Sig-flip agreement: fixed_vs_voom=%d/%d, buggy_vs_voom=%d/%d, fixed_vs_wilcox=%d/%d, buggy_vs_wilcox=%d/%d\n",
                agree_fixed_voom, nrow(sig_flips_df), agree_buggy_voom, nrow(sig_flips_df),
                agree_fixed_wilcox, nrow(sig_flips_df), agree_buggy_wilcox, nrow(sig_flips_df)))
    cat("Top sig flips:\n")
    print(head(sig_flips_df[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 15))
  }
  cat("Table 5 spotlight genes (DMTN, PIWIL2, PIGK):\n")
  print(spotlight[, c("gene","baseMean","lfc_wald","lfcSE_wald","stat_wald","pvalue","padj","lfc_buggy","lfc_fixed","replaced")])

  list(
    label = label,
    prefilter = prefilter,
    n_samples = nrow(meta_in),
    cell_counts = list(Healthy = sum(meta_in$condition == "Healthy"), COVID19 = sum(meta_in$condition == "COVID19")),
    n_genes_input = nrow(df),
    n_genes_tested = n_genes_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    n_deg_wald_ge1 = n_deg_wald_1,
    n_deg_buggy_ge1 = n_deg_buggy_1,
    n_deg_fixed_ge1 = n_deg_fixed_1,
    voom_agreement_fixed_sig_flips = agree_fixed_voom,
    voom_agreement_buggy_sig_flips = agree_buggy_voom,
    wilcox_agreement_fixed_sig_flips = agree_fixed_wilcox,
    wilcox_agreement_buggy_sig_flips = agree_buggy_wilcox,
    top_sig_flips = head(sig_flips_df[, c("gene","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 25),
    spotlight = spotlight[, c("gene","baseMean","lfc_wald","lfcSE_wald","stat_wald","pvalue","padj","lfc_buggy","lfc_fixed","replaced")]
  )
}

# Run primary (n=73, prefiltered >=5 in >=5) + full 80-sample sensitivity check
res_73_filt <- run_deseq_replay(cts73, meta73, "pca_filtered_73_prefilt5x5", TRUE)
flush.console()
res_80_filt <- run_deseq_replay(cts80, meta80, "all80_prefilt5x5", TRUE)
flush.console()

out <- list(
  pmcid = "PMC13163323",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  excluded_covid_pca = excl_covid,
  excluded_healthy_pca = excl_healthy,
  runs = list(
    pca73_prefilt = res_73_filt,
    all80_prefilt = res_80_filt
  )
)
write_json(out, file.path(data_dir, "replay_PMC13163323_out.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC13163323_out.json\n")
