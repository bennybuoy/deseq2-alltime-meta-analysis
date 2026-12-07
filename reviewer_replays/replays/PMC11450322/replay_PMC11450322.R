# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11450322)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11450322
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
counts_path <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11450322", "GSE273512_featurecounts.txt.gz")

# File has blank lines and CRLF
raw_lines <- readLines(counts_path, warn = FALSE)
raw_lines <- raw_lines[nzchar(trimws(raw_lines))]
df <- read.delim(text = paste(raw_lines, collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE)
cat("Loaded rows:", nrow(df), "cols:", ncol(df), "\n")
cat("Colnames:", paste(colnames(df), collapse = ", "), "\n")

# Handle duplicate/empty gene names safely
mat <- as.matrix(df[, 3:ncol(df)])
storage.mode(mat) <- "integer"
rn <- ifelse(nzchar(df$GeneID), paste0(df$GeneID, "_", df$EnsmblID), as.character(df$EnsmblID))
if (any(duplicated(rn))) rn <- make.unique(rn)
rownames(mat) <- rn

# Sample metadata
samps <- colnames(mat)
shRNA <- factor(sub("-R[0-9]+$", "", samps), levels = c("Control", "Cldn7sh1", "Cldn7sh2"))
group <- factor(ifelse(shRNA == "Control", "Control", "Cldn7KD"), levels = c("Control", "Cldn7KD"))
batch <- factor(sub("^.*-(R[0-9]+)$", "\\1", samps))
colData <- data.frame(sample = samps, shRNA = shRNA, group = group, batch = batch, row.names = samps)
print(colData)

# Check Cldn7 row
cldn7_idx <- grep("^Cldn7_", rownames(mat))
cat("Cldn7 counts:\n")
print(mat[cldn7_idx, , drop = FALSE])

# Check PCA on VST to understand batch structure
dds_pca <- DESeqDataSetFromMatrix(mat, colData, ~ group)
dds_pca <- dds_pca[rowSums(counts(dds_pca)) >= 10, ]
vsd <- vst(dds_pca, blind = TRUE)
pca <- prcomp(t(assay(vsd)))
cat("\nPCA PC1-PC3:\n")
print(round(pca$x[, 1:3], 2))

run_design <- function(label, design_formula, coef_name, prefilter = "none") {
  cat("\n========================================\n")
  cat("DESIGN:", label, "| prefilter:", prefilter, "\n")
  dds <- DESeqDataSetFromMatrix(mat, colData, design_formula)
  if (prefilter == "sum10") dds <- dds[rowSums(counts(dds)) >= 10, ]
  if (prefilter == "sum0") dds <- dds[rowSums(counts(dds)) > 0, ]
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep_samps <- if (has_rep) sum(colSums(counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE)) > 0) else 0L
  n_rep_genes <- if (has_rep) sum(rowSums(counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE)) > 0) else 0L
  n_rep_flag <- sum(!is.na(mcols(dds)$replace) & mcols(dds)$replace)

  # Check DEG counts under paper cutoffs: padj < 0.05 & |log2FC| > 0.5 (and also > 0.5 one-sided / pvalue)
  n_deg_bug <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05 & abs(res_bug$log2FoldChange) > 0.5)
  n_deg_wald <- sum(!is.na(res_wald$padj) & res_wald$padj < 0.05 & abs(res_wald$log2FoldChange) > 0.5)
  n_sig05 <- sum(!is.na(res_bug$padj) & res_bug$padj < 0.05)

  # Check if replaceCounts exists -> run fixed apeglm
  n_flips_all <- 0L; n_flips_sig <- 0L; max_delta_all <- 0; max_delta_sig <- 0; n_sig_d1 <- 0L
  if (has_rep && n_rep_genes > 0) {
    dds_fix <- dds
    counts(dds_fix) <- counts(dds, replaced = TRUE)
    res_fix <- lfcShrink(dds_fix, coef = coef_name, type = "apeglm", quiet = TRUE)
    rep_mask <- rowSums(counts(dds, replaced = TRUE) != counts(dds, replaced = FALSE)) > 0
    delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
    flip <- rep_mask & is.finite(res_bug$log2FoldChange) & is.finite(res_fix$log2FoldChange) &
      (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
      (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
    sig <- !is.na(res_bug$padj) & res_bug$padj < 0.05
    n_flips_all <- sum(flip)
    n_flips_sig <- sum(flip & sig)
    max_delta_all <- max(delta[rep_mask], na.rm = TRUE)
    max_delta_sig <- if (any(rep_mask & sig)) max(delta[rep_mask & sig], na.rm = TRUE) else 0
    n_sig_d1 <- sum(rep_mask & sig & delta >= 1, na.rm = TRUE)
    if (n_flips_sig > 0) {
      cat("SIG FLIP GENES:\n")
      idx <- which(flip & sig)
      out <- data.frame(
        gene = rownames(res_bug)[idx],
        baseMean = res_bug$baseMean[idx],
        padj = res_bug$padj[idx],
        lfc_wald = res_wald$log2FoldChange[idx],
        lfc_bug = res_bug$log2FoldChange[idx],
        lfc_fix = res_fix$log2FoldChange[idx],
        delta = delta[idx]
      )
      print(out)
    }
  }
  cat(sprintf("genes=%d | deg_bug(|lfc|>0.5,padj<0.05)=%d | deg_wald=%d | sig05=%d | has_rep=%s | rep_genes=%d (flag=%d) | flips_all=%d | flips_sig=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f\n",
              nrow(dds), n_deg_bug, n_deg_wald, n_sig05, has_rep, n_rep_genes, n_rep_flag, n_flips_all, n_flips_sig, n_sig_d1, max_delta_sig, max_delta_all))
}

run_design("~ batch + group", ~ batch + group, "group_Cldn7KD_vs_Control", "sum0")
run_design("~ batch + group", ~ batch + group, "group_Cldn7KD_vs_Control", "sum10")
run_design("~ group", ~ group, "group_Cldn7KD_vs_Control", "sum0")
run_design("~ group", ~ group, "group_Cldn7KD_vs_Control", "sum10")
run_design("~ batch + shRNA (sh1)", ~ batch + shRNA, "shRNA_Cldn7sh1_vs_Control", "sum10")
run_design("~ batch + shRNA (sh2)", ~ batch + shRNA, "shRNA_Cldn7sh2_vs_Control", "sum10")
run_design("~ shRNA (sh1)", ~ shRNA, "shRNA_Cldn7sh1_vs_Control", "sum10")
run_design("~ shRNA (sh2)", ~ shRNA, "shRNA_Cldn7sh2_vs_Control", "sum10")
