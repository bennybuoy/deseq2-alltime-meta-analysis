#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11443822)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11443822
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11443822")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_result.json")

xlsx_path <- file.path(data_dir, "13104_2024_6945_MOESM2_ESM.xlsx")
t1 <- read_excel(xlsx_path, sheet = "Table S1", skip = 1)
t2 <- read_excel(xlsx_path, sheet = "Table S2", skip = 1)
t3 <- read_excel(xlsx_path, sheet = "Table S3", skip = 1)

sample_cols <- t1$sample
stopifnot(all(sample_cols %in% colnames(t2)))

cts_raw <- as.matrix(t2[, sample_cols])
storage.mode(cts_raw) <- "numeric"
rownames(cts_raw) <- t2$gene_id
cts_int <- round(cts_raw)
storage.mode(cts_int) <- "integer"

# Exact gene set match: rowSums(round(cts)) > 0 == 14,611 genes in Table S3
keep <- rownames(cts_int) %in% t3$gene_id
cts_use <- cts_int[keep, , drop = FALSE]

coldata <- data.frame(
  sample = sample_cols,
  strain = factor(sub("_.*", "", sample_cols)),
  treatment = factor(t1$treatment, levels = c("control", "HgCl2")),
  row.names = sample_cols
)

t3_num <- data.frame(
  gene_id = t3$gene_id,
  gene_symbol = t3$gene_symbol,
  pub_baseMean = suppressWarnings(as.numeric(t3$baseMean)),
  pub_lfc = suppressWarnings(as.numeric(t3$log2FoldChange)),
  pub_lfcSE = suppressWarnings(as.numeric(t3$lfcSE)),
  pub_pvalue = suppressWarnings(as.numeric(t3$pvalue)),
  pub_padj = suppressWarnings(as.numeric(t3$padj)),
  stringsAsFactors = FALSE
)

# 1) Test paired model: ~ strain + treatment (7 strains x 2 treatments = 1 sample per design cell -> n=1 < 7)
dds_paired <- DESeq(DESeqDataSetFromMatrix(cts_use, coldata, design = ~ strain + treatment), quiet = TRUE)
res_paired_buggy <- lfcShrink(dds_paired, coef = "treatment_HgCl2_vs_control", type = "apeglm", quiet = TRUE)
res_paired_u01 <- results(dds_paired, name = "treatment_HgCl2_vs_control", alpha = 0.01)

# Check cell sizes and replacement in paired model
mm_paired <- model.matrix(~ strain + treatment, data = coldata)
cell_keys_paired <- apply(mm_paired, 1, paste, collapse = "_")
max_cell_paired <- max(table(cell_keys_paired))
n_rep_paired <- sum(mcols(dds_paired)$replace, na.rm = TRUE)

# Cross-check paired model vs Table S3
idx_p <- match(t3_num$gene_id, rownames(res_paired_buggy))
valid_p <- !is.na(t3_num$pub_lfc) & !is.na(res_paired_buggy$log2FoldChange[idx_p])
r_lfc_paired <- cor(res_paired_buggy$log2FoldChange[idx_p][valid_p], t3_num$pub_lfc[valid_p], method = "spearman")
max_lfc_diff_paired <- max(abs(res_paired_buggy$log2FoldChange[idx_p][valid_p] - t3_num$pub_lfc[valid_p]))
med_lfc_diff_paired <- median(abs(res_paired_buggy$log2FoldChange[idx_p][valid_p] - t3_num$pub_lfc[valid_p]))
valid_padj_p <- !is.na(t3_num$pub_padj) & !is.na(res_paired_buggy$padj[idx_p])
r_padj_paired <- cor(res_paired_buggy$padj[idx_p][valid_padj_p], t3_num$pub_padj[valid_padj_p], method = "spearman")
max_padj_diff_paired <- max(abs(res_paired_buggy$padj[idx_p][valid_padj_p] - t3_num$pub_padj[valid_padj_p]))

# Check exact DEG counts (default alpha=0.1 padj from lfcShrink vs alpha=0.01)
up_p_def <- sum(res_paired_buggy$padj < 0.01 & res_paired_buggy$log2FoldChange > 0, na.rm = TRUE)
dn_p_def <- sum(res_paired_buggy$padj < 0.01 & res_paired_buggy$log2FoldChange < 0, na.rm = TRUE)
up2_p_def <- sum(res_paired_buggy$padj < 0.01 & res_paired_buggy$log2FoldChange > 2, na.rm = TRUE)
dn2_p_def <- sum(res_paired_buggy$padj < 0.01 & res_paired_buggy$log2FoldChange < -2, na.rm = TRUE)

# 2) Sensitivity: unpaired model ~ treatment (n=7 vs 7)
dds_unp <- DESeq(DESeqDataSetFromMatrix(cts_use, coldata, design = ~ treatment), quiet = TRUE)
res_unp_buggy <- lfcShrink(dds_unp, coef = "treatment_HgCl2_vs_control", type = "apeglm", quiet = TRUE)
dds_unp_rep <- dds_unp
counts(dds_unp_rep) <- counts(dds_unp, replaced = TRUE)
res_unp_fixed <- lfcShrink(dds_unp_rep, coef = "treatment_HgCl2_vs_control", type = "apeglm", quiet = TRUE)

idx_u <- match(t3_num$gene_id, rownames(res_unp_buggy))
valid_u <- !is.na(t3_num$pub_lfc) & !is.na(res_unp_buggy$log2FoldChange[idx_u])
r_lfc_unp <- cor(res_unp_buggy$log2FoldChange[idx_u][valid_u], t3_num$pub_lfc[valid_u], method = "spearman")
max_lfc_diff_unp <- max(abs(res_unp_buggy$log2FoldChange[idx_u][valid_u] - t3_num$pub_lfc[valid_u]))
med_lfc_diff_unp <- median(abs(res_unp_buggy$log2FoldChange[idx_u][valid_u] - t3_num$pub_lfc[valid_u]))
valid_padj_u <- !is.na(t3_num$pub_padj) & !is.na(res_unp_buggy$padj[idx_u])
r_padj_unp <- cor(res_unp_buggy$padj[idx_u][valid_padj_u], t3_num$pub_padj[valid_padj_u], method = "spearman")

up_u_def <- sum(res_unp_buggy$padj < 0.01 & res_unp_buggy$log2FoldChange > 0, na.rm = TRUE)
dn_u_def <- sum(res_unp_buggy$padj < 0.01 & res_unp_buggy$log2FoldChange < 0, na.rm = TRUE)
up2_u_def <- sum(res_unp_buggy$padj < 0.01 & res_unp_buggy$log2FoldChange > 2, na.rm = TRUE)
dn2_u_def <- sum(res_unp_buggy$padj < 0.01 & res_unp_buggy$log2FoldChange < -2, na.rm = TRUE)

rep_unp <- mcols(dds_unp)$replace
rep_unp[is.na(rep_unp)] <- FALSE
flips_unp <- !is.na(res_unp_buggy$log2FoldChange) & !is.na(res_unp_fixed$log2FoldChange) &
  (sign(res_unp_buggy$log2FoldChange) * sign(res_unp_fixed$log2FoldChange) < 0)
sig05_unp <- !is.na(res_unp_buggy$padj) & res_unp_buggy$padj < 0.05

cat("\n=== PMC11443822 MODEL FORENSIC COMPARISON VS PUBLISHED TABLE S3 ===\n")
cat("Published Table S3: 683 up, 512 down (padj<0.01); 119 up, 31 down (padj<0.01 & |LFC|>2)\n")
cat(sprintf("1) Paired (~ strain + treatment): max_cell=%d, n_replaced=%d | padj<0.01: %d up, %d down | |LFC|>2: %d up, %d down\n",
            max_cell_paired, n_rep_paired, up_p_def, dn_p_def, up2_p_def, dn2_p_def))
cat(sprintf("   vs Table S3: Spearman LFC=%.8f, med|diff|=%.3e, max|diff|=%.3e | Spearman padj=%.8f, max|padj diff|=%.3e\n",
            r_lfc_paired, med_lfc_diff_paired, max_lfc_diff_paired, r_padj_paired, max_padj_diff_paired))
cat(sprintf("2) Unpaired (~ treatment): max_cell=7, n_replaced=%d, total_flips=%d, sig05_flips=%d | padj<0.01: %d up, %d down | |LFC|>2: %d up, %d down\n",
            sum(rep_unp), sum(flips_unp), sum(sig05_unp & flips_unp), up_u_def, dn_u_def, up2_u_def, dn2_u_def))
cat(sprintf("   vs Table S3: Spearman LFC=%.8f, med|diff|=%.3e, max|diff|=%.3e | Spearman padj=%.8f\n",
            r_lfc_unp, med_lfc_diff_unp, max_lfc_diff_unp, r_padj_unp))

out <- list(
  pmcid = "PMC11443822",
  published_counts = list(up_01 = 683L, down_01 = 512L, up_01_lfc2 = 119L, down_01_lfc2 = 31L),
  paired_model = list(
    design = "~ strain + treatment",
    max_cell_size = as.integer(max_cell_paired),
    n_genes_tested = nrow(dds_paired),
    n_replaced = as.integer(n_rep_paired),
    up_01 = as.integer(up_p_def),
    down_01 = as.integer(dn_p_def),
    up_01_lfc2 = as.integer(up2_p_def),
    down_01_lfc2 = as.integer(dn2_p_def),
    spearman_lfc_vs_pub = r_lfc_paired,
    med_abs_lfc_diff_vs_pub = med_lfc_diff_paired,
    max_abs_lfc_diff_vs_pub = max_lfc_diff_paired,
    spearman_padj_vs_pub = r_padj_paired,
    max_abs_padj_diff_vs_pub = max_padj_diff_paired
  ),
  unpaired_sensitivity = list(
    design = "~ treatment",
    max_cell_size = 7L,
    n_genes_tested = nrow(dds_unp),
    n_replaced = as.integer(sum(rep_unp)),
    n_total_flips = as.integer(sum(flips_unp)),
    n_sig_flips = as.integer(sum(sig05_unp & flips_unp)),
    n_sig_delta_ge_1 = as.integer(sum(sig05_unp & abs(res_unp_fixed$log2FoldChange - res_unp_buggy$log2FoldChange) >= 1, na.rm = TRUE)),
    max_abs_delta_sig = max(abs(res_unp_fixed$log2FoldChange[sig05_unp] - res_unp_buggy$log2FoldChange[sig05_unp]), na.rm = TRUE),
    up_01 = as.integer(up_u_def),
    down_01 = as.integer(dn_u_def),
    up_01_lfc2 = as.integer(up2_u_def),
    down_01_lfc2 = as.integer(dn2_u_def),
    spearman_lfc_vs_pub = r_lfc_unp,
    med_abs_lfc_diff_vs_pub = med_lfc_diff_unp,
    max_abs_lfc_diff_vs_pub = max_lfc_diff_unp,
    spearman_padj_vs_pub = r_padj_unp
  )
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 10)
