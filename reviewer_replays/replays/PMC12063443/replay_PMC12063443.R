#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12063443)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12063443
# ---------------------------------------------------------------------------
# Standalone replay for PMC12063443 (Companion Animal Health and Genetics, 2025; DOI: 10.1186/s40575-025-00141-2)
# Paper: "Differential gene expression analysis in French bulldog high grade oligodendroglioma:
#         breed-associated differences in tumor and tumor microenvironment gene expression"
# Dataset: NCBI GEO GSE284559 (GSE284559_RawCountsArnold.txt.gz)
# Design: ~ breed (French_bulldog n=11 vs Control [4 boxers + 3 Boston terriers] n=7; both >= 7)
# Shrinkage: DESeq2 + lfcShrink(type = "apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12063443")
cnt_path <- file.path(data_dir, "GSE284559_RawCountsArnold.txt.gz")
out_json <- file.path(data_dir, "replay_result.json")

raw_df <- read.delim(gzfile(cnt_path), header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- raw_df[[1]]
cnt <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cnt) <- gene_ids
storage.mode(cnt) <- "integer"

# Exact sample-to-breed mapping verified from GSE284559_series_matrix.txt.gz (!Sample_description & !Sample_characteristics_ch1)
fbd_samples <- c("16-155-1", "13-062-1B", "15-220-1A", "15-055-1", "15-052-1",
                 "15-021-1B", "10-220-B", "13-062-1A", "13-304-1B", "16-440-1", "16-368-1")
ctrl_samples <- c("15-091", "15-289", "15-348", "15-351", "16-012", "16-100", "17-111")

stopifnot(setequal(colnames(cnt), c(fbd_samples, ctrl_samples)))
cnt <- cnt[, c(fbd_samples, ctrl_samples), drop = FALSE]

meta <- data.frame(
  sample_id = colnames(cnt),
  breed = factor(
    ifelse(colnames(cnt) %in% fbd_samples, "French_bulldog", "Control"),
    levels = c("Control", "French_bulldog")
  ),
  row.names = colnames(cnt),
  stringsAsFactors = FALSE
)

cat(sprintf("PMC12063443 GSE284559 loaded: %d genes x %d samples (French_bulldog=%d, Control=%d)\n",
            nrow(cnt), ncol(cnt), sum(meta$breed == "French_bulldog"), sum(meta$breed == "Control")))

# Paper states "45 of the 29,993 annotated genes were differentially expressed"; no pre-filter is reported
dds <- DESeqDataSetFromMatrix(countData = cnt, colData = meta, design = ~ breed)
dds <- DESeq(dds, quiet = TRUE)

coef_name <- "breed_French_bulldog_vs_Control"
res_wald <- results(dds, name = coef_name)
res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

stopifnot(identical(res_bug$padj, res_fix$padj))

# Independent comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
# Filter zero-count genes for voom stability, then map back
nonzero <- rowSums(counts(dds)) > 0
mm <- model.matrix(~ breed, data = meta)
dge <- calcNormFactors(DGEList(counts = counts(dds)[nonzero, , drop = FALSE]))
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_tt <- topTable(fit, coef = "breedFrench_bulldog", number = Inf, sort.by = "none")

voom_lfc <- rep(NA_real_, nrow(dds))
names(voom_lfc) <- rownames(dds)
voom_lfc[rownames(voom_tt)] <- voom_tt$logFC
voom_padj <- rep(NA_real_, nrow(dds))
names(voom_padj) <- rownames(dds)
voom_padj[rownames(voom_tt)] <- voom_tt$adj.P.Val

norm_cnt <- counts(dds, normalized = TRUE)
idx_pos <- which(meta$breed == "French_bulldog")
idx_neg <- which(meta$breed == "Control")
calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

gene_symbol <- sub("^[^_]+_", "", rownames(dds))

df <- data.frame(
  gene_id     = rownames(dds),
  gene_symbol = gene_symbol,
  baseMean    = res_wald$baseMean,
  mle_lfc     = res_wald$log2FoldChange,
  buggy_lfc   = res_bug$log2FoldChange,
  buggy_lfcSE = res_bug$lfcSE,
  fixed_lfc   = res_fix$log2FoldChange,
  fixed_lfcSE = res_fix$lfcSE,
  pvalue      = res_wald$pvalue,
  padj        = res_wald$padj,
  is_replaced = is_rep,
  voom_lfc    = voom_lfc,
  voom_padj   = voom_padj,
  stringsAsFactors = FALSE
)
df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
df$abs_delta <- abs(df$delta_lfc)
df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sig05     <- df$tested & df$padj < 0.05
df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
df$sig_flip  <- df$sig05 & df$sign_flip

n_genes_tested    <- sum(df$tested)
n_sig05           <- sum(df$sig05)
n_replaced        <- sum(df$is_replaced)
n_total_flips     <- sum(df$sign_flip)
n_sig_flips       <- sum(df$sig_flip)
n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

add_details <- function(sub_df) {
  if (nrow(sub_df) == 0) return(sub_df)
  sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
  sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
  sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
  sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
  sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
  sub_df
}

sig_flips_df <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
sig_replaced_df <- add_details(df[df$sig05 & df$is_replaced, , drop = FALSE][order(-df$abs_delta[df$sig05 & df$is_replaced]), , drop = FALSE])
top_flips_all_df <- add_details(head(df[df$sign_flip, , drop = FALSE][order(df$padj[df$sign_flip]), , drop = FALSE], 20))

voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

# Published Table 2A & 2B cross-check
pub_genes <- c("FGF4", "DLA88", "HSP90AB1", "TOM1L2", "SCN11A", "PTP4A1", "CMPK1",
               "ZCRB1", "POLH", "SNX14", "PSMB1", "LMBRD1", "MAPK6", "HOXD8",
               "PNKP", "BRAT1", "SLC12A4", "MBD6", "ARHGAP31", "KLHDC7B", "KAT2B",
               "ANGPTL7", "RPS3A", "TMEM229A", "LOC480492", "CCDC78", "HIP1",
               "KY", "STK32B", "ITGA9", "LOXL4")
pub_sub <- add_details(df[df$gene_symbol %in% pub_genes, , drop = FALSE])
pub_sub <- pub_sub[order(pub_sub$padj), , drop = FALSE]

classification <- if (n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

cat(sprintf("\n=== PMC12063443 SUMMARY ===\n"))
cat(sprintf("Classification: %s\n", classification))
cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_replaced=%d\n",
            sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced))
cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
            n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
cat(sprintf("limma-voom agrees with fixed (sig flips): %d/%d | Wilcoxon AUC agrees with fixed: %d/%d\n",
            voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))

cat("\nALL significant genes (padj < 0.05) that had Cook's replacement:\n")
if (nrow(sig_replaced_df) > 0) {
  print(sig_replaced_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","sig_flip","voom_lfc","wilcox_auc","n_samples_replaced")])
} else {
  cat("  (none)\n")
}

cat("\nPublished Table 2A/2B cross-check (matching symbols):\n")
print(pub_sub[, c("gene_symbol","baseMean","buggy_lfc","buggy_lfcSE","fixed_lfc","mle_lfc","padj","is_replaced","abs_delta","sig_flip")])

if (nrow(sig_flips_df) > 0) {
  cat("\nSignificant flips:\n")
  print(sig_flips_df[, c("gene_id","gene_symbol","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")])
} else if (nrow(top_flips_all_df) > 0) {
  cat("\nTop non-sig flips (by padj):\n")
  print(head(top_flips_all_df[, c("gene_id","gene_symbol","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","n_samples_replaced")], 10))
}

out_obj <- list(
  pmcid = "PMC12063443",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_samples = ncol(dds),
  n_replaceable_samples = sum(dds$replaceable),
  cell_counts = as.list(table(meta$breed)),
  design_formula = "~ breed",
  coef = coef_name,
  n_genes_input = nrow(dds),
  n_genes_tested = n_genes_tested,
  n_sig05 = n_sig05,
  n_replaced = n_replaced,
  n_sig_replaced = nrow(sig_replaced_df),
  n_total_flips = n_total_flips,
  n_sig_flips = n_sig_flips,
  n_sig_delta_ge_1 = n_sig_delta_ge_1,
  max_abs_delta_sig = max_abs_delta_sig,
  max_abs_delta_all = max_abs_delta_all,
  voom_agree_sig_flips = voom_agree_n,
  wilcox_agree_sig_flips = wilcox_agree_n,
  sig_flips = sig_flips_df,
  sig_replaced = sig_replaced_df,
  published_table_check = pub_sub
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON:", out_json, "\n")
