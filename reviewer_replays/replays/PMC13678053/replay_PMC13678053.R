#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13678053)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13678053
# ---------------------------------------------------------------------------
# Standalone replay for PMC13678053 (Translational Oncology, 2026; DOI: 10.1016/j.tranon.2026.103064)
# Paper: "A renal cyst-clear cell renal cell carcinoma comorbidity analysis identifies a FOXM1-positive epithelial COL6A1-CD44 axis that remodels fibroblasts"
# Cohort: TCGA-KIRC (01 primary tumor vs 11 normal tissue, unstranded raw counts)
# Filter (exact from Methods): counts >= 10 in at least 5 samples
# Design: ~ condition (Tumor vs Normal)
# Shrinkage: DESeq2 + apeglm
# Paper DEG cutoff: padj < 0.05 & |log2FC| > 2.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()
rds_path <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "KIRC_clean.rds")
out_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13678053")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_json <- file.path(out_dir, "replay_result.json")

obj <- readRDS(rds_path)
meta <- obj$sample_meta
keep_samp <- meta$sample_type_code %in% c("01", "11")
meta <- meta[keep_samp, , drop = FALSE]
cnt  <- obj$counts[, keep_samp, drop = FALSE]
storage.mode(cnt) <- "integer"

meta$condition <- factor(ifelse(meta$sample_type_code == "01", "Tumor", "Normal"),
                         levels = c("Normal", "Tumor"))
rownames(meta) <- colnames(cnt)

cat(sprintf("PMC13678053 TCGA-KIRC loaded: %d genes x %d samples (Normal=%d, Tumor=%d)\n",
            nrow(cnt), ncol(cnt), sum(meta$condition == "Normal"), sum(meta$condition == "Tumor")))

# Exact Methods filter: "Genes with counts>=10 in at least five samples were retained."
keep_gene <- rowSums(cnt >= 10L) >= 5L
cnt_f <- cnt[keep_gene, , drop = FALSE]
gene_info <- obj$gene_info[match(rownames(cnt_f), obj$gene_info$gene_id), , drop = FALSE]
cat(sprintf("Genes after filter (counts>=10 in >=5 samples): %d of %d\n", nrow(cnt_f), nrow(cnt)))

dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)

coef_name <- "condition_Tumor_vs_Normal"
res_wald <- results(dds, name = coef_name)
res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

stopifnot(identical(res_bug$padj, res_fix$padj))

# Independent comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
mm <- model.matrix(~ condition, data = meta)
dge <- calcNormFactors(DGEList(counts = counts(dds)))
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_tt <- topTable(fit, coef = "conditionTumor", number = Inf, sort.by = "none")

norm_cnt <- counts(dds, normalized = TRUE)
idx_pos <- which(meta$condition == "Tumor")
idx_neg <- which(meta$condition == "Normal")
calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

df <- data.frame(
  gene_id   = rownames(dds),
  gene_name = gene_info$gene_name,
  gene_type = gene_info$gene_type,
  baseMean  = res_wald$baseMean,
  mle_lfc   = res_wald$log2FoldChange,
  buggy_lfc = res_bug$log2FoldChange,
  fixed_lfc = res_fix$log2FoldChange,
  pvalue    = res_wald$pvalue,
  padj      = res_wald$padj,
  is_replaced = is_rep,
  voom_lfc  = voom_tt[rownames(dds), "logFC"],
  voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
  stringsAsFactors = FALSE
)
df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
df$abs_delta <- abs(df$delta_lfc)
df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sig05     <- df$tested & df$padj < 0.05
df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
df$sig_flip  <- df$sig05 & df$sign_flip
df$deg_bug   <- df$sig05 & abs(df$buggy_lfc) > 2.0
df$deg_fix   <- df$sig05 & abs(df$fixed_lfc) > 2.0

n_genes_tested   <- sum(df$tested)
n_sig05          <- sum(df$sig05)
n_replaced       <- sum(df$is_replaced)
n_total_flips    <- sum(df$sign_flip)
n_sig_flips      <- sum(df$sig_flip)
n_sig_delta_ge_1 <- sum(df$sig05 & df$abs_delta >= 1.0)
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

sig_flips_df <- df[df$sig_flip, , drop = FALSE]
sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
sig_flips_df <- add_details(sig_flips_df)

voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

# Cross-check paper's 74 survival-screened shared genes + key mechanistic genes
paper_genes <- unique(c(
  "ZIC2","PAX6","GCKR","GOLGA6L2","PAEP","DNASE1L3","NKX2-5","MICALL2","COL4A4","LHX3",
  "CEP55","FOXM1","PCK1","CDH16","BSPRY","TFAP2A","HMGCS2","CYS1","KDF1","GIP","AMH",
  "SLC5A1","CHST6","CALML6","BUB1","IYD","LHX2","L1CAM","HOXA13","TF","NKX2-2","GATM",
  "DUSP9","CDK5RAP3","MNX1","ASPM","PTH","CTRC","ANLN","TRPM8","WNT9B","FOXE3","FREM1",
  "CCND1","CRP","RBPJL","PRRT2","GATA4","COL4A5","TFAP2C","CEL","CTLA4","PTPRN","PRDM16",
  "CRX","IL2RA","WT1","NR0B1","MKI67","ABCB11","PROX1","CACNA1B","RDH12","CASR","EIF4A1",
  "CDKN2A","APOL1","STRC","H3C12","RNU4ATAC","SMIM23","CYP21A2","G6PC1","ADGRV1",
  "COL6A1","CD44","SFRP2"
))
paper_sub <- df[df$gene_name %in% paper_genes, , drop = FALSE]
# Resolve duplicate symbols as in paper (smaller padj, then larger |buggy_lfc|)
paper_sub <- paper_sub[order(paper_sub$padj, -abs(paper_sub$buggy_lfc)), , drop = FALSE]
paper_sub <- paper_sub[!duplicated(paper_sub$gene_name), , drop = FALSE]
paper_sub <- paper_sub[order(-paper_sub$abs_delta), , drop = FALSE]
paper_sub <- add_details(paper_sub)
paper_affected <- paper_sub[paper_sub$is_replaced | paper_sub$abs_delta >= 0.1, , drop = FALSE]

classification <- if (n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

cat(sprintf("\n=== PMC13678053 SUMMARY ===\n"))
cat(sprintf("Classification: %s\n", classification))
cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_replaced=%d\n",
            sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced))
cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
            n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
cat(sprintf("limma-voom agrees with fixed: %d/%d | Wilcoxon AUC agrees with fixed: %d/%d\n",
            voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))
cat(sprintf("Paper DEG cutoff (padj<0.05 & |lfc|>2.0): buggy=%d, fixed=%d, only_buggy=%d, only_fixed=%d\n",
            sum(df$deg_bug), sum(df$deg_fix), sum(df$deg_bug & !df$deg_fix), sum(!df$deg_bug & df$deg_fix)))
cat(sprintf("Paper named 77 genes found=%d | replaced=%d | sig_flips=%d | delta>=0.5=%d\n",
            nrow(paper_sub), sum(paper_sub$is_replaced), sum(paper_sub$sig_flip), sum(paper_sub$abs_delta >= 0.5)))

if (nrow(sig_flips_df) > 0) {
  cat("\nTop 15 sig flips:\n")
  print(head(sig_flips_df[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 15))
}
if (nrow(paper_affected) > 0) {
  cat("\nPaper named genes affected by Cook replacement:\n")
  print(paper_affected[, c("gene_name","padj","buggy_lfc","fixed_lfc","abs_delta","sig_flip","deg_bug","deg_fix","voom_lfc","wilcox_auc","n_samples_replaced")])
}

out_obj <- list(
  pmcid = "PMC13678053",
  doi = "10.1016/j.tranon.2026.103064",
  classification = classification,
  dataset = rds_path,
  design = "~ condition (Tumor [01] vs Normal [11])",
  filter = "rowSums(counts >= 10) >= 5",
  shrinkage_type = "apeglm",
  n_samples = ncol(cnt_f),
  group_sizes = list(Normal = sum(meta$condition == "Normal"), Tumor = sum(meta$condition == "Tumor")),
  n_replaceable_samples = as.integer(sum(dds$replaceable)),
  n_genes_input = as.integer(nrow(cnt_f)),
  n_genes_tested = as.integer(n_genes_tested),
  n_sig05 = as.integer(n_sig05),
  n_replaced = as.integer(n_replaced),
  n_total_flips = as.integer(n_total_flips),
  n_sig_flips = as.integer(n_sig_flips),
  n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
  max_abs_delta_sig = round(max_abs_delta_sig, 6),
  max_abs_delta_all = round(max_abs_delta_all, 6),
  limma_voom_agree_sig_flips = sprintf("%d/%d", voom_agree_n, n_sig_flips),
  wilcoxon_auc_agree_sig_flips = sprintf("%d/%d", wilcox_agree_n, n_sig_flips),
  paper_cutoff_check = list(
    cutoff = "padj < 0.05 & |log2FC| > 2.0",
    n_deg_buggy = as.integer(sum(df$deg_bug)),
    n_deg_fixed = as.integer(sum(df$deg_fix)),
    n_only_buggy = as.integer(sum(df$deg_bug & !df$deg_fix)),
    n_only_fixed = as.integer(sum(!df$deg_bug & df$deg_fix)),
    n_sign_flips_at_cutoff = as.integer(sum(df$sig_flip & (df$deg_bug | df$deg_fix)))
  ),
  paper_named_genes_check = list(
    n_checked = nrow(paper_sub),
    n_replaced = as.integer(sum(paper_sub$is_replaced)),
    n_sig_flips = as.integer(sum(paper_sub$sig_flip)),
    n_deg_cutoff_discordant = as.integer(sum(paper_sub$deg_bug != paper_sub$deg_fix)),
    affected_genes = paper_affected[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","sig_flip","deg_bug","deg_fix","voom_lfc","wilcox_auc","n_samples_replaced","direction_label")]
  ),
  top_sig_flips = head(sig_flips_df[, c("gene_id","gene_name","gene_type","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced","direction_label")], 25),
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote:", out_json, "\n")
