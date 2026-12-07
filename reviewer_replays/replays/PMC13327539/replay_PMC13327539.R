#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13327539)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13327539
# ---------------------------------------------------------------------------
# Standalone replay for PMC13327539 (Journal of Experimental Biology, 2026; DOI: 10.1242/jeb.252287)
# Paper: "Prenatal acoustic communication triggers adaptive vascular programming in the developing avian brain"
# Dataset: NCBI GEO GSE313742 (per-sample raw counts from DESeq2 dds_treat + sample metadata)
#          + GitHub praxsubba/Heat_Call_Reprogramming_Bulk_RNA_Seq
# Design: ~ sex + condition (n=19: F_treat=7 [replaceable], M_cont=7 [replaceable], M_treat=3, F_cont=2)
# Shrinkage: DESeq2 + lfcShrink(dds_treat, res = res_global, coef = "condition_treatment_vs_control", type = "apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13327539")
raw_dir  <- file.path(data_dir, "raw")
meta_path <- file.path(data_dir, "github", "sample_metadata.csv")
hypo_path <- file.path(data_dir, "github", "DeSeq2_hypothalamus_genes.csv")
out_json  <- file.path(data_dir, "replay_result.json")

meta <- read.csv(meta_path, stringsAsFactors = FALSE)
meta$sampleID <- sprintf("%02d", as.integer(meta$sampleID))

# Load per-sample raw count CSVs exported from counts(dds_treat, normalized = FALSE)
raw_files <- sort(list.files(raw_dir, pattern = "_raw_counts\\.csv\\.gz$", full.names = TRUE))
stopifnot(length(raw_files) == 19L)

get_rep_id <- function(fn) sub(".*_Rep_([0-9]+)_raw_counts\\.csv\\.gz$", "\\1", basename(fn))
file_ids <- sapply(raw_files, get_rep_id)
names(raw_files) <- file_ids

stopifnot(setequal(file_ids, meta$sampleID))
raw_files <- raw_files[meta$sampleID]

first_df <- read.csv(gzfile(raw_files[1]), stringsAsFactors = FALSE)
genes <- first_df$gene
cnt <- matrix(0L, nrow = length(genes), ncol = length(raw_files),
              dimnames = list(genes, meta$sampleID))
for (sid in meta$sampleID) {
  d <- read.csv(gzfile(raw_files[sid]), stringsAsFactors = FALSE)
  stopifnot(identical(d$gene, genes))
  vals <- d$raw_counts
  stopifnot(all(vals == floor(vals)))
  cnt[, sid] <- as.integer(vals)
}

# Match exact factor coding in scripts/global_rnaseq_deseq2_pipeline.R (lines 174-186)
meta$sex <- factor(meta$sex)
cd <- tolower(as.character(meta$condition))
cd[cd %in% c("control", "ctrl", "cont", "c", "0")] <- "control"
cd[cd %in% c("treatment", "treated", "treat", "t", "1", "heat")] <- "treatment"
meta$condition <- factor(cd, levels = c("control", "treatment"))
rownames(meta) <- meta$sampleID

cat(sprintf("PMC13327539 GSE313742 loaded: %d genes x %d samples\n", nrow(cnt), ncol(cnt)))
print(table(meta$sex, meta$condition))

# Verify filter (already applied when GEO counts were exported: rowSums >= 10)
keep <- rowSums(cnt) >= 10L
cnt <- cnt[keep, , drop = FALSE]

# Fit exact primary model: ~ sex + condition (global_rnaseq_deseq2_pipeline.R lines 165-218)
set.seed(1)
dds_treat <- DESeqDataSetFromMatrix(countData = cnt, colData = meta, design = ~ sex + condition)
dds_treat <- DESeq(dds_treat, quiet = TRUE)

# Verify replaceable vector matches author's GitHub sample_metadata.csv!
stopifnot(identical(as.logical(dds_treat$replaceable), as.logical(meta$replaceable)))
cat(sprintf("Author replaceable vector EXACTLY reproduced: %d/%d replaceable samples\n",
            sum(dds_treat$replaceable), ncol(dds_treat)))

# LRT (used for paper's 49 DEGs & Figure 2A)
dds_lrt <- DESeq(dds_treat, test = "LRT", reduced = ~ sex, quiet = TRUE)
res_lrt <- results(dds_lrt, alpha = 0.05)

# Wald + apeglm shrinkage (exact lines 217-218 of global_rnaseq_deseq2_pipeline.R)
coef_name <- "condition_treatment_vs_control"
res_global <- results(dds_treat, alpha = 0.05)
res_bug <- suppressWarnings(lfcShrink(dds_treat, res = res_global, coef = coef_name, type = "apeglm", quiet = TRUE))

dds_rep <- dds_treat
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds_treat, replaced = TRUE)
}
res_fix <- suppressWarnings(lfcShrink(dds_rep, res = res_global, coef = coef_name, type = "apeglm", quiet = TRUE))
stopifnot(identical(res_bug$padj, res_fix$padj))

# Independent comparators: limma-voom (~ sex + condition) and Wilcoxon AUC (overall & within-sex weighted)
mm <- model.matrix(~ sex + condition, data = meta)
dge <- calcNormFactors(DGEList(counts = counts(dds_treat)))
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_tt <- topTable(fit, coef = "conditiontreatment", number = Inf, sort.by = "none")

norm_cnt <- counts(dds_treat, normalized = TRUE)
calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}
# Sex-stratified Mann-Whitney AUC (weighted by n_treat * n_ctrl in each sex stratum) + overall AUC
idx_pos_all <- which(meta$condition == "treatment")
idx_neg_all <- which(meta$condition == "control")
idx_pos_F <- which(meta$condition == "treatment" & meta$sex == "F")
idx_neg_F <- which(meta$condition == "control"   & meta$sex == "F")
idx_pos_M <- which(meta$condition == "treatment" & meta$sex == "M")
idx_neg_M <- which(meta$condition == "control"   & meta$sex == "M")
calc_strat_auc <- function(vals) {
  wF <- length(idx_pos_F) * length(idx_neg_F)
  wM <- length(idx_pos_M) * length(idx_neg_M)
  (wF * calc_wilcox_auc(vals, idx_pos_F, idx_neg_F) + wM * calc_wilcox_auc(vals, idx_pos_M, idx_neg_M)) / (wF + wM)
}

raw_c <- counts(dds_treat, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds_treat)) counts(dds_treat, replaced = TRUE) else raw_c
is_rep <- if ("replace" %in% colnames(mcols(dds_treat))) !is.na(mcols(dds_treat)$replace) & mcols(dds_treat)$replace else rep(FALSE, nrow(dds_treat))

df <- data.frame(
  gene_id      = rownames(dds_treat),
  baseMean     = res_global$baseMean,
  mle_lfc      = res_global$log2FoldChange,
  buggy_lfc    = res_bug$log2FoldChange,
  fixed_lfc    = res_fix$log2FoldChange,
  pvalue       = res_global$pvalue,
  padj         = res_global$padj,
  lrt_pvalue   = res_lrt$pvalue,
  lrt_padj     = res_lrt$padj,
  is_replaced  = is_rep,
  voom_lfc     = voom_tt[rownames(dds_treat), "logFC"],
  voom_padj    = voom_tt[rownames(dds_treat), "adj.P.Val"],
  stringsAsFactors = FALSE
)
df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
df$abs_delta <- abs(df$delta_lfc)
df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sig05     <- df$tested & df$padj < 0.05
df$lrt_sig05 <- !is.na(df$lrt_padj) & df$lrt_padj < 0.05 & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
df$sig_flip  <- df$sig05 & df$sign_flip
df$lrt_sig_flip <- df$lrt_sig05 & (df$buggy_lfc * df$fixed_lfc < 0)

add_details <- function(sub_df) {
  if (nrow(sub_df) == 0) return(sub_df)
  sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos_all, idx_neg_all))
  sub_df$wilcox_auc_sex_strat <- sapply(sub_df$gene_id, function(g) calc_strat_auc(norm_cnt[g, ]))
  sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
  sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
  sub_df$wilcox_strat_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc_sex_strat > 0.5, sub_df$wilcox_auc_sex_strat < 0.5)
  sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
  sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
  sub_df
}

n_genes_tested    <- sum(df$tested)
n_sig05           <- sum(df$sig05)
n_lrt_sig05       <- sum(df$lrt_sig05)
n_replaced        <- sum(df$is_replaced)
n_total_flips     <- sum(df$sign_flip)
n_sig_flips       <- sum(df$sig_flip)
n_lrt_sig_flips   <- sum(df$lrt_sig_flip)
n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
n_lrt_sig_delta_ge_1 <- sum(df$lrt_sig05 & df$abs_delta >= 1.0)
max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
max_abs_delta_lrt_sig <- if (any(df$lrt_sig05)) max(df$abs_delta[df$lrt_sig05], na.rm = TRUE) else 0
max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

sig_flips_df <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
lrt_sig_flips_df <- add_details(df[df$lrt_sig_flip, , drop = FALSE][order(-df$abs_delta[df$lrt_sig_flip]), , drop = FALSE])
sig_replaced_df <- add_details(df[(df$sig05 | df$lrt_sig05) & df$is_replaced, , drop = FALSE])
if (nrow(sig_replaced_df) > 0) sig_replaced_df <- sig_replaced_df[order(-sig_replaced_df$abs_delta), , drop = FALSE]

voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L
wilcox_strat_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_strat_agrees_fixed, na.rm = TRUE) else 0L

# Also run targeted 143-gene hypothalamus subset (targeted_hypothalamus_deseq2_pipeline.R)
hypo_genes <- unique(read.csv(hypo_path, stringsAsFactors = FALSE)$gene)
hypo_present <- intersect(rownames(cnt), hypo_genes)
set.seed(1)
dds_hypo <- DESeqDataSetFromMatrix(countData = cnt[hypo_present, , drop = FALSE], colData = meta, design = ~ sex + condition)
dds_hypo <- DESeq(dds_hypo, quiet = TRUE)
res_hypo_w <- results(dds_hypo, alpha = 0.05)
res_hypo_bug <- suppressWarnings(lfcShrink(dds_hypo, res = res_hypo_w, coef = coef_name, type = "apeglm", quiet = TRUE))
dds_hypo_rep <- dds_hypo
if ("replaceCounts" %in% assayNames(dds_hypo_rep)) counts(dds_hypo_rep) <- counts(dds_hypo, replaced = TRUE)
res_hypo_fix <- suppressWarnings(lfcShrink(dds_hypo_rep, res = res_hypo_w, coef = coef_name, type = "apeglm", quiet = TRUE))
hypo_replaced <- sum(!is.na(mcols(dds_hypo)$replace) & mcols(dds_hypo)$replace)
hypo_sig_flips <- sum(!is.na(res_hypo_w$padj) & res_hypo_w$padj < 0.05 & (res_hypo_bug$log2FoldChange * res_hypo_fix$log2FoldChange < 0), na.rm = TRUE)
hypo_total_flips <- sum(!is.na(res_hypo_w$padj) & (res_hypo_bug$log2FoldChange * res_hypo_fix$log2FoldChange < 0), na.rm = TRUE)

classification <- if (n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (n_sig_flips > 0L || n_lrt_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else {
  "REPLAYED_SHIFT_ONLY"
}

cat(sprintf("\n=== PMC13327539 SUMMARY (Global ~ sex + condition) ===\n"))
cat(sprintf("Classification: %s\n", classification))
cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05(Wald)=%d | n_sig05(LRT)=%d | n_replaced=%d\n",
            sum(dds_treat$replaceable), n_genes_tested, n_sig05, n_lrt_sig05, n_replaced))
cat(sprintf("n_total_flips=%d | n_sig_flips(Wald)=%d | n_sig_flips(LRT)=%d | n_sig_delta_ge_1(Wald)=%d | max_abs_delta_sig(Wald)=%.4f | max_abs_delta_sig(LRT)=%.4f | max_abs_delta_all=%.4f\n",
            n_total_flips, n_sig_flips, n_lrt_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_lrt_sig, max_abs_delta_all))
cat(sprintf("limma-voom agrees with fixed (Wald sig flips): %d/%d | Wilcoxon overall: %d/%d | Wilcoxon sex-strat: %d/%d\n",
            voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips, wilcox_strat_agree_n, n_sig_flips))
cat(sprintf("Targeted hypothalamus subset (%d genes): n_replaced=%d, n_total_flips=%d, n_sig_flips=%d\n",
            length(hypo_present), hypo_replaced, hypo_total_flips, hypo_sig_flips))

if (nrow(sig_flips_df) > 0) {
  cat("\nWald significant flips:\n")
  print(sig_flips_df[, c("gene_id","padj","lrt_padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","wilcox_auc_sex_strat","n_samples_replaced")])
}
if (nrow(sig_replaced_df) > 0) {
  cat("\nSignificant (Wald or LRT) genes with Cook's replacement:\n")
  print(sig_replaced_df[, c("gene_id","padj","lrt_padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","sig_flip","lrt_sig_flip","voom_lfc","wilcox_auc_sex_strat","n_samples_replaced")])
}

# Paper cross-check: named contractile genes & TPM1
named_genes <- c("TPM1", "TPM2", "TPM4", "ACTC1", "ACTA1", "MYL2", "MYL3", "TNNC1", "TNNT2", "DES", "LMNA")
named_sub <- df[df$gene_id %in% named_genes, c("gene_id","baseMean","mle_lfc","buggy_lfc","fixed_lfc","padj","lrt_padj","is_replaced","abs_delta")]
cat("\nPaper named genes cross-check:\n")
print(named_sub[order(named_sub$lrt_padj), ])

out_obj <- list(
  pmcid = "PMC13327539",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_samples = ncol(dds_treat),
  n_replaceable_samples = sum(dds_treat$replaceable),
  cell_counts = list(F_treatment = 7L, M_control = 7L, M_treatment = 3L, F_control = 2L),
  design_formula = "~ sex + condition",
  coef = coef_name,
  n_genes_input = nrow(dds_treat),
  n_genes_tested = n_genes_tested,
  n_sig05_wald = n_sig05,
  n_sig05_lrt = n_lrt_sig05,
  n_replaced = n_replaced,
  n_sig_replaced = nrow(sig_replaced_df),
  n_total_flips = n_total_flips,
  n_sig_flips = n_sig_flips,
  n_lrt_sig_flips = n_lrt_sig_flips,
  n_sig_delta_ge_1 = n_sig_delta_ge_1,
  n_lrt_sig_delta_ge_1 = n_lrt_sig_delta_ge_1,
  max_abs_delta_sig = max_abs_delta_sig,
  max_abs_delta_lrt_sig = max_abs_delta_lrt_sig,
  max_abs_delta_all = max_abs_delta_all,
  voom_agree_sig_flips = voom_agree_n,
  wilcox_agree_sig_flips = wilcox_agree_n,
  wilcox_strat_agree_sig_flips = wilcox_strat_agree_n,
  targeted_hypothalamus = list(
    n_genes = length(hypo_present),
    n_replaced = hypo_replaced,
    n_total_flips = hypo_total_flips,
    n_sig_flips = hypo_sig_flips
  ),
  sig_flips = sig_flips_df,
  lrt_sig_flips = lrt_sig_flips_df,
  sig_replaced = sig_replaced_df,
  named_genes_check = named_sub
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON:", out_json, "\n")
