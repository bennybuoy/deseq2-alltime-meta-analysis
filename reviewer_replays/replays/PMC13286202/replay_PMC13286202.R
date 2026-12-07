#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13286202)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13286202
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

datadir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13286202")

compute_wilcoxon_auc <- function(norm_mat, grp_vec, pos_level, neg_level) {
  pos_idx <- which(grp_vec == pos_level)
  neg_idx <- which(grp_vec == neg_level)
  n1 <- length(pos_idx)
  n0 <- length(neg_idx)
  apply(norm_mat, 1, function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

pub_path <- file.path(datadir, "GSE302161_AGASAC_PT_vs_HGA.diffexp_GSD_2kb.tsv.gz")
df_pub <- read.table(gzfile(pub_path), header = TRUE, check.names = FALSE)
raw_cols <- grep("^raw_cts\\.", colnames(df_pub), value = TRUE)
mat25 <- as.matrix(df_pub[, raw_cols])
storage.mode(mat25) <- "integer"
snames <- sub("^raw_cts\\.", "", raw_cols)
colnames(mat25) <- snames

# 3-level model matching published GSE302161_AGASAC_PT_vs_HGA.diffexp_GSD_2kb.tsv.gz:
# HGA (n=10), AGASAC_PT (n=11), AGASAC_NM (n=4)
grp25 <- ifelse(grepl("^h", snames), "HGA",
                ifelse(grepl("\\.2$", snames), "AGASAC_NM", "AGASAC_PT"))
cd25 <- data.frame(
  group = factor(grp25, levels = c("HGA", "AGASAC_PT", "AGASAC_NM")),
  row.names = snames
)

cat("=== Running DESeq2 on 25-sample 3-level model (~ group: HGA n=10, AGASAC_PT n=11, AGASAC_NM n=4) ===\n")
dds <- DESeqDataSetFromMatrix(countData = mat25, colData = cd25, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)

n_replaceable <- sum(colData(dds)$replaceable, na.rm = TRUE)
replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
actually_modified <- rowSums(raw_c != rep_c) > 0
cat(sprintf("Samples: %d | Replaceable: %d | mcols$replace TRUE: %d | Counts actually modified: %d / %d\n",
            ncol(dds), n_replaceable, sum(replaced_flag), sum(actually_modified), nrow(dds)))

res <- results(dds, contrast = c("group", "AGASAC_PT", "HGA"), alpha = 0.05)
coef_name <- "group_AGASAC_PT_vs_HGA"

# Buggy default lfcShrink
sh_bug <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

# Fixed replacement-consistent lfcShrink
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
sh_fix <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

# Ground truth: limma-voom with identical design matrix
mm <- model.matrix(~ group, data = cd25)
dge <- DGEList(counts = raw_c)
dge <- calcNormFactors(dge)
v <- voom(dge, mm, plot = FALSE)
fit <- lmFit(v, mm)
fit <- eBayes(fit)
voom_lfc <- fit$coefficients[, "groupAGASAC_PT"]

# Ground truth: Wilcoxon AUC on counts(dds, normalized=TRUE)
norm_c <- counts(dds, normalized = TRUE)
auc_vec <- compute_wilcoxon_auc(norm_c, as.character(cd25$group), "AGASAC_PT", "HGA")

df <- data.frame(
  gene = rownames(dds),
  baseMean = res$baseMean,
  pub_baseMean = df_pub$baseMean,
  mle_lfc = res$log2FoldChange,
  pub_mle_lfc = df_pub$log2FoldChange_no_shrink,
  pvalue = res$pvalue,
  padj = res$padj,
  pub_padj = df_pub$padj,
  replace_flag = replaced_flag,
  count_modified = actually_modified,
  lfc_bug = sh_bug$log2FoldChange,
  lfcSE_bug = sh_bug$lfcSE,
  lfc_fix = sh_fix$log2FoldChange,
  lfcSE_fix = sh_fix$lfcSE,
  pub_lfc = df_pub$log2FoldChange,
  delta = sh_bug$log2FoldChange - sh_fix$log2FoldChange,
  abs_delta = abs(sh_bug$log2FoldChange - sh_fix$log2FoldChange),
  voom_lfc = voom_lfc[rownames(dds)],
  wilcoxon_auc = auc_vec[rownames(dds)],
  stringsAsFactors = FALSE
)

# Published match diagnostics
cat(sprintf("Published match (27,493 genes): max|bm diff|=%.2e | cor(mle,pub_mle)=%.8f | max|mle-pub_mle|=%.2e\n",
            max(abs(df$baseMean - df$pub_baseMean), na.rm = TRUE),
            cor(df$mle_lfc, df$pub_mle_lfc, use = "complete.obs"),
            max(abs(df$mle_lfc - df$pub_mle_lfc), na.rm = TRUE)))
cat(sprintf("  cor(bug, pub_lfc)=%.6f | cor(fix, pub_lfc)=%.6f | med|bug-pub|=%.2e | med|fix-pub|=%.2e\n",
            cor(df$lfc_bug, df$pub_lfc, use = "complete.obs"),
            cor(df$lfc_fix, df$pub_lfc, use = "complete.obs"),
            median(abs(df$lfc_bug - df$pub_lfc), na.rm = TRUE),
            median(abs(df$lfc_fix - df$pub_lfc), na.rm = TRUE)))
cat(sprintf("  On replaced genes (%d): cor(bug, pub)=%.6f | cor(fix, pub)=%.6f | med|bug-pub|=%.2e | med|fix-pub|=%.2e\n",
            sum(df$count_modified),
            cor(df$lfc_bug[df$count_modified], df$pub_lfc[df$count_modified], use = "complete.obs"),
            cor(df$lfc_fix[df$count_modified], df$pub_lfc[df$count_modified], use = "complete.obs"),
            median(abs(df$lfc_bug[df$count_modified] - df$pub_lfc[df$count_modified]), na.rm = TRUE),
            median(abs(df$lfc_fix[df$count_modified] - df$pub_lfc[df$count_modified]), na.rm = TRUE)))

# Check where bug and pub_lfc differ
diff_bp <- abs(df$lfc_bug - df$pub_lfc)
big_diff <- df[is.finite(diff_bp) & diff_bp > 0.1, ]
cat(sprintf("  Genes with |bug - pub| > 0.1: %d (of which sig padj<0.05: %d; count_modified: %d)\n",
            nrow(big_diff), sum(!is.na(big_diff$padj) & big_diff$padj < 0.05), sum(big_diff$count_modified)))

valid <- is.finite(df$lfc_bug) & is.finite(df$lfc_fix)
sig <- valid & !is.na(df$padj) & df$padj < 0.05
flip_all <- valid & (sign(df$lfc_bug) != sign(df$lfc_fix)) & (df$lfc_bug != 0) & (df$lfc_fix != 0)
flip_sig <- sig & flip_all

deg_bug <- sig & abs(df$lfc_bug) >= 1.0
deg_fix <- sig & abs(df$lfc_fix) >= 1.0
deg_fp <- sum(deg_bug & !deg_fix)
deg_fn <- sum(!deg_bug & deg_fix)

sig_flips_df <- df[flip_sig, , drop = FALSE]
sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
all_flips_df <- df[flip_all, , drop = FALSE]
all_flips_df <- all_flips_df[order(-all_flips_df$abs_delta), , drop = FALSE]

voom_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$voom_lfc) == sign(sig_flips_df$lfc_fix)) else 0L
auc_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$wilcoxon_auc - 0.5) == sign(sig_flips_df$lfc_fix)) else 0L
voom_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$voom_lfc) == sign(all_flips_df$lfc_fix)) else 0L
auc_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$wilcoxon_auc - 0.5) == sign(all_flips_df$lfc_fix)) else 0L

n_sig_delta_ge_1 <- sum(sig & df$abs_delta >= 1.0)
max_abs_delta_sig <- if (sum(sig) > 0) max(df$abs_delta[sig]) else 0
max_abs_delta_all <- if (sum(valid) > 0) max(df$abs_delta[valid]) else 0

cat(sprintf("\nTotal sign flips: %d | Sig (padj<0.05) sign flips: %d | Sig |delta|>=1: %d\n",
            sum(flip_all), sum(flip_sig), n_sig_delta_ge_1))
cat(sprintf("max|delta| (sig): %.4f | max|delta| (all): %.4f | DEGs (padj<0.05, |LFC|>=1): bug=%d fix=%d (FP=%d FN=%d)\n",
            max_abs_delta_sig, max_abs_delta_all, sum(deg_bug), sum(deg_fix), deg_fp, deg_fn))
if (nrow(sig_flips_df) > 0) {
  cat(sprintf("SIG FLIPS ground truth: limma-voom=%d/%d (%.1f%%) | Wilcoxon AUC=%d/%d (%.1f%%)\n",
              voom_agree_sig, nrow(sig_flips_df), 100 * voom_agree_sig / nrow(sig_flips_df),
              auc_agree_sig, nrow(sig_flips_df), 100 * auc_agree_sig / nrow(sig_flips_df)))
  for (i in seq_len(min(25, nrow(sig_flips_df)))) {
    r <- sig_flips_df[i, ]
    cat(sprintf("  FLIP %-18s padj=%.3e | bug=%+.4f -> fix=%+.4f | pub=%+.4f | |d|=%.4f | voom=%+.3f | AUC=%.3f\n",
                r$gene, r$padj, r$lfc_bug, r$lfc_fix, r$pub_lfc, r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
  }
}

out_obj <- list(
  pmcid = "PMC13286202",
  contrast = "AGASAC_PT_vs_HGA",
  design = "~ group (3-level: HGA n=10, AGASAC_PT n=11, AGASAC_NM n=4)",
  n_samples = ncol(dds),
  n_replaceable = as.integer(n_replaceable),
  n_genes_tested = nrow(dds),
  n_replaced_mcols_flag = as.integer(sum(replaced_flag)),
  n_replaced = as.integer(sum(actually_modified)),
  n_total_flips = as.integer(sum(flip_all)),
  n_sig_flips = as.integer(sum(flip_sig)),
  n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
  max_abs_delta_sig = max_abs_delta_sig,
  max_abs_delta_all = max_abs_delta_all,
  deg_bug_count = as.integer(sum(deg_bug)),
  deg_fix_count = as.integer(sum(deg_fix)),
  deg_fp = as.integer(deg_fp),
  deg_fn = as.integer(deg_fn),
  voom_agree_sig_flips = as.integer(voom_agree_sig),
  wilcoxon_auc_agree_sig_flips = as.integer(auc_agree_sig),
  voom_agree_all_flips = as.integer(voom_agree_all),
  wilcoxon_auc_agree_all_flips = as.integer(auc_agree_all),
  published_verification = list(
    n_pub_rows = nrow(df_pub),
    max_abs_diff_baseMean = max(abs(df$baseMean - df$pub_baseMean), na.rm = TRUE),
    cor_mle_vs_pub_mle = cor(df$mle_lfc, df$pub_mle_lfc, use = "complete.obs"),
    cor_lfc_bug_vs_pub = cor(df$lfc_bug, df$pub_lfc, use = "complete.obs"),
    cor_lfc_fix_vs_pub = cor(df$lfc_fix, df$pub_lfc, use = "complete.obs"),
    cor_lfc_bug_vs_pub_replaced = cor(df$lfc_bug[df$count_modified], df$pub_lfc[df$count_modified], use = "complete.obs"),
    cor_lfc_fix_vs_pub_replaced = cor(df$lfc_fix[df$count_modified], df$pub_lfc[df$count_modified], use = "complete.obs"),
    median_abs_diff_lfc_bug_vs_pub = median(abs(df$lfc_bug - df$pub_lfc), na.rm = TRUE),
    median_abs_diff_lfc_bug_vs_pub_replaced = median(abs(df$lfc_bug[df$count_modified] - df$pub_lfc[df$count_modified]), na.rm = TRUE)
  ),
  sig_flip_genes = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 30) else list(),
  all_flip_genes = if (nrow(all_flips_df) > 0) head(all_flips_df, 20) else list()
)
out_json <- file.path(datadir, "replay_PMC13286202_out.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nSaved:", out_json, "\n")
