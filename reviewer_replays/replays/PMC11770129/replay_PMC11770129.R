#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11770129)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11770129
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

datadir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11770129")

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

run_contrast_audit <- function(counts_mat, coldata, design_formula, contrast_vec,
                               group_col, pos_level, neg_level,
                               keep_genes = NULL, min_norm_count = 10, min_samples = NULL,
                               pub_df = NULL, label = "contrast") {
  cat("\n============================================================\n")
  cat("CONTRAST:", label, "\n")
  cat("============================================================\n")

  dds0 <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = design_formula)
  dds0 <- estimateSizeFactors(dds0)
  if (!is.null(keep_genes)) {
    keep <- rownames(dds0) %in% keep_genes
    cat(sprintf("Pre-filter (published gene set): kept %d / %d genes\n", sum(keep), nrow(dds0)))
  } else {
    if (is.null(min_samples)) min_samples <- min(table(coldata[[group_col]]))
    keep <- rowSums(counts(dds0, normalized = TRUE) >= min_norm_count) >= min_samples
    cat(sprintf("Pre-filter: kept %d / %d genes (norm >= %d in >= %d samples)\n",
                sum(keep), nrow(dds0), min_norm_count, min_samples))
  }
  dds <- dds0[keep, ]
  dds <- DESeq(dds)

  n_replaceable <- sum(colData(dds)$replaceable, na.rm = TRUE)
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replace_flag <- sum(replaced_flag)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- counts(dds, replaced = TRUE)
  actually_modified <- rowSums(raw_c != rep_c) > 0
  n_actually_modified <- sum(actually_modified)
  cat(sprintf("Samples: %d | Replaceable: %d | mcols$replace TRUE: %d | Counts actually modified: %d / %d\n",
              ncol(dds), n_replaceable, n_replace_flag, n_actually_modified, nrow(dds)))

  res <- results(dds, contrast = contrast_vec, alpha = 0.05)
  coef_name <- resultsNames(dds)[2]
  cat("Shrinking coef:", coef_name, "(type='apeglm')\n")

  # Buggy default lfcShrink (unreplaced raw counts vs replaced dispersions/sizeFactors)
  sh_bug <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # Replacement-consistent fixed lfcShrink
  dds_rep <- dds
  counts(dds_rep) <- rep_c
  sh_fix <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # Independent ground truth: limma-voom with identical design matrix
  mm <- model.matrix(design_formula, data = coldata)
  dge <- DGEList(counts = raw_c)
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- lmFit(v, mm)
  fit <- eBayes(fit)
  voom_lfc <- fit$coefficients[, 2]

  # Independent ground truth: Wilcoxon AUC on library-size-normalized counts
  norm_c <- counts(dds, normalized = TRUE)
  auc_vec <- compute_wilcoxon_auc(norm_c, as.character(coldata[[group_col]]), pos_level, neg_level)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res$baseMean,
    mle_lfc = res$log2FoldChange,
    pvalue = res$pvalue,
    padj = res$padj,
    replace_flag = replaced_flag,
    count_modified = actually_modified,
    lfc_bug = sh_bug$log2FoldChange,
    lfcSE_bug = sh_bug$lfcSE,
    lfc_fix = sh_fix$log2FoldChange,
    lfcSE_fix = sh_fix$lfcSE,
    delta = sh_bug$log2FoldChange - sh_fix$log2FoldChange,
    abs_delta = abs(sh_bug$log2FoldChange - sh_fix$log2FoldChange),
    voom_lfc = voom_lfc[rownames(dds)],
    wilcoxon_auc = auc_vec[rownames(dds)],
    stringsAsFactors = FALSE
  )

  pub_check <- list()
  if (!is.null(pub_df)) {
    pub_df$gene_key <- gsub("_", "-", pub_df$gene)
    df$gene_key <- gsub("_", "-", df$gene)
    m <- merge(df, pub_df, by = "gene_key", suffixes = c("", "_pub"))
    cor_lfc_bug <- cor(m$lfc_bug, m$log2FoldChange, use = "complete.obs")
    cor_lfc_fix <- cor(m$lfc_fix, m$log2FoldChange, use = "complete.obs")
    max_diff_bm <- max(abs(m$baseMean - m$baseMean_pub), na.rm = TRUE)
    max_diff_lfc <- max(abs(m$lfc_bug - m$log2FoldChange), na.rm = TRUE)
    med_diff_lfc <- median(abs(m$lfc_bug - m$log2FoldChange), na.rm = TRUE)
    max_diff_padj <- max(abs(m$padj - m$padj_pub), na.rm = TRUE)
    cat(sprintf("Published match: %d / %d genes | r(bug,pub)=%.6f | r(fix,pub)=%.6f | med|diff LFC|=%.2e | max|diff LFC|=%.2e | max|diff baseMean|=%.2e\n",
                nrow(m), nrow(pub_df), cor_lfc_bug, cor_lfc_fix, med_diff_lfc, max_diff_lfc, max_diff_bm))
    pub_check <- list(
      n_pub_rows = nrow(pub_df),
      n_matched = nrow(m),
      cor_lfc_bug_vs_pub = cor_lfc_bug,
      cor_lfc_fix_vs_pub = cor_lfc_fix,
      median_abs_diff_lfc = med_diff_lfc,
      max_abs_diff_lfc = max_diff_lfc,
      max_abs_diff_baseMean = max_diff_bm,
      max_abs_diff_padj = max_diff_padj
    )
    df$pub_lfc <- setNames(pub_df$log2FoldChange, pub_df$gene_key)[df$gene_key]
    df$pub_padj <- setNames(pub_df$padj, pub_df$gene_key)[df$gene_key]
  }

  valid <- is.finite(df$lfc_bug) & is.finite(df$lfc_fix)
  sig <- valid & !is.na(df$padj) & df$padj < 0.05
  flip_all <- valid & (sign(df$lfc_bug) != sign(df$lfc_fix)) & (df$lfc_bug != 0) & (df$lfc_fix != 0)
  flip_sig <- sig & flip_all

  deg_bug <- sig & abs(df$lfc_bug) > 1
  deg_fix <- sig & abs(df$lfc_fix) > 1
  deg_fp <- sum(deg_bug & !deg_fix)
  deg_fn <- sum(!deg_bug & deg_fix)

  sig_flips_df <- df[flip_sig, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]
  all_flips_df <- df[flip_all, ]
  all_flips_df <- all_flips_df[order(-all_flips_df$abs_delta), ]

  voom_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$voom_lfc) == sign(sig_flips_df$lfc_fix)) else 0L
  auc_agree_sig <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$wilcoxon_auc - 0.5) == sign(sig_flips_df$lfc_fix)) else 0L
  voom_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$voom_lfc) == sign(all_flips_df$lfc_fix)) else 0L
  auc_agree_all <- if (nrow(all_flips_df) > 0) sum(sign(all_flips_df$wilcoxon_auc - 0.5) == sign(all_flips_df$lfc_fix)) else 0L

  n_sig_delta_ge_1 <- sum(sig & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (sum(sig) > 0) max(df$abs_delta[sig]) else 0
  max_abs_delta_all <- if (sum(valid) > 0) max(df$abs_delta[valid]) else 0

  cat(sprintf("Total sign flips: %d | Sig (padj<0.05) sign flips: %d\n", sum(flip_all), sum(flip_sig)))
  cat(sprintf("Sig |delta| >= 1: %d | max|delta| (sig): %.4f | max|delta| (all): %.4f\n",
              n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("Paper DEG cutoff (padj<0.05, |LFC|>1): bug=%d, fix=%d | FP=%d, FN=%d\n",
              sum(deg_bug), sum(deg_fix), deg_fp, deg_fn))

  mod_df <- df[df$count_modified, ]
  mod_df <- mod_df[order(-mod_df$abs_delta), ]
  if (nrow(mod_df) > 0) {
    cat(sprintf("Genes with ACTUALLY modified counts (%d genes):\n", nrow(mod_df)))
    for (i in seq_len(min(15, nrow(mod_df)))) {
      r <- mod_df[i, ]
      idx_diff <- which(raw_c[r$gene, ] != rep_c[r$gene, ])
      diff_str <- paste(sprintf("%s:%d->%d", colnames(raw_c)[idx_diff], raw_c[r$gene, idx_diff], rep_c[r$gene, idx_diff]), collapse = ",")
      cat(sprintf("  %-15s padj=%.3e | bug=%+.4f ❌ -> fix=%+.4f ✅ (pub=%+.4f) | |Δ|=%.4f | voom=%+.3f | AUC=%.3f | replaced=[%s]\n",
                  r$gene, ifelse(is.na(r$padj), NA, r$padj), r$lfc_bug, r$lfc_fix,
                  ifelse("pub_lfc" %in% colnames(r), r$pub_lfc, NA),
                  r$abs_delta, r$voom_lfc, r$wilcoxon_auc, diff_str))
    }
  }

  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("Ground truth on sig flips: limma-voom agrees with fixed ✅ %d/%d (%.1f%%) | Wilcoxon AUC agrees with fixed ✅ %d/%d (%.1f%%)\n",
                voom_agree_sig, nrow(sig_flips_df), 100 * voom_agree_sig / nrow(sig_flips_df),
                auc_agree_sig, nrow(sig_flips_df), 100 * auc_agree_sig / nrow(sig_flips_df)))
    for (i in seq_len(min(15, nrow(sig_flips_df)))) {
      r <- sig_flips_df[i, ]
      cat(sprintf("  FLIP %-15s padj=%.3e | bug=%+.4f ❌ -> fix=%+.4f ✅ (pub=%+.4f) | |Δ|=%.3f | voom=%+.3f | AUC=%.3f\n",
                  r$gene, r$padj, r$lfc_bug, r$lfc_fix,
                  ifelse("pub_lfc" %in% colnames(r), r$pub_lfc, NA),
                  r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }

  list(
    contrast = label,
    design = paste(deparse(design_formula), collapse = ""),
    n_samples = ncol(dds),
    n_replaceable = as.integer(n_replaceable),
    n_genes_tested = nrow(dds),
    n_replaced_mcols_flag = as.integer(n_replace_flag),
    n_replaced = as.integer(n_actually_modified),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    deg_cutoff_rule = "padj < 0.05 & |LFC| > 1",
    deg_bug_count = as.integer(sum(deg_bug)),
    deg_fix_count = as.integer(sum(deg_fix)),
    deg_fp = as.integer(deg_fp),
    deg_fn = as.integer(deg_fn),
    voom_agree_sig_flips = as.integer(voom_agree_sig),
    wilcoxon_auc_agree_sig_flips = as.integer(auc_agree_sig),
    voom_agree_all_flips = as.integer(voom_agree_all),
    wilcoxon_auc_agree_all_flips = as.integer(auc_agree_all),
    published_verification = pub_check,
    sig_flip_genes = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 30) else list(),
    all_flip_genes = if (nrow(all_flips_df) > 0) head(all_flips_df, 20) else list(),
    modified_genes = if (nrow(mod_df) > 0) head(mod_df, 25) else list()
  )
}

# ============================================================
# 1. Malignant (40) vs non-Malignant (17) pseudobulk (Fig. 7c)
# ============================================================
cnt1_df <- read.table(gzfile(file.path(datadir, "pb_malignant_vs_normal_counts.tsv.gz")),
                      header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
genes1 <- make.unique(gsub("_", "-", cnt1_df[[1]]))
cnt1 <- as.matrix(cnt1_df[, -1]); rownames(cnt1) <- genes1
meta1 <- read.table(file.path(datadir, "pb_malignant_vs_normal_meta.tsv"),
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(meta1) <- meta1$subcluster
cnt1 <- cnt1[, rownames(meta1)]; storage.mode(cnt1) <- "integer"
meta1$group_id <- factor(meta1$group_id, levels = c("Normal", "Tumor"))
meta1$cov_sample <- factor(meta1$cov_sample)

pub7c <- read.table(file.path(datadir, "pub_Fig7c_Malignant_vs_nonMalignant.tsv"),
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)

res1 <- run_contrast_audit(
  counts_mat = cnt1,
  coldata = meta1,
  design_formula = ~ group_id + cov_sample,
  contrast_vec = c("group_id", "Tumor", "Normal"),
  group_col = "group_id",
  pos_level = "Tumor",
  neg_level = "Normal",
  min_norm_count = 10,
  min_samples = 17,
  pub_df = pub7c,
  label = "Malignant_vs_nonMalignant_Fig7c"
)

# ============================================================
# 2. HPVon (40) vs HPVoff (40) pseudobulk (Fig. S10c, exact 8138 published genes)
# ============================================================
cnt2_df <- read.table(gzfile(file.path(datadir, "pb_hpvon_vs_hpvoff_counts.tsv.gz")),
                      header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
genes2 <- make.unique(gsub("_", "-", cnt2_df[[1]]))
cnt2 <- as.matrix(cnt2_df[, -1]); rownames(cnt2) <- genes2
meta2 <- read.table(file.path(datadir, "pb_hpvon_vs_hpvoff_meta.tsv"),
                    header = TRUE, sep = "\t", stringsAsFactors = FALSE)
rownames(meta2) <- meta2$sample_id
cnt2 <- cnt2[, rownames(meta2)]; storage.mode(cnt2) <- "integer"
meta2$HPV_group <- factor(meta2$HPV_group, levels = c("negative", "positive"))
meta2$cov_sample <- factor(meta2$cov_sample)

pubs10c <- read.table(file.path(datadir, "pub_SFig10c_HPVon_vs_HPVoff.tsv"),
                      header = TRUE, sep = "\t", stringsAsFactors = FALSE)

res2 <- run_contrast_audit(
  counts_mat = cnt2,
  coldata = meta2,
  design_formula = ~ HPV_group + cov_sample,
  contrast_vec = c("HPV_group", "positive", "negative"),
  group_col = "HPV_group",
  pos_level = "positive",
  neg_level = "negative",
  keep_genes = pubs10c$gene,
  pub_df = pubs10c,
  label = "HPVon_vs_HPVoff_SFig10c"
)

out <- list(
  pmcid = "PMC11770129",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    Malignant_vs_nonMalignant = res1,
    HPVon_vs_HPVoff = res2
  )
)
write_json(out, file.path(datadir, "replay_PMC11770129_out.json"), auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nSaved replay_PMC11770129_out.json successfully!\n")
