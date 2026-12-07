#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12169574)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12169574
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

datadir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12169574")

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

run_contrast_audit <- function(counts_mat, coldata, design_formula, coef_name,
                               group_col, pos_level, neg_level,
                               min_rep_replace = 6, fit_type = "local",
                               pub_df = NULL, lfc_cutoff = 0.5, label = "contrast") {
  cat("\n============================================================\n")
  cat("CONTRAST:", label, "\n")
  cat("============================================================\n")

  keep <- rowSums(counts_mat >= 10) >= 3
  c_sub <- counts_mat[keep, , drop = FALSE]
  cat(sprintf("Samples: %d | Genes kept (>=10 in >=3): %d / %d\n", ncol(c_sub), nrow(c_sub), nrow(counts_mat)))

  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = coldata, design = design_formula)
  dds <- DESeq(dds, minReplicatesForReplace = min_rep_replace, fitType = fit_type, quiet = TRUE)

  n_replaceable <- sum(colData(dds)$replaceable, na.rm = TRUE)
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  actually_modified <- rowSums(raw_c != rep_c) > 0
  cat(sprintf("Replaceable: %d / %d | mcols$replace TRUE: %d | Counts actually modified: %d / %d\n",
              n_replaceable, ncol(dds), sum(replaced_flag), sum(actually_modified), nrow(dds)))

  res <- results(dds, name = coef_name, alpha = 0.05)
  cat("Shrinking coef:", coef_name, "(type='apeglm', fitType=", fit_type, ", minRep=", min_rep_replace, ")\n")

  # Buggy default lfcShrink
  sh_bug <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # Fixed replacement-consistent lfcShrink
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  sh_fix <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # limma-voom ground truth with identical design
  mm <- model.matrix(design_formula, data = coldata)
  dge <- DGEList(counts = raw_c)
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- lmFit(v, mm)
  fit <- eBayes(fit)
  voom_col <- which(colnames(mm) == paste0(group_col, pos_level))
  if (length(voom_col) == 0) voom_col <- ncol(mm)
  voom_lfc <- fit$coefficients[, voom_col]

  # Wilcoxon AUC ground truth on counts(dds, normalized=TRUE)
  norm_c <- counts(dds, normalized = TRUE)
  auc_vec <- compute_wilcoxon_auc(norm_c, as.character(coldata[[group_col]]), pos_level, neg_level)

  ens_clean <- sub("\\..*", "", rownames(dds))
  df <- data.frame(
    gene = rownames(dds),
    ensembl = ens_clean,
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
    m <- merge(df, pub_df, by.x = "ensembl", by.y = "ENSEMBL", suffixes = c("", "_pub"))
    cor_bug <- cor(m$lfc_bug, m$log2FoldChange, use = "complete.obs")
    cor_fix <- cor(m$lfc_fix, m$log2FoldChange, use = "complete.obs")
    cat(sprintf("Published match: %d / %d genes | r(bug,pub)=%.5f | r(fix,pub)=%.5f\n",
                nrow(m), nrow(pub_df), cor_bug, cor_fix))
    pub_check <- list(
      n_pub_rows = nrow(pub_df),
      n_matched = nrow(m),
      cor_lfc_bug_vs_pub = cor_bug,
      cor_lfc_fix_vs_pub = cor_fix
    )
    df$pub_lfc <- setNames(pub_df$log2FoldChange, pub_df$ENSEMBL)[df$ensembl]
    df$pub_sym <- setNames(pub_df$SYMBOL, pub_df$ENSEMBL)[df$ensembl]
    df$pub_padj <- setNames(pub_df$padj, pub_df$ENSEMBL)[df$ensembl]
  }

  valid <- is.finite(df$lfc_bug) & is.finite(df$lfc_fix)
  sig <- valid & !is.na(df$padj) & df$padj < 0.05
  flip_all <- valid & (sign(df$lfc_bug) != sign(df$lfc_fix)) & (df$lfc_bug != 0) & (df$lfc_fix != 0)
  flip_sig <- sig & flip_all

  deg_bug <- sig & abs(df$lfc_bug) > lfc_cutoff
  deg_fix <- sig & abs(df$lfc_fix) > lfc_cutoff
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

  cat(sprintf("Total sign flips: %d | Sig (padj<0.05) sign flips: %d | Sig |delta|>=1: %d\n",
              sum(flip_all), sum(flip_sig), n_sig_delta_ge_1))
  cat(sprintf("max|delta| (sig): %.4f | max|delta| (all): %.4f | DEGs(|LFC|>%.1f): bug=%d fix=%d (FP=%d FN=%d)\n",
              max_abs_delta_sig, max_abs_delta_all, lfc_cutoff, sum(deg_bug), sum(deg_fix), deg_fp, deg_fn))

  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("SIG FLIPS ground truth: limma-voom=%d/%d (%.1f%%) | Wilcoxon AUC=%d/%d (%.1f%%)\n",
                voom_agree_sig, nrow(sig_flips_df), 100 * voom_agree_sig / nrow(sig_flips_df),
                auc_agree_sig, nrow(sig_flips_df), 100 * auc_agree_sig / nrow(sig_flips_df)))
    for (i in seq_len(min(25, nrow(sig_flips_df)))) {
      r <- sig_flips_df[i, ]
      cat(sprintf("  FLIP %-18s padj=%.3e | bug=%+.4f -> fix=%+.4f | pub=%+.4f | |d|=%.4f | voom=%+.3f | AUC=%.3f\n",
                  r$ensembl, r$padj, r$lfc_bug, r$lfc_fix,
                  ifelse("pub_lfc" %in% colnames(r) && !is.na(r$pub_lfc), r$pub_lfc, NA),
                  r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }

  list(
    contrast = label,
    design = paste(deparse(design_formula), collapse = ""),
    minReplicatesForReplace = min_rep_replace,
    fitType = fit_type,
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
    deg_cutoff_rule = sprintf("padj < 0.05 & |LFC| > %.1f", lfc_cutoff),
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
    all_flip_genes = if (nrow(all_flips_df) > 0) head(all_flips_df, 20) else list()
  )
}

# Load Salmon-summarized gene counts & collapse 40 runs -> 36 samples (matching S1 Text collapseReplicates)
meta_r <- read.table(file.path(datadir, "run_metadata.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
cnt_df <- read.table(gzfile(file.path(datadir, "gene_counts_runs.tsv.gz")), header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
cnt_mat <- as.matrix(cnt_df[, meta_r$gsm]); rownames(cnt_mat) <- cnt_df$gene_id

sids <- unique(meta_r$sample_id)
c36 <- round(sapply(sids, function(s) rowSums(cnt_mat[, meta_r$sample_id == s, drop = FALSE])))
storage.mode(c36) <- "integer"

cd36 <- meta_r[!duplicated(meta_r$sample_id), ]
rownames(cd36) <- cd36$sample_id
cd36 <- cd36[sids, ]
cd36$type <- factor(cd36$type, levels = c("NT", "Tumor"))
cd36$flowcell <- factor(cd36$flowcell)

pub_s2 <- read.table(file.path(datadir, "pub_S2_Tumor_vs_TAPT.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
pub_g21 <- read.table(file.path(datadir, "pub_S4_G2_vs_G1.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
pub_g31 <- read.table(file.path(datadir, "pub_S4_G3_vs_G1.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
pub_g32 <- read.table(file.path(datadir, "pub_S4_G3_vs_G2.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# 1a. Tumor (n=30) vs NT (n=6): ~ flowcell + type (S1 Text: ~prepbatch + type, minReplicatesForReplace=6, fitType='local')
res_t_fc <- run_contrast_audit(
  c36, cd36, ~ flowcell + type, "type_Tumor_vs_NT",
  "type", "Tumor", "NT", min_rep_replace = 6, fit_type = "local",
  pub_df = pub_s2, label = "Tumor_vs_NT_flowcell_batch"
)

# 1b. Tumor (n=30) vs NT (n=6): ~ type (unblocked sensitivity, minReplicatesForReplace=6, fitType='local')
res_t_unb <- run_contrast_audit(
  c36, cd36, ~ type, "type_Tumor_vs_NT",
  "type", "Tumor", "NT", min_rep_replace = 6, fit_type = "local",
  pub_df = pub_s2, label = "Tumor_vs_NT_unblocked"
)

# 2. Grade G2 (n=10) vs G1 (n=17): 27 samples (exact baseMean match to S4 Table!)
idx27 <- cd36$grade %in% c("G1", "G2")
cd27 <- droplevels(cd36[idx27, ]); cd27$grade <- factor(cd27$grade, levels = c("G1", "G2"))
res_g21 <- run_contrast_audit(
  c36[, idx27], cd27, ~ grade, "grade_G2_vs_G1",
  "grade", "G2", "G1", min_rep_replace = 6, fit_type = "local",
  pub_df = pub_g21, label = "Grade_G2_vs_G1_N27"
)

# 3. Grade G3 (n=3) vs G1 (n=17): 20 samples
idx20 <- cd36$grade %in% c("G1", "G3")
cd20 <- droplevels(cd36[idx20, ]); cd20$grade <- factor(cd20$grade, levels = c("G1", "G3"))
res_g31 <- run_contrast_audit(
  c36[, idx20], cd20, ~ grade, "grade_G3_vs_G1",
  "grade", "G3", "G1", min_rep_replace = 6, fit_type = "local",
  pub_df = pub_g31, label = "Grade_G3_vs_G1_N20"
)

# 4. Grade G3 (n=3) vs G2 (n=10): 13 samples
idx13 <- cd36$grade %in% c("G2", "G3")
cd13 <- droplevels(cd36[idx13, ]); cd13$grade <- factor(cd13$grade, levels = c("G2", "G3"))
res_g32 <- run_contrast_audit(
  c36[, idx13], cd13, ~ grade, "grade_G3_vs_G2",
  "grade", "G3", "G2", min_rep_replace = 6, fit_type = "local",
  pub_df = pub_g32, label = "Grade_G3_vs_G2_N13"
)

out_json <- file.path(datadir, "replay_PMC12169574_out.json")
write_json(list(
  pmcid = "PMC12169574",
  contrasts = list(
    Tumor_vs_NT_flowcell_batch = res_t_fc,
    Tumor_vs_NT_unblocked = res_t_unb,
    Grade_G2_vs_G1 = res_g21,
    Grade_G3_vs_G1 = res_g31,
    Grade_G3_vs_G2 = res_g32
  )
), out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nSaved:", out_json, "\n")
