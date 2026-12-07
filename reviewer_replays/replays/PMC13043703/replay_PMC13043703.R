#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13043703)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13043703
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

datadir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13043703")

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
                               coef_name, group_col, pos_level, neg_level,
                               pub_df = NULL, lfc_cutoff = 1.0, label = "contrast") {
  cat("\n============================================================\n")
  cat("CONTRAST:", label, "\n")
  cat("============================================================\n")

  dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  n_replaceable <- sum(colData(dds)$replaceable, na.rm = TRUE)
  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  n_replace_flag <- sum(replaced_flag)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  actually_modified <- rowSums(raw_c != rep_c) > 0
  n_actually_modified <- sum(actually_modified)
  cat(sprintf("Samples: %d | Replaceable: %d | mcols$replace TRUE: %d | Counts actually modified: %d / %d\n",
              ncol(dds), n_replaceable, n_replace_flag, n_actually_modified, nrow(dds)))

  res <- results(dds, contrast = contrast_vec, alpha = 0.05)
  cat("Shrinking coef:", coef_name, "(type='apeglm')\n")

  # Buggy default lfcShrink
  sh_bug <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # Fixed replacement-consistent lfcShrink
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  sh_fix <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)

  # limma-voom ground truth
  mm <- model.matrix(design_formula, data = coldata)
  dge <- DGEList(counts = raw_c)
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- lmFit(v, mm)
  fit <- eBayes(fit)
  voom_col <- which(colnames(mm) == coef_name)
  if (length(voom_col) == 0) voom_col <- 2L
  voom_lfc <- fit$coefficients[, voom_col]

  # Wilcoxon AUC ground truth on counts(dds, normalized=TRUE)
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
    m <- merge(df, pub_df, by = "gene", suffixes = c("", "_pub"))
    cor_bug <- cor(m$lfc_bug, m$log2FoldChange, use = "complete.obs")
    cor_fix <- cor(m$lfc_fix, m$log2FoldChange, use = "complete.obs")
    med_diff_bug <- median(abs(m$lfc_bug - m$log2FoldChange), na.rm = TRUE)
    max_diff_bug <- max(abs(m$lfc_bug - m$log2FoldChange), na.rm = TRUE)
    max_diff_bm <- max(abs(m$baseMean - m$baseMean_pub), na.rm = TRUE)
    cat(sprintf("Published match: %d / %d genes | r(bug,pub)=%.6f | r(fix,pub)=%.6f | med|bug-pub|=%.2e | max|bug-pub|=%.2e | max|bm diff|=%.2e\n",
                nrow(m), nrow(pub_df), cor_bug, cor_fix, med_diff_bug, max_diff_bug, max_diff_bm))
    pub_check <- list(
      n_pub_rows = nrow(pub_df),
      n_matched = nrow(m),
      cor_lfc_bug_vs_pub = cor_bug,
      cor_lfc_fix_vs_pub = cor_fix,
      median_abs_diff_lfc_bug = med_diff_bug,
      max_abs_diff_lfc_bug = max_diff_bug,
      max_abs_diff_baseMean = max_diff_bm
    )
    df$pub_lfc <- setNames(pub_df$log2FoldChange, pub_df$gene)[df$gene]
    df$pub_padj <- setNames(pub_df$padj, pub_df$gene)[df$gene]
  }

  valid <- is.finite(df$lfc_bug) & is.finite(df$lfc_fix)
  sig <- valid & !is.na(df$padj) & df$padj < 0.05
  flip_all <- valid & (sign(df$lfc_bug) != sign(df$lfc_fix)) & (df$lfc_bug != 0) & (df$lfc_fix != 0)
  flip_sig <- sig & flip_all

  deg_bug <- sig & abs(df$lfc_bug) >= lfc_cutoff
  deg_fix <- sig & abs(df$lfc_fix) >= lfc_cutoff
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
  cat(sprintf("max|delta| (sig): %.4f | max|delta| (all): %.4f | DEGs(|LFC|>=%.1f): bug=%d fix=%d (FP=%d FN=%d)\n",
              max_abs_delta_sig, max_abs_delta_all, lfc_cutoff, sum(deg_bug), sum(deg_fix), deg_fp, deg_fn))

  mod_df <- df[df$count_modified, , drop = FALSE]
  mod_df <- mod_df[order(-mod_df$abs_delta), , drop = FALSE]
  if (nrow(mod_df) > 0) {
    cat(sprintf("Top modified genes (%d total):\n", nrow(mod_df)))
    for (i in seq_len(min(15, nrow(mod_df)))) {
      r <- mod_df[i, ]
      cat(sprintf("  %-15s padj=%.3e | bug=%+.4f -> fix=%+.4f (pub=%+.4f) | |d|=%.4f | voom=%+.3f | AUC=%.3f\n",
                  r$gene, ifelse(is.na(r$padj), NA, r$padj), r$lfc_bug, r$lfc_fix,
                  ifelse("pub_lfc" %in% colnames(r), r$pub_lfc, NA),
                  r$abs_delta, r$voom_lfc, r$wilcoxon_auc))
    }
  }
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("SIG FLIPS ground truth: voom=%d/%d | AUC=%d/%d\n",
                voom_agree_sig, nrow(sig_flips_df), auc_agree_sig, nrow(sig_flips_df)))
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
    deg_bug_count = as.integer(sum(deg_bug)),
    deg_fix_count = as.integer(sum(deg_fix)),
    deg_fp = as.integer(deg_fp),
    deg_fn = as.integer(deg_fn),
    voom_agree_sig_flips = as.integer(voom_agree_sig),
    wilcoxon_auc_agree_sig_flips = as.integer(auc_agree_sig),
    voom_agree_all_flips = as.integer(voom_agree_all),
    wilcoxon_auc_agree_all_flips = as.integer(auc_agree_all),
    published_verification = pub_check,
    sig_flip_genes = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 25) else list(),
    all_flip_genes = if (nrow(all_flips_df) > 0) head(all_flips_df, 20) else list(),
    modified_genes = if (nrow(mod_df) > 0) head(mod_df, 25) else list()
  )
}

# 1. Shikimatogenerans Parental (WT n=7 vs Control n=6)
shiki_p <- read.csv(file.path(datadir, "shiki/Shikimatogenerans_genome_and_RNAseq_data/shiki_parental_generation_counts.csv"),
                    row.names = 1, check.names = FALSE)
mat_sp <- as.matrix(shiki_p); storage.mode(mat_sp) <- "integer"
mat_sp <- mat_sp[rowSums(mat_sp) >= 20, ]
grp_sp <- ifelse(grepl("_WT_", colnames(mat_sp)), "Sodalis", "Control")
cd_sp <- data.frame(treatment = factor(grp_sp, levels = c("Control", "Sodalis")), row.names = colnames(mat_sp))
pub_sp <- read.table(file.path(datadir, "pub_shiki_P.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)

res_sp <- run_contrast_audit(
  mat_sp, cd_sp, ~ treatment, c("treatment", "Sodalis", "Control"),
  "treatment_Sodalis_vs_Control", "treatment", "Sodalis", "Control",
  pub_df = pub_sp, label = "Shikimatogenerans_Parental_Sodalis_vs_Control"
)

# 2. Shikimatogenerans F1 (WT n=7 vs Control n=7)
shiki_f1 <- read.csv(file.path(datadir, "shiki/Shikimatogenerans_genome_and_RNAseq_data/shiki_first_generation_counts.csv"),
                     row.names = 1, check.names = FALSE)
mat_sf1 <- as.matrix(shiki_f1); storage.mode(mat_sf1) <- "integer"
mat_sf1 <- mat_sf1[rowSums(mat_sf1) >= 20, ]
grp_sf1 <- ifelse(grepl("_WT_", colnames(mat_sf1)), "Sodalis", "Control")
cd_sf1 <- data.frame(treatment = factor(grp_sf1, levels = c("Control", "Sodalis")), row.names = colnames(mat_sf1))
pub_sf1 <- read.table(file.path(datadir, "pub_shiki_F1.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)

res_sf1 <- run_contrast_audit(
  mat_sf1, cd_sf1, ~ treatment, c("treatment", "Sodalis", "Control"),
  "treatment_Sodalis_vs_Control", "treatment", "Sodalis", "Control",
  pub_df = pub_sf1, label = "Shikimatogenerans_F1_Sodalis_vs_Control"
)

# 3. Sodalis F1 (n=6) vs Parental (n=7)
sod_p <- read.csv(file.path(datadir, "sodalis/Sodalis_genome_and_RNAseq_data/sodalis_parental_generation_counts.csv"),
                  row.names = 1, check.names = FALSE)
sod_f1 <- read.csv(file.path(datadir, "sodalis/Sodalis_genome_and_RNAseq_data/sodalis_first_generation_counts.csv"),
                   row.names = 1, check.names = FALSE)
stopifnot(identical(rownames(sod_p), rownames(sod_f1)))
mat_sod <- as.matrix(cbind(sod_p, sod_f1)); storage.mode(mat_sod) <- "integer"
mat_sod <- mat_sod[rowSums(mat_sod) >= 20, ]
cat(sprintf("\nSodalis genes kept (>=20 total reads): %d / %d\n", nrow(mat_sod), nrow(sod_p)))
grp_sod <- c(rep("Parental", ncol(sod_p)), rep("F1", ncol(sod_f1)))
cd_sod <- data.frame(generation = factor(grp_sod, levels = c("Parental", "F1")), row.names = colnames(mat_sod))
pub_sod <- read.table(file.path(datadir, "pub_sodalis_F1_vs_P.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)

res_sod <- run_contrast_audit(
  mat_sod, cd_sod, ~ generation, c("generation", "F1", "Parental"),
  "generation_F1_vs_Parental", "generation", "F1", "Parental",
  pub_df = pub_sod, label = "Sodalis_F1_vs_Parental"
)

out_json <- file.path(datadir, "replay_PMC13043703_out.json")
write_json(list(
  pmcid = "PMC13043703",
  contrasts = list(
    Shikimatogenerans_Parental = res_sp,
    Shikimatogenerans_F1 = res_sf1,
    Sodalis_F1_vs_Parental = res_sod
  )
), out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nSaved:", out_json, "\n")
