#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10502896)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10502896
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10502896
# Paper: Barry et al., Pain 2023 (DOI: 10.1097/j.pain.0000000000002934)
# Title: "Deep RNA-seq of male and female murine sensory neuron subtypes after nerve injury"
# Accessions: GEO GSE216444 (GSE216444_subtypes_TOC_postQC.csv.gz, GSE216444_subtypes_colData_postQC.csv.gz)
#             GitHub https://github.com/aliibarry/shiny & https://github.com/aliibarry/thesis-supp
# Data: 55,401 ENSEMBL genes x 154 QC-passed murine DRG sensory neuron subtype samples
#   5 subtypes (CGRT, CRTH, MRTD, TBAC, TDNV) x 2 timepoints (3D, 4W) x 2 conditions (Cont, Ipsi) x 2 batches
#   General injury (~ batch + Time_Cond): 3D_Cont=40 (b1=32,b2=8), 3D_Ipsi=36 (b1=29,b2=7), 4W_Cont=39, 4W_Ipsi=39 -> ALL 154/154 replaceable!
#   Published DEG tables (thesis-supp README): "All LFC are shrunk via the 'apeglm' method using lfcShrink (Zhu2018)"

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10502896")
}
out_json <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(data_dir, "replay_PMC10502896_out.json")
}
n_cores <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 4L
bpp <- MulticoreParam(workers = n_cores)

cat("=== PMC10502896 Replay (Barry et al., Pain 2023; GSE216444) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")),
    "cores:", n_cores, "\n")
flush.console()

# 1. Load raw integer count matrix and colData
cnt_df <- read.csv(gzfile(file.path(data_dir, "GSE216444_subtypes_TOC_postQC.csv.gz")),
                   row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
cnt_mat <- as.matrix(cnt_df)
storage.mode(cnt_mat) <- "integer"

cd <- read.csv(gzfile(file.path(data_dir, "GSE216444_subtypes_colData_postQC.csv.gz")),
               row.names = 1, stringsAsFactors = FALSE)
stopifnot(all(cd$Sample == colnames(cnt_mat)))
rownames(cd) <- cd$Sample
cd$batch <- factor(cd$batch)
cd$Time_Cond <- factor(cd$Time_Cond)
cd$Population <- factor(cd$Population)
cd$Sex <- factor(cd$Sex)
cd$Pop_Sex <- factor(cd$Pop_Sex)

cat("Loaded counts:", nrow(cnt_mat), "genes x", ncol(cnt_mat), "samples\n")
print(table(cd$Time_Cond, cd$batch))

# Standard low-count filter rowSums >= 10 (verified to retain 100% of published DEGs: min rowSum=106 in 3D, 140 in 4W)
cnt_filt <- cnt_mat[rowSums(cnt_mat) >= 10L, , drop = FALSE]
cat("Genes retained (rowSums >= 10):", nrow(cnt_filt), "\n")
flush.console()

load_pub_csv <- function(fname) {
  p <- file.path(data_dir, fname)
  if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE) else NULL
}
pub_gen_3d <- load_pub_csv("pub_general_3D.csv")
pub_gen_4w <- load_pub_csv("pub_general_4W.csv")

calc_auc <- function(vals, idx1, idx2) {
  x1 <- vals[idx1]; x2 <- vals[idx2]
  n1 <- length(x1); n2 <- length(x2)
  r <- rank(c(x1, x2))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_contrast_audit <- function(dds, dds_rep, coef_name, label, voom_vec, norm_mat, idx1, idx2, pub_df = NULL) {
  res_raw <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bpp))
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bpp))

  replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    rf <- mcols(dds)$replace
    !is.na(rf) & rf
  } else rep(FALSE, nrow(dds))

  tested <- !is.na(res_raw$padj)
  sig <- tested & (res_raw$padj < 0.05)

  bug <- res_bug$log2FoldChange
  fix <- res_fix$log2FoldChange
  valid <- !is.na(bug) & !is.na(fix)
  abs_delta <- abs(bug - fix)
  flips_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
  flips_sig <- sig & flips_all
  sig_d1 <- sig & valid & (abs_delta >= 1.0)

  # Published cross-check (directly tests whether published DEGs match BUGGY or FIXED LFCs!)
  pub_check <- NULL
  if (!is.null(pub_df) && nrow(pub_df) > 0) {
    gid_col <- colnames(pub_df)[1]
    common <- intersect(pub_df[[gid_col]], rownames(dds))
    if (length(common) > 5) {
      pm <- match(common, pub_df[[gid_col]])
      dm <- match(common, rownames(dds))
      pub_lfc <- as.numeric(pub_df$log2FoldChange[pm])
      pub_bm  <- as.numeric(pub_df$baseMean[pm])
      ok <- !is.na(pub_lfc) & !is.na(bug[dm]) & !is.na(fix[dm])
      ok_rep <- ok & replaced[dm]
      ok_flip <- ok & flips_sig[dm]
      pub_match_bug_sign <- sum(sign(pub_lfc[ok_flip]) == sign(bug[dm][ok_flip]))
      pub_match_fix_sign <- sum(sign(pub_lfc[ok_flip]) == sign(fix[dm][ok_flip]))
      pub_check <- list(
        n_pub_rows = nrow(pub_df),
        n_matched = sum(ok),
        cor_baseMean = cor(res_raw$baseMean[dm][ok], pub_bm[ok]),
        med_diff_baseMean = median(abs(res_raw$baseMean[dm][ok] - pub_bm[ok])),
        cor_buggy_lfc = cor(bug[dm][ok], pub_lfc[ok]),
        med_diff_buggy_lfc = median(abs(bug[dm][ok] - pub_lfc[ok])),
        cor_fixed_lfc = cor(fix[dm][ok], pub_lfc[ok]),
        med_diff_fixed_lfc = median(abs(fix[dm][ok] - pub_lfc[ok])),
        n_pub_replaced = sum(ok_rep),
        cor_buggy_on_replaced = if (sum(ok_rep) > 2) cor(bug[dm][ok_rep], pub_lfc[ok_rep]) else NA_real_,
        cor_fixed_on_replaced = if (sum(ok_rep) > 2) cor(fix[dm][ok_rep], pub_lfc[ok_rep]) else NA_real_,
        med_diff_buggy_on_replaced = if (any(ok_rep)) median(abs(bug[dm][ok_rep] - pub_lfc[ok_rep])) else NA_real_,
        med_diff_fixed_on_replaced = if (any(ok_rep)) median(abs(fix[dm][ok_rep] - pub_lfc[ok_rep])) else NA_real_,
        n_pub_sig_flips_present = sum(ok_flip),
        pub_matches_buggy_sign_on_flips = pub_match_bug_sign,
        pub_matches_fixed_sign_on_flips = pub_match_fix_sign
      )
      cat(sprintf("  [%s] Published check (n=%d, rep=%d, sig_flips_in_pub=%d [pub==bug:%d, pub==fix:%d]): bm_r=%.6f | rep_r bug=%.4f vs fix=%.4f | rep_medD bug=%.4f vs fix=%.4f\n",
                  label, pub_check$n_matched, pub_check$n_pub_replaced, pub_check$n_pub_sig_flips_present,
                  pub_match_bug_sign, pub_match_fix_sign, pub_check$cor_baseMean,
                  ifelse(is.na(pub_check$cor_buggy_on_replaced), -1, pub_check$cor_buggy_on_replaced),
                  ifelse(is.na(pub_check$cor_fixed_on_replaced), -1, pub_check$cor_fixed_on_replaced),
                  ifelse(is.na(pub_check$med_diff_buggy_on_replaced), -1, pub_check$med_diff_buggy_on_replaced),
                  ifelse(is.na(pub_check$med_diff_fixed_on_replaced), -1, pub_check$med_diff_fixed_on_replaced)))
    }
  }

  sf_idx <- which(flips_sig)
  sf_idx <- sf_idx[order(abs_delta[sf_idx], decreasing = TRUE)]
  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  for (k in seq_along(sf_idx)) {
    gi <- sf_idx[k]
    gid <- rownames(dds)[gi]
    vl <- if (!is.null(voom_vec) && gid %in% names(voom_vec)) unname(voom_vec[gid]) else NA_real_
    au <- if (!is.null(idx1) && !is.null(idx2)) calc_auc(norm_mat[gid, ], idx1, idx2) else NA_real_
    if (!is.na(vl) && vl != 0) {
      voom_total <- voom_total + 1L
      if (sign(vl) == sign(fix[gi])) voom_fixed <- voom_fixed + 1L
    }
    if (!is.na(au) && au != 0.5) {
      wilcox_total <- wilcox_total + 1L
      if (sign(au - 0.5) == sign(fix[gi])) wilcox_fixed <- wilcox_fixed + 1L
    }
    if (k <= 30) {
      pub_lfc_g <- NA_real_; pub_sym_g <- NA_character_
      if (!is.null(pub_df) && gid %in% pub_df[[1]]) {
        ridx <- match(gid, pub_df[[1]])
        pub_lfc_g <- as.numeric(pub_df$log2FoldChange[ridx])
        if ("symbol" %in% colnames(pub_df)) pub_sym_g <- as.character(pub_df$symbol[ridx])
      }
      top_flips[[k]] <- list(
        gene_id = gid,
        gene_symbol = pub_sym_g,
        baseMean = res_raw$baseMean[gi],
        padj = res_raw$padj[gi],
        wald_lfc = res_raw$log2FoldChange[gi],
        buggy_lfc = bug[gi],
        fixed_lfc = fix[gi],
        pub_lfc = pub_lfc_g,
        abs_delta = abs_delta[gi],
        direction_buggy = ifelse(bug[gi] > 0, "UP (❌)", "DOWN (❌)"),
        direction_fixed = ifelse(fix[gi] > 0, "UP (✅)", "DOWN (✅)"),
        voom_lfc = vl,
        wilcox_auc = au
      )
    }
  }

  cat(sprintf("  [%s] tested=%d sig=%d replaced=%d (sig=%d) flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f max_d_all=%.4f | voom=%d/%d auc=%d/%d\n",
              label, sum(tested), sum(sig), sum(replaced), sum(replaced & sig),
              sum(flips_all), sum(flips_sig), sum(sig_d1),
              if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
              if (any(valid)) max(abs_delta[valid]) else 0,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  flush.console()

  list(
    label = label,
    coef = coef_name,
    n_genes_tested = sum(tested),
    n_sig_padj_005 = sum(sig),
    n_replaced = sum(replaced),
    n_replaced_sig = sum(replaced & sig),
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
    max_abs_delta_all = if (any(valid)) max(abs_delta[valid]) else 0,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    published_check = pub_check,
    top_sig_flips = top_flips
  )
}

# 2. GENERAL INJURY MODEL (~ batch + Time_Cond): single DESeq() fit -> 3D_Ipsi vs 3D_Cont & 4W_Ipsi vs 4W_Cont!
t0 <- proc.time()[3]
cat("\n--- 1. General Injury Model: ~ batch + Time_Cond (3D & 4W) ---\n")
flush.console()
cd_3d <- cd
cd_3d$Time_Cond <- relevel(cd_3d$Time_Cond, ref = "3D_Cont")
dds_g3 <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cnt_filt, cd_3d, design = ~ batch + Time_Cond),
                                 parallel = TRUE, BPPARAM = bpp))
dds_g3_rep <- dds_g3
if ("replaceCounts" %in% assayNames(dds_g3_rep)) counts(dds_g3_rep) <- counts(dds_g3, replaced = TRUE)
cat(sprintf("DESeq(~ batch + Time_Cond) done in %.1fs | replaceable=%d | replaced=%d\n",
            proc.time()[3] - t0, sum(dds_g3$replaceable, na.rm = TRUE), sum(mcols(dds_g3)$replace, na.rm = TRUE)))
flush.console()

# limma-voom for 3D and 4W
des_g3 <- model.matrix(~ batch + Time_Cond, data = cd_3d)
fit_g3 <- eBayes(lmFit(voom(calcNormFactors(DGEList(counts = cnt_filt)), des_g3, plot = FALSE), des_g3))
norm_g3 <- counts(dds_g3, normalized = TRUE)

res_gen_3d <- run_contrast_audit(
  dds_g3, dds_g3_rep, "Time_Cond_3D_Ipsi_vs_3D_Cont", "General_3D_Ipsi_vs_Cont_batch",
  setNames(fit_g3$coefficients[, "Time_Cond3D_Ipsi"], rownames(cnt_filt)),
  norm_g3, which(cd_3d$Time_Cond == "3D_Ipsi"), which(cd_3d$Time_Cond == "3D_Cont"),
  pub_gen_3d
)

# Relevel to 4W_Cont and refit Wald test ONLY (preserving exact sizeFactors, dispersions & replaceCounts!)
dds_g4 <- dds_g3
dds_g4$Time_Cond <- relevel(dds_g4$Time_Cond, ref = "4W_Cont")
dds_g4 <- suppressMessages(nbinomWaldTest(dds_g4))
dds_g4_rep <- dds_g4
if ("replaceCounts" %in% assayNames(dds_g4_rep)) counts(dds_g4_rep) <- counts(dds_g4, replaced = TRUE)

cd_4w <- cd
cd_4w$Time_Cond <- relevel(cd_4w$Time_Cond, ref = "4W_Cont")
des_g4 <- model.matrix(~ batch + Time_Cond, data = cd_4w)
fit_g4 <- eBayes(lmFit(voom(calcNormFactors(DGEList(counts = cnt_filt)), des_g4, plot = FALSE), des_g4))

res_gen_4w <- run_contrast_audit(
  dds_g4, dds_g4_rep, "Time_Cond_4W_Ipsi_vs_4W_Cont", "General_4W_Ipsi_vs_Cont_batch",
  setNames(fit_g4$coefficients[, "Time_Cond4W_Ipsi"], rownames(cnt_filt)),
  norm_g3, which(cd_4w$Time_Cond == "4W_Ipsi"), which(cd_4w$Time_Cond == "4W_Cont"),
  pub_gen_4w
)

# 3. Also test General Injury WITHOUT batch (~ Time_Cond) to confirm exact match vs published thesis-supp tables
cat("\n--- 2. Sensitivity: General Injury Model ~ Time_Cond (without batch) ---\n")
flush.console()
dds_nb <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cnt_filt, cd_3d, design = ~ Time_Cond),
                                 parallel = TRUE, BPPARAM = bpp))
dds_nb_rep <- dds_nb
if ("replaceCounts" %in% assayNames(dds_nb_rep)) counts(dds_nb_rep) <- counts(dds_nb, replaced = TRUE)
des_nb <- model.matrix(~ Time_Cond, data = cd_3d)
fit_nb <- eBayes(lmFit(voom(calcNormFactors(DGEList(counts = cnt_filt)), des_nb, plot = FALSE), des_nb))
norm_nb <- counts(dds_nb, normalized = TRUE)

res_gen_3d_nobatch <- run_contrast_audit(
  dds_nb, dds_nb_rep, "Time_Cond_3D_Ipsi_vs_3D_Cont", "General_3D_Ipsi_vs_Cont_nobatch",
  setNames(fit_nb$coefficients[, "Time_Cond3D_Ipsi"], rownames(cnt_filt)),
  norm_nb, which(cd_3d$Time_Cond == "3D_Ipsi"), which(cd_3d$Time_Cond == "3D_Cont"),
  pub_gen_3d
)

out <- list(
  pmcid = "PMC10502896",
  doi = "10.1097/j.pain.0000000000002934",
  accession = "GSE216444",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_samples = ncol(cnt_mat),
  n_genes_retained = nrow(cnt_filt),
  runtime_sec = proc.time()[3] - t0,
  general_3D_batch = res_gen_3d,
  general_4W_batch = res_gen_4w,
  general_3D_nobatch = res_gen_3d_nobatch
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved:", out_json, "\n")
