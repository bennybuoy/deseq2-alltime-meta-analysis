#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11987708)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11987708
# ---------------------------------------------------------------------------
# Replay script for PMC11987708 (JEM 2025, DOI: 10.1084/jem.20241667)
# Dataset: GSE172450 (whole blood RNA-seq from controlled human malaria reinfection VAC063A-C)
# Paper method: DESeq2 pairwise group comparisons + lfcShrink(..., type = "normal")
#   Thresholds: padj < 0.05 and |fold-change| > 1.5 (|log2FC| > log2(1.5) = 0.5849625)
#   Globin transcripts discarded before DESeq2; volunteer 1040 excluded from 2nd infection (baseline QC fail).
# Compares buggy default lfcShrink (unreplaced counts) vs fixed lfcShrink (Cook's-replaced counts).

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11987708")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11987708", "replay_PMC11987708.json")

meta_path <- file.path(data_dir, "gse172450_metadata.tsv")
counts_dir <- file.path(data_dir, "counts")

meta <- fread(meta_path, sep = "\t", data.table = FALSE)
colnames(meta) <- c("gsm", "title", "volunteer", "n_inf", "timepoint", "file")
meta$volunteer <- as.character(meta$volunteer)

cat("Loaded metadata rows:", nrow(meta), "\n")

# Read all count files (samtools idxstats: col1=ENST, col2=len, col3=mapped_reads)
first_dt <- fread(file.path(counts_dir, meta$file[1]), header = FALSE, sep = "\t", data.table = FALSE)
keep_rows <- first_dt[[1]] != "*"
tx_ids <- first_dt[[1]][keep_rows]
n_tx <- length(tx_ids)
cat("Transcripts (excl *):", n_tx, "\n")

cnt_mat <- matrix(0L, nrow = n_tx, ncol = nrow(meta))
rownames(cnt_mat) <- tx_ids
colnames(cnt_mat) <- meta$gsm

for (i in seq_len(nrow(meta))) {
  dt <- fread(file.path(counts_dir, meta$file[i]), header = FALSE, sep = "\t", data.table = FALSE)
  dt <- dt[dt[[1]] != "*", ]
  if (!identical(dt[[1]], tx_ids)) {
    m <- match(tx_ids, dt[[1]])
    cnt_mat[, i] <- as.integer(dt[[3]][m])
  } else {
    cnt_mat[, i] <- as.integer(dt[[3]])
  }
}

# Check top expressed transcripts to identify globin transcripts (Ensembl release 98 HBA1/HBA2/HBB/HBD/HBG1/HBG2/HBM/HBQ1/HBZ)
row_sums <- rowSums(cnt_mat)
top_idx <- order(row_sums, decreasing = TRUE)[1:20]
cat("Top 15 expressed transcripts (sum across 68 samples, % of total):\n")
tot_reads <- sum(as.numeric(row_sums))
for (idx in top_idx[1:15]) {
  cat(sprintf("  %s : %12.0f (%.2f%%)\n", tx_ids[idx], row_sums[idx], 100 * row_sums[idx] / tot_reads))
}

# Known Ensembl human globin transcript IDs (HBB, HBA1, HBA2, HBD, HBG1, HBG2, HBM, HBQ1, HBZ, HBE1)
globin_ensts <- c(
  "ENST00000335295", "ENST00000647020", "ENST00000380315", "ENST00000485743", # HBB
  "ENST00000320868", "ENST00000251595", "ENST00000424801", "ENST00000462872", # HBA1 / HBA2
  "ENST00000380252", "ENST00000380237", "ENST00000380259", "ENST00000330597", # HBG1/2, HBD
  "ENST00000252951", "ENST00000199706", "ENST00000292896", "ENST00000252954", # HBM, HBQ1, HBE1, HBZ
  "ENST00000633227", "ENST00000642228", "ENST00000646891", "ENST00000380299"
)
globin_present <- intersect(globin_ensts, tx_ids)
globin_pct <- 100 * colSums(cnt_mat[globin_present, , drop = FALSE]) / colSums(cnt_mat)
cat(sprintf("Globin transcripts matched: %d; mean %% reads = %.2f%% (range %.2f%% - %.2f%%)\n",
            length(globin_present), mean(globin_pct), min(globin_pct), max(globin_pct)))

# Remove globin transcripts as specified in Methods
cnt_noglob <- cnt_mat[!(rownames(cnt_mat) %in% globin_present), , drop = FALSE]

# Helper function to run buggy vs fixed DESeq2 + lfcShrink(type="normal")
run_contrast <- function(name, sub_meta, group_col, ref_level, alt_level, paired = FALSE, min_row_sum = 10L) {
  cat("\n========================================\n")
  cat("Contrast:", name, "| paired =", paired, "\n")
  sub_cnt <- cnt_noglob[, sub_meta$gsm, drop = FALSE]
  keep <- rowSums(sub_cnt) >= min_row_sum
  sub_cnt <- sub_cnt[keep, , drop = FALSE]

  cd <- data.frame(
    row.names = sub_meta$gsm,
    group = factor(sub_meta[[group_col]], levels = c(ref_level, alt_level)),
    volunteer = factor(sub_meta$volunteer)
  )
  cat("Cell counts:\n")
  print(table(cd$group))
  cat(sprintf("  Transcripts passing rowSums >= %d: %d\n", min_row_sum, nrow(sub_cnt)))
  flush.console()

  des <- if (paired) ~ volunteer + group else ~ group
  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = cd, design = des)
  dds <- suppressMessages(DESeq(dds))

  coef_name <- paste0("group_", alt_level, "_vs_", ref_level)
  res_wald <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "normal"))

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "normal"))

  rep_flag <- if ("replace" %in% colnames(mcols(dds))) {
    !is.na(mcols(dds)$replace) & mcols(dds)$replace
  } else {
    rep(FALSE, nrow(dds))
  }
  n_replaced <- sum(rep_flag)

  # Identify tested genes (non-NA padj or non-NA buggy & fixed LFC)
  valid <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  n_tested <- sum(!is.na(res_wald$padj))

  bug_lfc <- res_bug$log2FoldChange
  fix_lfc <- res_fix$log2FoldChange
  wald_lfc <- res_wald$log2FoldChange
  padj <- res_wald$padj

  flips <- valid & (sign(bug_lfc) != sign(fix_lfc)) & (bug_lfc != 0) & (fix_lfc != 0)
  sig <- !is.na(padj) & padj < 0.05
  sig_fc15_bug <- sig & abs(bug_lfc) > log2(1.5)
  sig_fc15_fix <- sig & abs(fix_lfc) > log2(1.5)
  sig_fc15_wald <- sig & abs(wald_lfc) > log2(1.5)

  sig_flips <- flips & sig
  sig_flips_fc15 <- sig_flips & (abs(bug_lfc) > log2(1.5) | abs(fix_lfc) > log2(1.5))

  delta <- abs(bug_lfc - fix_lfc)
  sig_delta_ge1 <- sig & valid & (delta >= 1.0)
  max_abs_delta_sig <- if (any(sig & valid)) max(delta[sig & valid], na.rm = TRUE) else 0.0

  cat(sprintf("  n_tested=%d | n_replaced=%d | n_sig(padj<0.05)=%d | DEGs(FC>1.5): bug=%d fix=%d wald=%d\n",
              n_tested, n_replaced, sum(sig), sum(sig_fc15_bug, na.rm=TRUE), sum(sig_fc15_fix, na.rm=TRUE), sum(sig_fc15_wald, na.rm=TRUE)))
  cat(sprintf("  n_total_flips=%d | n_sig_flips(padj<0.05)=%d | n_sig_flips(FC>1.5)=%d | n_sig_delta>=1=%d | max_abs_delta_sig=%.4f\n",
              sum(flips), sum(sig_flips), sum(sig_flips_fc15), sum(sig_delta_ge1), max_abs_delta_sig))

  # Independent verification (limma-voom + Wilcoxon AUC) on sig_flips
  flip_idx <- which(sig_flips)
  flip_details <- list()
  limma_agree_fix <- NA_integer_
  wilcox_agree_fix <- NA_integer_

  if (length(flip_idx) > 0) {
    # limma-voom using exact same design matrix from colData(dds)
    design_mat <- model.matrix(des, data = as.data.frame(colData(dds)))
    dge <- DGEList(counts = sub_cnt)
    dge <- calcNormFactors(dge)
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- lmFit(v, design_mat)
    fit <- eBayes(fit)
    coef_col <- ncol(design_mat)
    tt <- topTable(fit, coef = coef_col, number = Inf, sort.by = "none")

    norm_cnt <- counts(dds, normalized = TRUE)
    idx_alt <- which(cd$group == alt_level)
    idx_ref <- which(cd$group == ref_level)

    l_ag <- 0L
    w_ag <- 0L
    for (gi in flip_idx) {
      g <- rownames(dds)[gi]
      b_l <- bug_lfc[gi]
      f_l <- fix_lfc[gi]
      w_l <- wald_lfc[gi]
      p_a <- padj[gi]
      lv_lfc <- tt[g, "logFC"]
      lv_p <- tt[g, "adj.P.Val"]

      x_alt <- as.numeric(norm_cnt[gi, idx_alt])
      x_ref <- as.numeric(norm_cnt[gi, idx_ref])
      # Mann-Whitney U / AUC: P(X_alt > X_ref) + 0.5*P(X_alt == X_ref)
      rk <- rank(c(x_alt, x_ref))
      u_stat <- sum(rk[seq_along(x_alt)]) - length(x_alt) * (length(x_alt) + 1) / 2
      auc <- u_stat / (length(x_alt) * length(x_ref))

      lv_ok <- sign(lv_lfc) == sign(f_l)
      wc_ok <- ((auc > 0.5 && f_l > 0) || (auc < 0.5 && f_l < 0))
      if (isTRUE(lv_ok)) l_ag <- l_ag + 1L
      if (isTRUE(wc_ok)) w_ag <- w_ag + 1L

      flip_details[[length(flip_details) + 1L]] <- list(
        transcript = g,
        baseMean = as.numeric(res_wald$baseMean[gi]),
        wald_lfc = as.numeric(w_l),
        buggy_normal_lfc = as.numeric(b_l),
        fixed_normal_lfc = as.numeric(f_l),
        abs_delta = as.numeric(abs(b_l - f_l)),
        padj = as.numeric(p_a),
        replaced = isTRUE(rep_flag[gi]),
        limma_voom_lfc = as.numeric(lv_lfc),
        limma_voom_padj = as.numeric(lv_p),
        limma_agrees_fixed = isTRUE(lv_ok),
        wilcox_auc = as.numeric(auc),
        wilcox_agrees_fixed = isTRUE(wc_ok),
        raw_max_alt = max(sub_cnt[gi, idx_alt]),
        raw_med_alt = median(sub_cnt[gi, idx_alt]),
        raw_max_ref = max(sub_cnt[gi, idx_ref]),
        raw_med_ref = median(sub_cnt[gi, idx_ref])
      )
    }
    limma_agree_fix <- l_ag
    wilcox_agree_fix <- w_ag
    cat(sprintf("  Verification on %d sig flips: limma-voom agrees with fixed = %d/%d, Wilcoxon AUC agrees with fixed = %d/%d\n",
                length(flip_idx), l_ag, length(flip_idx), w_ag, length(flip_idx)))
    flush.console()
  }

  top_flips <- if (length(flip_details) > 0) {
    head(flip_details[order(-vapply(flip_details, function(x) x$abs_delta, numeric(1)))], 30)
  } else {
    list()
  }

  list(
    contrast = name,
    design = paste(deparse(des), collapse = " "),
    ref_level = ref_level,
    alt_level = alt_level,
    cell_counts = as.list(table(cd$group)),
    n_genes_tested = as.integer(n_tested),
    n_replaced = as.integer(n_replaced),
    n_sig_padj05 = as.integer(sum(sig)),
    n_deg_fc15_buggy = as.integer(sum(sig_fc15_bug, na.rm = TRUE)),
    n_deg_fc15_fixed = as.integer(sum(sig_fc15_fix, na.rm = TRUE)),
    n_deg_fc15_wald = as.integer(sum(sig_fc15_wald, na.rm = TRUE)),
    n_total_flips = as.integer(sum(flips)),
    n_sig_flips = as.integer(sum(sig_flips)),
    n_sig_flips_fc15 = as.integer(sum(sig_flips_fc15)),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge1)),
    max_abs_delta_sig = as.numeric(max_abs_delta_sig),
    limma_voom_agrees_fixed = limma_agree_fix,
    wilcoxon_auc_agrees_fixed = wilcox_agree_fix,
    sig_flip_details = top_flips
  )
}

results_list <- list()

# Longitudinal 10 volunteers who had 1st & 2nd infection (VAC063A/B)
vols_10 <- c("1039", "1040", "1061", "1065", "1067", "1068", "1075", "6032", "806", "818")
vols_9 <- setdiff(vols_10, "1040")

# 1. First infection diagnosis vs baseline (n=10 vs 10, longitudinal VAC063A/B, unpaired)
m1 <- meta[meta$volunteer %in% vols_10 & meta$timepoint %in% c("before_first_inf_(baseline)", "after_first_inf_(diagnosis)"), ]
m1$grp <- ifelse(m1$timepoint == "before_first_inf_(baseline)", "baseline", "diagnosis")
results_list$first_diag_vs_base_n10_unpaired <- run_contrast("first_diag_vs_base_n10_unpaired", m1, "grp", "baseline", "diagnosis", paired = FALSE)

# 2. Second infection diagnosis vs baseline (n=9 vs 9, excl vol 1040, unpaired)
m3 <- meta[meta$volunteer %in% vols_9 & meta$timepoint %in% c("before_second_inf_(baseline)", "after_second_inf_(diagnosis)"), ]
m3$grp <- ifelse(m3$timepoint == "before_second_inf_(baseline)", "baseline", "diagnosis")
results_list$second_diag_vs_base_n9_unpaired <- run_contrast("second_diag_vs_base_n9_unpaired", m3, "grp", "baseline", "diagnosis", paired = FALSE)

# 3. Fig 2B: Second vs First infection at baseline (n=9 vs 10, unpaired)
m4 <- meta[(meta$volunteer %in% vols_10 & meta$timepoint == "before_first_inf_(baseline)") |
           (meta$volunteer %in% vols_9 & meta$timepoint == "before_second_inf_(baseline)"), ]
m4$grp <- ifelse(m4$timepoint == "before_first_inf_(baseline)", "inf1", "inf2")
results_list$inf2_vs_inf1_baseline_n9v10 <- run_contrast("inf2_vs_inf1_baseline_n9v10", m4, "grp", "inf1", "inf2", paired = FALSE)

# 4. Fig 2B: Second vs First infection at diagnosis (n=9 vs 10, unpaired)
m5 <- meta[(meta$volunteer %in% vols_10 & meta$timepoint == "after_first_inf_(diagnosis)") |
           (meta$volunteer %in% vols_9 & meta$timepoint == "after_second_inf_(diagnosis)"), ]
m5$grp <- ifelse(m5$timepoint == "after_first_inf_(diagnosis)", "inf1", "inf2")
results_list$inf2_vs_inf1_diagnosis_n9v10 <- run_contrast("inf2_vs_inf1_diagnosis_n9v10", m5, "grp", "inf1", "inf2", paired = FALSE)

# 5. Sensitivity check: First infection diagnosis vs baseline PAIRED (~ volunteer + group)
results_list$first_diag_vs_base_n10_paired <- run_contrast("first_diag_vs_base_n10_paired", m1, "grp", "baseline", "diagnosis", paired = TRUE)

out <- list(
  pmcid = "PMC11987708",
  accession = "GSE172450",
  shrinkage_type = "normal",
  deseq2_version = as.character(packageVersion("DESeq2")),
  r_version = R.version.string,
  globin_transcripts_removed = length(globin_present),
  globin_mean_pct = mean(globin_pct),
  contrasts = results_list
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nWrote results to:", out_json, "\n")
