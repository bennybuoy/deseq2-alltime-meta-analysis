#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13061046)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13061046
# ---------------------------------------------------------------------------
# Standalone replay script for PMC13061046 (bioRxiv, 2026-03-23; doi:10.64898/2026.03.10.710544)
# Datasets:
#   1) GSE324044: CSF bulk RNA-seq (64 samples from 53 patients; Early <=D7 n=44 vs Week4 D28 n=20; 3 input-RNA batches 0.5/1/2 ng)
#      - Paper Fig 5A-C & Methods: genes with raw counts >=5 in >=5 samples, DESeq2 + apeglm, design = ~ batch + tp_grp (unpaired all 64 samples, Fig 5C top row; 55/64 samples in cells >=7) + paired sensitivity (~ patient_id + tp_grp, Fig 5C bottom row, max cell n=1 -> immune).
#   2) GSE324265: Blood bulk RNA-seq (125 samples from 42 patients; D0=40, D7=35, D14=28, D56=22)
#      - Paper Fig 5D-E & Methods: genes with raw counts >=5 in >=5 samples, DESeq2 + apeglm. Tests unpaired ~ timepoint (all 125 samples in cells >=22) + paired ~ patient_id + timepoint (immune).
# Compares default buggy lfcShrink(type="apeglm") (❌) vs fixed replaced-counts lfcShrink (✅).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13061046")
out_json <- file.path(data_dir, "replay_PMC13061046_summary.json")

calc_wilcox_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case)
  n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_deseq_audit <- function(label, cts, coldata, design_formula, coef_name, case_mask, ctrl_mask, voom_coef, gene_map = NULL) {
  cat(sprintf("\n================ %s ================\n", label))
  # Paper filter: raw counts >= 5 in >= 5 samples
  keep <- rowSums(cts >= 5) >= 5
  cts <- cts[keep, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = coldata, design = design_formula)
  dds <- suppressMessages(DESeq(dds, quiet = TRUE))

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- sum(mcols(dds)$replace, na.rm = TRUE)
  res_mle <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  padj <- res_bug$padj
  pval <- res_bug$pvalue
  lfc_mle <- res_mle$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  delta <- lfc_bug - lfc_fix
  abs_delta <- abs(delta)

  n_tested <- sum(!is.na(padj))
  sig_idx <- which(!is.na(padj) & padj < 0.05)
  flip_mask <- !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
  sig_flip_idx <- intersect(which(flip_mask), sig_idx)
  sig_d1_idx <- intersect(which(!is.na(abs_delta) & abs_delta >= 1), sig_idx)
  sig_d05_idx <- intersect(which(!is.na(abs_delta) & abs_delta >= 0.5), sig_idx)

  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0
  max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0

  # limma-voom comparator on same filtered raw integer counts & design
  dm <- model.matrix(design_formula, data = coldata)
  v <- voom(cts, dm, plot = FALSE)
  fit <- eBayes(lmFit(v, dm))
  limma_lfc <- fit$coefficients[, voom_coef]
  limma_padj <- p.adjust(fit$p.value[, voom_coef], method = "BH")

  # Wilcoxon AUC on original normalized counts
  norm_cts <- counts(dds, normalized = TRUE)

  limma_fix <- 0L; limma_bug <- 0L
  wilcox_fix <- 0L; wilcox_bug <- 0L; wilcox_tie <- 0L

  inspect_idx <- sort(unique(c(sig_flip_idx, head(sig_idx[order(abs_delta[sig_idx], decreasing = TRUE)], 10))))
  gene_details <- list()
  for (idx in inspect_idx) {
    gid <- rownames(dds)[idx]
    gn <- if (!is.null(gene_map) && gid %in% names(gene_map)) unname(gene_map[gid]) else gid
    auc <- calc_wilcox_auc(norm_cts[idx, case_mask], norm_cts[idx, ctrl_mask])
    llfc <- unname(limma_lfc[idx])
    is_flip <- idx %in% sig_flip_idx
    if (is_flip) {
      if (sign(llfc) == sign(lfc_fix[idx])) limma_fix <- limma_fix + 1L
      else if (sign(llfc) == sign(lfc_bug[idx])) limma_bug <- limma_bug + 1L
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (ws == sign(lfc_fix[idx])) wilcox_fix <- wilcox_fix + 1L
      else if (ws == sign(lfc_bug[idx])) wilcox_bug <- wilcox_bug + 1L
      else wilcox_tie <- wilcox_tie + 1L
    }
    gene_details[[length(gene_details) + 1]] <- list(
      gene_id = gid,
      gene_name = gn,
      replaced = isTRUE(mcols(dds)$replace[idx]),
      is_sig_flip = is_flip,
      baseMean = unname(res_bug$baseMean[idx]),
      pvalue = unname(pval[idx]),
      padj = unname(padj[idx]),
      lfc_mle = unname(lfc_mle[idx]),
      lfc_bug = unname(lfc_bug[idx]),
      lfc_fix = unname(lfc_fix[idx]),
      delta_bug_minus_fix = unname(delta[idx]),
      abs_delta = unname(abs_delta[idx]),
      limma_voom_lfc = llfc,
      limma_voom_padj = unname(limma_padj[idx]),
      wilcox_auc_norm = auc
    )
  }

  cat(sprintf("n_genes_filtered=%d | n_tested=%d | n_sig=%d | replaceCounts=%s | n_replaced=%d\n",
              nrow(dds), n_tested, length(sig_idx), has_rep, n_rep))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | n_sig_delta_ge_0.5=%d\n",
              sum(flip_mask), length(sig_flip_idx), length(sig_d1_idx), length(sig_d05_idx)))
  cat(sprintf("max_abs_delta_all=%.4f | max_abs_delta_sig=%.4f\n", max_d_all, max_d_sig))
  if (length(sig_flip_idx) > 0) {
    cat(sprintf("Sig-flip agreement -> limma-voom: %d/%d fixed (%d buggy) | Wilcoxon AUC: %d/%d fixed (%d buggy, %d ties)\n",
                limma_fix, length(sig_flip_idx), limma_bug, wilcox_fix, length(sig_flip_idx), wilcox_bug, wilcox_tie))
    for (gd in gene_details) {
      if (gd$is_sig_flip) {
        cat(sprintf("  FLIP %s: padj=%.3g | MLE=%+.3f | bug(X)=%+.4f | fix(OK)=%+.4f | |d|=%.4f | limma=%+.3f | AUC=%.3f\n",
                    gd$gene_id, gd$padj, gd$lfc_mle, gd$lfc_bug, gd$lfc_fix, gd$abs_delta, gd$limma_voom_lfc, gd$wilcox_auc_norm))
      }
    }
  }

  # Published Fig 5A/5C marker gene sanity check (Ensembl IDs for ISG15, MX1, IFIT1, IFIT3, RORC, TREM2, SLC1A3, GNLY, CXCR2, IL1RN, MMP9)
  markers <- c(
    ISG15 = "ENSG00000187608", MX1 = "ENSG00000157601", IFIT1 = "ENSG00000185745",
    IFIT3 = "ENSG00000119917", IRF7 = "ENSG00000185507", GBP1 = "ENSG00000117228",
    RORC = "ENSG00000143365", TREM2 = "ENSG00000095970", SLC1A3 = "ENSG00000079215",
    GNLY = "ENSG00000115523", CXCR2 = "ENSG00000180871", IL1RN = "ENSG00000136689",
    MMP9 = "ENSG00000100985"
  )
  marker_out <- list()
  for (mk in names(markers)) {
    gid <- markers[mk]
    if (gid %in% rownames(dds)) {
      j <- which(rownames(dds) == gid)
      marker_out[[mk]] <- list(
        gene_id = gid, lfc_bug = unname(lfc_bug[j]), lfc_fix = unname(lfc_fix[j]),
        padj = unname(padj[j]), replaced = isTRUE(mcols(dds)$replace[j])
      )
    }
  }

  list(
    label = label,
    design = paste(deparse(design_formula), collapse = ""),
    coef = coef_name,
    n_samples = nrow(coldata),
    n_genes_filtered = nrow(dds),
    n_genes_tested = n_tested,
    n_sig_padj_lt_0_05 = length(sig_idx),
    replaceCounts_present = has_rep,
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flip_mask)),
    n_sig_flips = as.integer(length(sig_flip_idx)),
    n_sig_delta_ge_1 = as.integer(length(sig_d1_idx)),
    n_sig_delta_ge_0_5 = as.integer(length(sig_d05_idx)),
    max_abs_delta_all = max_d_all,
    max_abs_delta_sig = max_d_sig,
    sig_flip_comparator_agreement = list(
      limma_voom_agrees_fixed = limma_fix,
      limma_voom_agrees_buggy = limma_bug,
      wilcoxon_auc_agrees_fixed = wilcox_fix,
      wilcoxon_auc_agrees_buggy = wilcox_bug,
      wilcoxon_auc_ties = wilcox_tie
    ),
    highlighted_genes = gene_details,
    published_markers = marker_out
  )
}

results_all <- list()

# ---- 1. CSF bulk RNA-seq (GSE324044, n=64): Unpaired ~ batch + tp_grp (Fig 5A-C top row) ----
csf_meta <- read.csv(file.path(data_dir, "GSE324044_merged_metadata.csv"), stringsAsFactors = FALSE)
csf_df <- read.table(file.path(data_dir, "GSE324044_raw_counts.tsv"), header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
csf_cts <- as.matrix(csf_df[, csf_meta$sample, drop = FALSE])
mode(csf_cts) <- "integer"

csf_cd <- data.frame(
  batch = factor(csf_meta$batch, levels = c("0.5", "1", "2")),
  tp_grp = factor(csf_meta$tp_grp, levels = c("Early", "Week4")),
  patient_id = factor(csf_meta$patient_id),
  row.names = csf_meta$sample
)

results_all[["GSE324044_CSF_unpaired_batch_tp"]] <- run_deseq_audit(
  "GSE324044_CSF_unpaired_Week4_vs_Early_batch_adj",
  csf_cts, csf_cd, ~ batch + tp_grp, "tp_grp_Week4_vs_Early",
  case_mask = which(csf_cd$tp_grp == "Week4"),
  ctrl_mask = which(csf_cd$tp_grp == "Early"),
  voom_coef = "tp_grpWeek4"
)

# Sensitivity: CSF paired patients only (~ patient_id + tp_grp, Fig 5C bottom row)
pt_tab <- table(csf_cd$patient_id)
paired_pts <- names(pt_tab)[pt_tab == 2]
keep_p <- csf_cd$patient_id %in% paired_pts
csf_cd_p <- droplevels(csf_cd[keep_p, , drop = FALSE])
results_all[["GSE324044_CSF_paired_patient_tp"]] <- run_deseq_audit(
  "GSE324044_CSF_paired_Week4_vs_Early",
  csf_cts[, keep_p, drop = FALSE], csf_cd_p, ~ patient_id + tp_grp, "tp_grp_Week4_vs_Early",
  case_mask = which(csf_cd_p$tp_grp == "Week4"),
  ctrl_mask = which(csf_cd_p$tp_grp == "Early"),
  voom_coef = "tp_grpWeek4"
)

# ---- 2. Blood bulk RNA-seq (GSE324265, n=125): Unpaired ~ timepoint (D7/D14/D56 vs D0) ----
bld_meta <- read.csv(gzfile(file.path(data_dir, "GSE324265_blood_rnaseq_metadata.csv.gz")), stringsAsFactors = FALSE)
bld_df <- read.csv(gzfile(file.path(data_dir, "GSE324265_processed_data.csv.gz")), check.names = FALSE, row.names = 1)
bld_cts <- as.matrix(bld_df[, bld_meta$sample, drop = FALSE])
mode(bld_cts) <- "integer"

bld_cd <- data.frame(
  timepoint = factor(bld_meta$timepoint, levels = c("D0", "D7", "D14", "D56")),
  patient_id = factor(bld_meta$patient_id),
  row.names = bld_meta$sample
)

results_all[["GSE324265_Blood_unpaired_D56_vs_D0"]] <- run_deseq_audit(
  "GSE324265_Blood_unpaired_D56_vs_D0",
  bld_cts, bld_cd, ~ timepoint, "timepoint_D56_vs_D0",
  case_mask = which(bld_cd$timepoint == "D56"),
  ctrl_mask = which(bld_cd$timepoint == "D0"),
  voom_coef = "timepointD56"
)

results_all[["GSE324265_Blood_unpaired_D7_vs_D0"]] <- run_deseq_audit(
  "GSE324265_Blood_unpaired_D7_vs_D0",
  bld_cts, bld_cd, ~ timepoint, "timepoint_D7_vs_D0",
  case_mask = which(bld_cd$timepoint == "D7"),
  ctrl_mask = which(bld_cd$timepoint == "D0"),
  voom_coef = "timepointD7"
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(results_all, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved summary to:", out_json, "\n")
