#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9977299)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9977299
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9977299
# Title:   Oral vitamin D3 modulates human skin transcriptional response to
#          nitrogen mustard-induced acute inflammation
# Authors: Das et al., JCI Insight (2023)
# DOI:     10.1172/jci.insight.163789 | PMCID: PMC9977299
# Accessions: GSE218810 (110 human skin biopsies across 28 subjects, 11 groups:
#             Baseline n=28, 72h Post-1st Mild n=14 / Severe n=14,
#             72h Post-2nd Mild-Placebo n=8 / Severe-VitD n=8 / Mild-VitD n=6 / Severe-Placebo n=6,
#             6wk Post-2nd Mild-Placebo n=8 / Severe-VitD n=8 / Mild-VitD n=5 / Severe-Placebo n=5)
# Design:  ~ group (11-level timepoint x exposure x treatment factor, ref = Baseline n=28)
# Shrinkage: lfcShrink(..., coef = ..., type = "apeglm") [both default padj<0.05 and lfcThreshold=1 s<0.005]
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("=== Replay PMC9977299 (GSE218810 Human Skin Biopsies, n=110) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "| apeglm:", as.character(packageVersion("apeglm")),
    "| limma:", as.character(packageVersion("limma")), "\n")

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9977299")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9977299", "replay_PMC9977299.json")

meta <- read.csv(file.path(data_dir, "metadata_GSE218810.csv"), stringsAsFactors = FALSE)
rownames(meta) <- meta$sample_id

df <- read.delim(gzfile(file.path(data_dir, "GSE218810_RNAseq_raw_counts.txt.gz")),
                 check.names = FALSE, stringsAsFactors = FALSE)
gids <- df[[1]]
cts  <- as.matrix(df[, -1, drop = FALSE])
rownames(cts) <- gids
storage.mode(cts) <- "integer"

sids <- intersect(colnames(cts), rownames(meta))
cts  <- cts[, sids, drop = FALSE]
meta <- meta[sids, , drop = FALSE]

# Clean short group names
meta$grp <- factor(meta$group)
meta$grp <- relevel(meta$grp, ref = "Biopsy_Baseline__Unexposed__Untreated")

cat("Group sizes (n=110 total):\n")
print(table(meta$grp))

# Standard minimal nonzero filter
keep <- rowSums(cts >= 10) >= 5
cts_f <- cts[keep, , drop = FALSE]
cat("Filtered matrix:", nrow(cts_f), "x", ncol(cts_f), "(of", nrow(cts), "raw genes)\n")

dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = meta, design = ~ grp)
dds <- DESeq(dds)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

rep_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
rep_flag[is.na(rep_flag)] <- FALSE
cat("Total Cook's-replaced genes across 11-group model:", sum(rep_flag), "\n")

# Orthogonal voom fit once on full design
norm_cts <- counts(dds, normalized = TRUE)
design_m <- model.matrix(~ grp, data = meta)
v <- limma::voom(cts_f, design_m, plot = FALSE)
fit <- limma::eBayes(limma::lmFit(v, design_m))

eval_contrast <- function(coef_name, target_grp, label) {
  cat(sprintf("\n--- Contrast: %s (%s) ---\n", label, coef_name))
  res_uns <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm")
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm")

  # Also check paper's exact lfcThreshold=1 (s < 0.005)
  res_bug_t1 <- lfcShrink(dds, coef = coef_name, type = "apeglm", lfcThreshold = 1)
  res_fix_t1 <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", lfcThreshold = 1)

  tested <- !is.na(res_bug$padj)
  sig05  <- tested & (res_bug$padj < 0.05)
  sig_s005 <- !is.na(res_bug_t1$svalue) & (res_bug_t1$svalue < 0.005)

  lb <- res_bug$log2FoldChange
  lf <- res_fix$log2FoldChange
  lu <- res_uns$log2FoldChange
  dl <- lb - lf

  flip_all <- !is.na(lb) & !is.na(lf) & (sign(lb) * sign(lf) < 0)
  flip_sig <- sig05 & flip_all
  flip_s005 <- sig_s005 & flip_all
  d_ge1_sig <- sig05 & !is.na(dl) & (abs(dl) >= 1.0)
  max_d_sig <- if (any(sig05 & !is.na(dl))) max(abs(dl[sig05]), na.rm = TRUE) else 0.0

  cat(sprintf("[%s] tested=%d | replaced=%d | total_flips=%d | sig_flips(padj<0.05)=%d | sig_flips(s<0.005)=%d | sig_d>=1=%d | max_d_sig=%.6f\n",
              label, sum(tested), sum(rep_flag), sum(flip_all), sum(flip_sig), sum(flip_s005), sum(d_ge1_sig), max_d_sig))

  voom_col <- paste0("grp", target_grp)
  voom_lfc <- if (voom_col %in% colnames(fit$coefficients)) fit$coefficients[, voom_col] else setNames(rep(NA_real_, nrow(cts_f)), rownames(cts_f))

  i_case <- which(meta$grp == target_grp)
  i_ctrl <- which(meta$grp == "Biopsy_Baseline__Unexposed__Untreated")

  idx <- which(flip_sig)
  vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
  top_flips <- list()
  if (length(idx) > 0) {
    ord <- idx[order(abs(dl[idx]), decreasing = TRUE)]
    for (k in seq_along(ord)) {
      g <- ord[k]
      gid <- rownames(dds)[g]
      x1 <- as.numeric(norm_cts[g, i_case])
      x0 <- as.numeric(norm_cts[g, i_ctrl])
      auc <- as.numeric(suppressWarnings(wilcox.test(x1, x0))$statistic) / (length(x1) * length(x0))
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      vv <- unname(voom_lfc[gid])
      vs <- if (!is.na(vv) && vv != 0) sign(vv) else 0
      fs <- sign(lf[g])
      if (vs != 0) { vt <- vt + 1L; if (vs == fs) vf <- vf + 1L }
      if (ws != 0) { wt <- wt + 1L; if (ws == fs) wf <- wf + 1L }
      if (k <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gid,
          lfc_buggy = lb[g],
          lfc_fixed = lf[g],
          lfc_unshrunk = lu[g],
          delta = dl[g],
          abs_delta = abs(dl[g]),
          padj = res_bug$padj[g],
          svalue_buggy_t1 = res_bug_t1$svalue[g],
          svalue_fixed_t1 = res_fix_t1$svalue[g],
          baseMean = res_bug$baseMean[g],
          voom_lfc = vv,
          wilcox_auc = auc
        )
      }
    }
  }
  cat(sprintf("[%s] voom_fixed=%d/%d | wilcox_fixed=%d/%d\n", label, vf, vt, wf, wt))
  if (length(top_flips) > 0) {
    for (f in top_flips[seq_len(min(6, length(top_flips)))]) {
      cat(sprintf("  %s: buggy=%.4f -> fixed=%.4f (uns=%.4f, padj=%.3e, voom=%.4f, AUC=%.3f)\n",
                  f$gene, f$lfc_buggy, f$lfc_fixed, f$lfc_unshrunk, f$padj, f$voom_lfc, f$wilcox_auc))
    }
  }

  list(
    label = label,
    coef = coef_name,
    n_case = length(i_case),
    n_ctrl = length(i_ctrl),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_flips_svalue005 = as.integer(sum(flip_s005)),
    n_sig_delta_ge_1 = as.integer(sum(d_ge1_sig)),
    max_abs_delta_sig = max_d_sig,
    voom_fixed = vf,
    voom_total = vt,
    wilcox_fixed = wf,
    wilcox_total = wt,
    top_sig_flips = top_flips
  )
}

# Primary contrasts vs Baseline (n=28): 72h Post-1st Severe (n=14), 72h Post-1st Mild (n=14), 72h Post-2nd Severe VitD (n=8), 72h Post-2nd Mild Placebo (n=8)
c_sev1 <- eval_contrast(
  "grp_Biopsy_72hrs_Post_1st_Exposure__72hrs_Post_1st_Exposure_Severe__Untreated_vs_Biopsy_Baseline__Unexposed__Untreated",
  "Biopsy_72hrs_Post_1st_Exposure__72hrs_Post_1st_Exposure_Severe__Untreated",
  "72h_Post1st_Severe_vs_Baseline_14v28"
)
c_mld1 <- eval_contrast(
  "grp_Biopsy_72hrs_Post_1st_Exposure__72hrs_Post_1st_Exposure_Mild__Untreated_vs_Biopsy_Baseline__Unexposed__Untreated",
  "Biopsy_72hrs_Post_1st_Exposure__72hrs_Post_1st_Exposure_Mild__Untreated",
  "72h_Post1st_Mild_vs_Baseline_14v28"
)
c_sev2_vd <- eval_contrast(
  "grp_Biopsy_72hrs_Post_2nd_Exposure__72hrs_Post_2nd_Exposure_Severe__VitaminD_vs_Biopsy_Baseline__Unexposed__Untreated",
  "Biopsy_72hrs_Post_2nd_Exposure__72hrs_Post_2nd_Exposure_Severe__VitaminD",
  "72h_Post2nd_Severe_VitD_vs_Baseline_8v28"
)

out <- list(
  pmcid = "PMC9977299",
  primary_contrast = c_sev1$label,
  design = "~ grp (11-level timepoint x exposure x treatment, n=110)",
  shrinkage_type = "apeglm",
  contrasts = list(
    severe_72h_1st_vs_baseline = c_sev1,
    mild_72h_1st_vs_baseline = c_mld1,
    severe_72h_2nd_vitd_vs_baseline = c_sev2_vd
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
