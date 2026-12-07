#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8996906)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8996906
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC8996906
# Title:   Reduction of Metastasis via Epigenetic Modulation in a Murine Model
#          of Metastatic Triple Negative Breast Cancer (TNBC)
# Authors: Messerli et al., Cancers (2022)
# DOI:     10.3390/cancers14071753 | PMCID: PMC8996906
# Accessions: GDC TCGA-BRCA primary basal-like tumors (PanCanAtlas BRCA_Basal,
#             n=168 matched in BRCA_clean.rds; paper reports n=165) vs solid
#             tissue normal breast (n=15 Basal-matched / n=112 total in BRCA_clean.rds; paper reports n=18)
# Design:  ~ condition (Basal_Tumor vs Solid_Normal, ref = "Normal")
# Shrinkage: lfcShrink(..., coef = "condition_Basal_Tumor_vs_Normal", type = "apeglm")
# Published check: Fig 2b 4SC-202 targets (HDAC1, HDAC2, HDAC3, KDM1A/LSD1)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("=== Replay PMC8996906 (TCGA-BRCA Basal-like vs Normal Breast) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "| apeglm:", as.character(packageVersion("apeglm")),
    "| limma:", as.character(packageVersion("limma")), "\n")

brca_rds <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "BRCA_clean.rds")
sub_csv  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8996906", "brca_subtypes.csv")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8996906", "replay_PMC8996906.json")

brca <- readRDS(brca_rds)
sub  <- read.csv(sub_csv, stringsAsFactors = FALSE)
basal_patients <- sub$patient_id[sub$subtype == "BRCA_Basal"]

sm <- brca$sample_meta
cat("BRCA_clean.rds strata:\n")
print(table(sm$stratum))

# Select primary tumors matching PanCanAtlas BRCA_Basal + all solid tissue normals ("matched_normal" in BRCA_clean.rds)
idx_basal  <- which(sm$stratum == "primary_tumour" & sm$patient_id %in% basal_patients)
idx_normal <- which(sm$stratum == "matched_normal")
# Also check matched-normal subset for Basal patients (matches paper's n=18 normal breast tissue!)
idx_basal_matched_norm <- which(sm$stratum == "matched_normal" & sm$patient_id %in% basal_patients)
cat(sprintf("Matched counts: Basal primary tumors=%d | All solid_tissue_normal=%d | Basal-patient matched normals=%d\n",
            length(idx_basal), length(idx_normal), length(idx_basal_matched_norm)))

sym_map <- setNames(brca$gene_info$gene_name, brca$gene_info$gene_id)

run_brca <- function(norm_idx, label) {
  cat(sprintf("\n--- Running %s (Basal=%d vs Normal=%d) ---\n", label, length(idx_basal), length(norm_idx)))
  use_idx <- c(norm_idx, idx_basal)
  cts <- brca$counts[, use_idx, drop = FALSE]
  storage.mode(cts) <- "integer"
  md <- data.frame(
    sample_id = colnames(cts),
    condition = factor(c(rep("Normal", length(norm_idx)), rep("Basal_Tumor", length(idx_basal))),
                       levels = c("Normal", "Basal_Tumor")),
    row.names = colnames(cts),
    stringsAsFactors = FALSE
  )

  # Filter low-count genes (at least 10 reads total)
  keep <- rowSums(cts) >= 10
  cts_f <- cts[keep, , drop = FALSE]
  cat("Matrix dim:", nrow(cts_f), "x", ncol(cts_f), "\n")

  dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = md, design = ~ condition)
  dds <- DESeq(dds)

  coef_name <- "condition_Basal_Tumor_vs_Normal"
  stopifnot(coef_name %in% resultsNames(dds))

  res_uns <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm")

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm")

  rep_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  rep_flag[is.na(rep_flag)] <- FALSE

  tested <- !is.na(res_bug$padj)
  sig05  <- tested & (res_bug$padj < 0.05)

  lb <- res_bug$log2FoldChange
  lf <- res_fix$log2FoldChange
  lu <- res_uns$log2FoldChange
  dl <- lb - lf

  flip_all <- !is.na(lb) & !is.na(lf) & (sign(lb) * sign(lf) < 0)
  flip_sig <- sig05 & flip_all
  d_ge1_sig <- sig05 & !is.na(dl) & (abs(dl) >= 1.0)
  max_d_sig <- if (any(sig05 & !is.na(dl))) max(abs(dl[sig05]), na.rm = TRUE) else 0.0

  cat(sprintf("[%s] tested=%d | replaced=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.6f\n",
              label, sum(tested), sum(rep_flag), sum(flip_all), sum(flip_sig), sum(d_ge1_sig), max_d_sig))

  # Published Fig 2b 4SC-202 targets check
  targets <- c("HDAC1", "HDAC2", "HDAC3", "KDM1A")
  target_check <- list()
  for (tg in targets) {
    g_hit <- names(sym_map)[sym_map == tg]
    g_hit <- intersect(g_hit, rownames(dds))
    if (length(g_hit) > 0) {
      gid <- g_hit[1]
      g_i <- match(gid, rownames(dds))
      target_check[[tg]] <- list(
        gene = gid,
        lfc_buggy = lb[g_i],
        lfc_fixed = lf[g_i],
        padj = res_bug$padj[g_i],
        replaced = rep_flag[g_i]
      )
      cat(sprintf("  Fig2b target %s (%s): buggy=%.4f, fixed=%.4f, padj=%.3e, replaced=%s\n",
                  tg, gid, lb[g_i], lf[g_i], res_bug$padj[g_i], rep_flag[g_i]))
    }
  }

  # Orthogonal limma-voom & Wilcoxon AUC
  norm_cts <- counts(dds, normalized = TRUE)
  design_m <- model.matrix(~ condition, data = md)
  v <- limma::voom(cts_f, design_m, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design_m))
  voom_lfc <- setNames(rep(NA_real_, nrow(cts_f)), rownames(cts_f))
  voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, 2]

  i_case <- which(md$condition == "Basal_Tumor")
  i_ctrl <- which(md$condition == "Normal")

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
          symbol = unname(sym_map[gid]),
          lfc_buggy = lb[g],
          lfc_fixed = lf[g],
          lfc_unshrunk = lu[g],
          delta = dl[g],
          abs_delta = abs(dl[g]),
          padj = res_bug$padj[g],
          baseMean = res_bug$baseMean[g],
          voom_lfc = vv,
          wilcox_auc = auc
        )
      }
    }
  }
  cat(sprintf("[%s] voom_fixed=%d/%d | wilcox_fixed=%d/%d\n", label, vf, vt, wf, wt))
  if (length(top_flips) > 0) {
    for (f in top_flips[seq_len(min(10, length(top_flips)))]) {
      cat(sprintf("  %s (%s): buggy=%.4f -> fixed=%.4f (uns=%.4f, padj=%.3e, voom=%.4f, AUC=%.3f)\n",
                  f$gene, f$symbol, f$lfc_buggy, f$lfc_fixed, f$lfc_unshrunk, f$padj, f$voom_lfc, f$wilcox_auc))
    }
  }

  list(
    label = label,
    sample_sizes = list(Basal_Tumor = length(idx_basal), Normal = length(norm_idx)),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(d_ge1_sig)),
    max_abs_delta_sig = max_d_sig,
    voom_fixed = vf,
    voom_total = vt,
    wilcox_fixed = wf,
    wilcox_total = wt,
    fig2b_target_check = target_check,
    top_sig_flips = top_flips
  )
}

# Primary: Basal tumors vs Basal-matched solid normals (matches paper's n=18 normal breast tissue!),
# plus full sensitivity against all TCGA-BRCA solid tissue normals!
res_matched <- if (length(idx_basal_matched_norm) >= 7) {
  run_brca(idx_basal_matched_norm, "tcga_brca_basal_vs_matched_normal")
} else {
  NULL
}
res_allnorm <- run_brca(idx_normal, "tcga_brca_basal_vs_all_solid_normal")

out <- list(
  pmcid = "PMC8996906",
  primary_contrast = if (!is.null(res_matched)) res_matched$label else res_allnorm$label,
  design = "~ condition",
  shrinkage_type = "apeglm",
  basal_vs_matched_normal = res_matched,
  basal_vs_all_normal = res_allnorm
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
