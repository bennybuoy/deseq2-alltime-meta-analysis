#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12632850)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12632850
# ---------------------------------------------------------------------------
# Standalone DESeq2 apeglm Cook's-replacement replay for PMC12632850
# Olmstead et al. (2025 bioRxiv) / Bloodgood-Lab/Olmstead-2025-preprint
# Data: GEO GSE335423 (GSE335423_seurat_final.rds -> 20-subclass exact pseudobulk counts)
# Exact author pipeline: 03-scripts/R/02_dge_pseudobulk_deseq2.R
# Stage 1: Exact DESeq() across all 20 subclasses (identifies every Cook-replaced gene and
#          every contrast with any replaced significant gene).
# Stage 2: Full buggy vs fixed lfcShrink(type="apeglm") + limma-voom + Wilcoxon AUC on every
#          contrast with n_replaced_sig05 > 0 (plus all 4 contrasts of flagship 016 CA1-ProS Glut).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12632850")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC12632850_results.json")

pb_list <- readRDS(file.path(data_dir, "pseudobulk_20_subclasses.rds"))
cat(sprintf("Loaded %d subclasses from pseudobulk_20_subclasses.rds\n", length(pb_list)))
flush.console()

lfc_thresh <- 0.585 # Exact threshold from 02_dge_pseudobulk_deseq2.R (1.5-fold)

calc_auc <- function(norm_mat, idx1, idx0) {
  n1 <- length(idx1)
  n0 <- length(idx0)
  sub <- norm_mat[, c(idx1, idx0), drop = FALSE]
  apply(sub, 1, function(x) {
    r <- rank(x)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

classify_deg <- function(lfc, padj, thr = lfc_thresh) {
  ifelse(!is.na(padj) & !is.na(lfc) & padj < 0.05 & lfc > thr, "upregulated",
         ifelse(!is.na(padj) & !is.na(lfc) & padj < 0.05 & lfc < -thr, "downregulated", "no_change"))
}

inventory <- list()
replayed_contrasts <- list()
inv_i <- 0L
rep_i <- 0L

for (sc in names(pb_list)) {
  pb <- pb_list[[sc]]
  cts <- pb$counts
  cd <- pb$colData
  cd$activity_condition <- relevel(factor(cd$activity_condition), ref = "SE")
  cell_counts <- pb$cell_counts_by_cond

  valid_conds <- names(cell_counts)[unlist(cell_counts) >= 30]
  if (!("SE" %in% valid_conds)) next
  test_groups <- intersect(c("EE30m", "EE6h", "KA30m", "KA6h"), valid_conds)
  if (length(test_groups) == 0) next

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = ~ activity_condition)
  dds <- suppressMessages(DESeq(dds))
  has_rep <- "replaceCounts" %in% assayNames(dds)
  replaced_flag <- if (has_rep) {
    rowSums(counts(dds, normalized = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }
  n_rep_sc <- sum(replaced_flag)
  idx_se <- which(cd$activity_condition == "SE")

  # Check which contrasts have replaced sig genes
  need_shrink_groups <- character(0)
  for (g1 in test_groups) {
    coef_name <- paste0("activity_condition_", g1, "_vs_SE")
    if (!(coef_name %in% resultsNames(dds))) next
    res_raw <- results(dds, name = coef_name)
    idx_g1 <- which(cd$activity_condition == g1)
    rep_pair <- if (has_rep) {
      rowSums(counts(dds, normalized = FALSE)[, c(idx_g1, idx_se), drop = FALSE] !=
              counts(dds, replaced = TRUE)[, c(idx_g1, idx_se), drop = FALSE]) > 0
    } else {
      rep(FALSE, nrow(dds))
    }
    sig_mask <- !is.na(res_raw$padj) & res_raw$padj < 0.05
    n_rep_sig <- sum(sig_mask & replaced_flag)
    n_rep_pair_sig <- sum(sig_mask & rep_pair)
    inv_i <- inv_i + 1L
    inventory[[inv_i]] <- list(
      subclass = sc,
      contrast = paste0(g1, "_vs_SE"),
      n_cells = pb$n_cells,
      n_num = length(idx_g1),
      n_den = length(idx_se),
      n_genes_tested = sum(!is.na(res_raw$padj)),
      n_sig_padj05 = sum(sig_mask),
      n_replaced = n_rep_sc,
      n_replaced_in_pair = sum(rep_pair),
      n_replaced_sig05 = n_rep_sig,
      n_replaced_in_pair_sig05 = n_rep_pair_sig
    )
    cat(sprintf("[SCAN] %-24s | %-5s vs SE (n=%2d vs %2d): tested=%5d sig=%5d repl=%3d(pair=%3d) repl_sig=%2d(pair=%2d)\n",
                sc, g1, length(idx_g1), length(idx_se), sum(!is.na(res_raw$padj)),
                sum(sig_mask), n_rep_sc, sum(rep_pair), n_rep_sig, n_rep_pair_sig))
    flush.console()
    if (n_rep_sig > 0 || sc == "016 CA1-ProS Glut") {
      need_shrink_groups <- c(need_shrink_groups, g1)
    }
  }

  if (length(need_shrink_groups) == 0) next

  # Full buggy vs fixed apeglm + limma-voom + Wilcoxon AUC for every contrast with replaced sig genes (or flagship CA1)
  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  dge <- DGEList(counts = cts)
  dge <- calcNormFactors(dge)
  mm <- model.matrix(~ activity_condition, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  norm_cts <- counts(dds, normalized = TRUE)

  for (g1 in need_shrink_groups) {
    coef_name <- paste0("activity_condition_", g1, "_vs_SE")
    res_raw <- results(dds, name = coef_name)
    res_bug <- suppressMessages(lfcShrink(dds = dds, res = res_raw, coef = coef_name, type = "apeglm"))
    res_fix <- suppressMessages(lfcShrink(dds = dds_rep, res = res_raw, coef = coef_name, type = "apeglm"))

    idx_g1 <- which(cd$activity_condition == g1)
    replaced_in_pair <- if (has_rep) {
      rowSums(counts(dds, normalized = FALSE)[, c(idx_g1, idx_se), drop = FALSE] !=
              counts(dds, replaced = TRUE)[, c(idx_g1, idx_se), drop = FALSE]) > 0
    } else {
      rep(FALSE, nrow(dds))
    }

    lfc_bug <- res_bug$log2FoldChange
    lfc_fix <- res_fix$log2FoldChange
    padj <- res_raw$padj
    stat <- res_raw$stat
    valid <- !is.na(lfc_bug) & !is.na(lfc_fix) & !is.na(padj)
    sig <- valid & (padj < 0.05)

    sign_flip_all <- valid & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
    sign_flip_sig <- sig & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
    abs_delta <- abs(lfc_bug - lfc_fix)
    sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
    max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0
    max_abs_delta_all <- if (any(valid)) max(abs_delta[valid], na.rm = TRUE) else 0

    cls_bug <- classify_deg(lfc_bug, padj)
    cls_fix <- classify_deg(lfc_fix, padj)
    n_deg_bug <- sum(cls_bug != "no_change")
    n_deg_fix <- sum(cls_fix != "no_change")
    n_deg_gained <- sum(cls_bug == "no_change" & cls_fix != "no_change")
    n_deg_lost <- sum(cls_bug != "no_change" & cls_fix == "no_change")
    n_deg_flipped_class <- sum((cls_bug == "upregulated" & cls_fix == "downregulated") |
                               (cls_bug == "downregulated" & cls_fix == "upregulated"))

    v_coef <- paste0("activity_condition", g1)
    voom_lfc <- fit$coefficients[, v_coef]

    n_sig_flips_val <- sum(sign_flip_sig)
    voom_agree_n <- 0L
    auc_agree_n <- 0L
    if (n_sig_flips_val > 0) {
      sf_idx <- which(sign_flip_sig)
      auc_sf <- calc_auc(norm_cts[sf_idx, , drop = FALSE], idx_g1, idx_se)
      voom_agree_n <- sum(sign(voom_lfc[sf_idx]) == sign(lfc_fix[sf_idx]))
      auc_agree_n <- sum((auc_sf > 0.5 & lfc_fix[sf_idx] > 0) | (auc_sf < 0.5 & lfc_fix[sf_idx] < 0))
    }

    interest_idx <- which(sign_flip_sig | sig_delta_ge_1 | (sig & replaced_flag))
    top_genes <- list()
    if (length(interest_idx) > 0) {
      ord <- interest_idx[order(-as.numeric(sign_flip_sig[interest_idx]), -abs_delta[interest_idx])]
      ord <- head(ord, 30)
      auc_ord <- calc_auc(norm_cts[ord, , drop = FALSE], idx_g1, idx_se)
      for (k in seq_along(ord)) {
        i <- ord[k]
        top_genes[[k]] <- list(
          gene = rownames(res_bug)[i],
          baseMean = res_raw$baseMean[i],
          stat = stat[i],
          padj = padj[i],
          lfc_unshrunk = res_raw$log2FoldChange[i],
          lfc_buggy = lfc_bug[i],
          lfc_fixed = lfc_fix[i],
          abs_delta = abs_delta[i],
          sign_flip = sign_flip_all[i],
          replaced_any = replaced_flag[i],
          replaced_in_pair = replaced_in_pair[i],
          voom_lfc = unname(voom_lfc[i]),
          wilcoxon_auc = unname(auc_ord[k]),
          deg_class_buggy = cls_bug[i],
          deg_class_fixed = cls_fix[i]
        )
      }
    }

    cat(sprintf("[REPLAY] %-22s | %-5s vs SE: flips_all=%3d flips_sig=%2d sig_d>=1=%3d max_d_sig=%.4f | DEGs %d->%d (gain=%d lost=%d flip=%d) | voom=%d/%d auc=%d/%d\n",
                sc, g1, sum(sign_flip_all), n_sig_flips_val, sum(sig_delta_ge_1), max_abs_delta_sig,
                n_deg_bug, n_deg_fix, n_deg_gained, n_deg_lost, n_deg_flipped_class,
                voom_agree_n, n_sig_flips_val, auc_agree_n, n_sig_flips_val))
    flush.console()

    rep_i <- rep_i + 1L
    replayed_contrasts[[rep_i]] <- list(
      subclass = sc,
      contrast = paste0(g1, "_vs_SE"),
      n_cells_subclass = pb$n_cells,
      n_samples_total = ncol(cts),
      n_num = length(idx_g1),
      n_den = length(idx_se),
      n_genes_input = nrow(cts),
      n_genes_tested = sum(valid),
      n_sig_padj05 = sum(sig),
      n_replaced = n_rep_sc,
      n_replaced_in_pair = sum(replaced_in_pair),
      n_total_flips = sum(sign_flip_all),
      n_sig_flips = n_sig_flips_val,
      n_sig_delta_ge_1 = sum(sig_delta_ge_1),
      max_abs_delta_sig = max_abs_delta_sig,
      max_abs_delta_all = max_abs_delta_all,
      n_deg_buggy = n_deg_bug,
      n_deg_fixed = n_deg_fix,
      n_deg_gained = n_deg_gained,
      n_deg_lost = n_deg_lost,
      n_deg_flipped_class = n_deg_flipped_class,
      voom_agree_n = voom_agree_n,
      auc_agree_n = auc_agree_n,
      top_genes = top_genes
    )
  }
}

tot_sig_flips <- if (length(replayed_contrasts) > 0) sum(sapply(replayed_contrasts, `[[`, "n_sig_flips")) else 0L
tot_voom <- if (length(replayed_contrasts) > 0) sum(sapply(replayed_contrasts, `[[`, "voom_agree_n")) else 0L
tot_auc <- if (length(replayed_contrasts) > 0) sum(sapply(replayed_contrasts, `[[`, "auc_agree_n")) else 0L
tot_sig_d1 <- if (length(replayed_contrasts) > 0) sum(sapply(replayed_contrasts, `[[`, "n_sig_delta_ge_1")) else 0L
max_d_sig_overall <- if (length(replayed_contrasts) > 0) max(sapply(replayed_contrasts, `[[`, "max_abs_delta_sig")) else 0

cat(sprintf("\n=== POOLED PMC12632850 SUMMARY (scanned %d contrasts across 20 subclasses; replayed %d with repl_sig>0 or CA1) ===\n",
            length(inventory), length(replayed_contrasts)))
cat(sprintf("Total sig05 flips: %d (voom agree: %d/%d, AUC agree: %d/%d), Total sig |delta|>=1: %d, Max |delta|_sig: %.4f\n",
            tot_sig_flips, tot_voom, tot_sig_flips, tot_auc, tot_sig_flips, tot_sig_d1, max_d_sig_overall))

out <- list(
  pmcid = "PMC12632850",
  geo_accession = "GSE335423",
  n_contrasts_scanned = length(inventory),
  n_contrasts_replayed = length(replayed_contrasts),
  pooled_sig_flips = tot_sig_flips,
  pooled_voom_agree = tot_voom,
  pooled_auc_agree = tot_auc,
  pooled_sig_delta_ge_1 = tot_sig_d1,
  max_abs_delta_sig = max_d_sig_overall,
  inventory = inventory,
  replayed_contrasts = replayed_contrasts
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved results to", out_json, "\n")
