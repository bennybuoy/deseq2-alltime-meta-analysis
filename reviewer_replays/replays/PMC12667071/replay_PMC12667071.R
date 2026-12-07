#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12667071)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12667071
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC12667071 (European Journal of Medical Research, 2025-12-01, doi:10.1186/s40001-025-03471-w)
# Dataset: GEO GSE226151 (GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz, 19,350 genes x 60 samples)
# Design: ~ group (primary 2-group S [n=20] vs HA [n=20]; plus 3-group HA [20] / PS [20] / S [20])

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv(
  "DESEQ2_DATA_DIR",
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12667071")
)
cnt_path <- file.path(data_dir, "GSE226151_SKELETAL_MUSCLE_READ_COUNT.txt.gz")
out_json <- file.path(data_dir, "replay_result.json")

df <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
genes <- make.unique(as.character(df[[1]]))
cnt_all <- as.matrix(df[, -1])
rownames(cnt_all) <- genes
stopifnot(all(cnt_all == floor(cnt_all), na.rm = TRUE), !any(is.na(cnt_all)))
storage.mode(cnt_all) <- "integer"

grp_all <- sub("_.*$", "", colnames(cnt_all))
stopifnot(all(grp_all %in% c("HA", "PS", "S")))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_contrast <- function(cnt_mat, grp_vec, ref_lvl, pos_lvl, label) {
  keep <- rowSums(cnt_mat) >= 10L
  csub <- cnt_mat[keep, , drop = FALSE]
  gfac <- relevel(factor(grp_vec), ref = ref_lvl)
  coldata <- data.frame(group = gfac, row.names = colnames(csub))

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  cf <- paste0("group_", pos_lvl, "_vs_", ref_lvl)
  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  lfc_wald <- res_wald$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj < 0.05)
  rep_flag <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(csub))
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)

  # Paper FC >= 1.6 threshold (|log2FC| >= log2(1.6) = 0.678072) & padj < 0.05
  fc16_thr <- log2(1.6)
  deg_fc16_bug <- sum(sig & abs(lfc_bug) >= fc16_thr)
  deg_fc16_fix <- sum(sig & abs(lfc_fix) >= fc16_thr)
  deg_fc16_disc <- sum((sig & abs(lfc_bug) >= fc16_thr) != (sig & abs(lfc_fix) >= fc16_thr))

  # Limma-voom
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ group, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_col <- paste0("group", pos_lvl)
  lm_lfc <- fit$coefficients[, lm_col]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(gfac == pos_lvl)
  idx_neg <- which(gfac == ref_lvl)

  flip_records <- list()
  lm_agree <- 0L; wc_agree <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[gi]))
      if (isTRUE(lm_ag)) lm_agree <- lm_agree + 1L
      if (isTRUE(wc_ag)) wc_agree <- wc_agree + 1L
      flip_records[[length(flip_records) + 1L]] <- list(
        gene = rownames(csub)[gi],
        baseMean = res_wald$baseMean[gi],
        padj = padj[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi]),
        limma_lfc = unname(lm_lfc[gi]),
        limma_agrees_fix = isTRUE(lm_ag),
        wilcox_auc = auc,
        wilcox_agrees_fix = isTRUE(wc_ag),
        direction_label = sprintf("bug=%.4f ❌ vs fix=%.4f ✅", lfc_bug[gi], lfc_fix[gi])
      )
    }
  }

  # Top shifted padj<0.05 genes
  top_shifts <- list()
  si <- which(sig & delta > 0.25)
  si <- si[order(-delta[si])]
  for (gi in head(si, 10)) {
    auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
    top_shifts[[length(top_shifts) + 1L]] <- list(
      gene = rownames(csub)[gi],
      padj = padj[gi],
      lfc_wald = lfc_wald[gi],
      lfc_bug = lfc_bug[gi],
      lfc_fix = lfc_fix[gi],
      abs_delta = delta[gi],
      replaced = isTRUE(rep_flag[gi]),
      limma_lfc = unname(lm_lfc[gi]),
      wilcox_auc = auc,
      sign_flip = isTRUE(lfc_bug[gi] * lfc_fix[gi] < 0)
    )
  }

  # Paper 5 key genes check
  key_genes <- c("COX6C", "ETFB", "TNFAIP3", "TNNT1", "UQCR10")
  key_info <- list()
  for (kg in key_genes) {
    if (kg %in% rownames(csub)) {
      gi <- match(kg, rownames(csub))
      key_info[[kg]] <- list(
        padj = padj[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi])
      )
    }
  }

  rec <- list(
    label = label,
    contrast = cf,
    cell_counts = as.list(table(gfac)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(csub)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_deg_fc16_bug = as.integer(deg_fc16_bug),
    n_deg_fc16_fix = as.integer(deg_fc16_fix),
    n_deg_fc16_discordant = as.integer(deg_fc16_disc),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_voom_agreement = if (sum(flips_sig) > 0) sprintf("%d/%d", lm_agree, sum(flips_sig)) else "0/0",
    wilcoxon_auc_agreement = if (sum(flips_sig) > 0) sprintf("%d/%d", wc_agree, sum(flips_sig)) else "0/0",
    sig_flip_genes = flip_records,
    top_shifted_sig_genes = top_shifts,
    key_genes_check = key_info
  )

  cat(sprintf(
    "%-20s | tested=%5d | sig=%4d | fc1.6=%3d->%3d (disc=%2d) | rep=%4d | tot_fl=%3d | sig_fl=%2d | d>=1=%2d | maxd_sig=%.4f | voom=%s | auc=%s\n",
    label, rec$n_genes_tested, rec$n_sig_padj_005, rec$n_deg_fc16_bug, rec$n_deg_fc16_fix,
    rec$n_deg_fc16_discordant, rec$n_replaced, rec$n_total_flips, rec$n_sig_flips,
    rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$limma_voom_agreement, rec$wilcoxon_auc_agreement
  ))
  rec
}

cat("=== PMC12667071 (GSE226151) Live DESeq2 + apeglm Replay ===\n")
idx_2g <- which(grp_all %in% c("HA", "S"))
res_2g <- run_contrast(cnt_all[, idx_2g], grp_all[idx_2g], "HA", "S", "primary_2grp_S_vs_HA")
res_3g_S_HA <- run_contrast(cnt_all, grp_all, "HA", "S", "3grp_S_vs_HA")
res_3g_PS_HA <- run_contrast(cnt_all, grp_all, "HA", "PS", "3grp_PS_vs_HA")
res_3g_S_PS <- run_contrast(cnt_all, grp_all, "PS", "S", "3grp_S_vs_PS")

all_res <- list(primary_2grp_S_vs_HA = res_2g, `3grp_S_vs_HA` = res_3g_S_HA, `3grp_PS_vs_HA` = res_3g_PS_HA, `3grp_S_vs_PS` = res_3g_S_PS)
tot_sig_flips <- sum(sapply(all_res, function(x) x$n_sig_flips))
tot_rep <- sum(sapply(all_res, function(x) x$n_replaced))
classification <- if (tot_rep == 0L) "REPLAYED_ZERO_REPLACED" else if (tot_sig_flips > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"

cat("\nClassification:", classification, "\n")
for (nm in names(all_res)) {
  if (length(all_res[[nm]]$sig_flip_genes) > 0) {
    cat("\n--- Sig flips in", nm, "---\n")
    for (g in head(all_res[[nm]]$sig_flip_genes, 10)) {
      cat(sprintf("  %-12s | padj=%.3e | %s | |Δ|=%.3f | voom=%+.3f (%s) | AUC=%.4f (%s)\n",
        g$gene, g$padj, g$direction_label, g$abs_delta, g$limma_lfc,
        ifelse(g$limma_agrees_fix, "agree", "disagree"), g$wilcox_auc,
        ifelse(g$wilcox_agrees_fix, "agree", "disagree")))
    }
  }
}

out <- list(
  pmcid = "PMC12667071",
  gse = "GSE226151",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = all_res
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
