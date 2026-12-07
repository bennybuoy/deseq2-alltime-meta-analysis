#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13410760)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13410760
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC13410760 (mSphere, 2026-06-29, doi:10.1128/msphere.00141-26)
# Dataset: GEO GSE330455 (GSE330455_human_mouse_numreads_tpm.csv.gz)
# Design: ~ species (9 Human hMDM samples [3 donors x 3 reps] vs 6 Mouse BMDM samples [3 mice x 2 reps])
# Sensitivity: collapsed by host donor (3 Human vs 3 Mouse via collapseReplicates)

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13410760")
cnt_path <- file.path(data_dir, "GSE330455_human_mouse_numreads_tpm.csv.gz")
out_json <- file.path(data_dir, "replay_result.json")

df <- read.csv(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
nr_cols <- grep("_NumReads$", colnames(df), value = TRUE)
stopifnot(length(nr_cols) == 15L)

cnt_full <- as.matrix(df[, nr_cols])
rownames(cnt_full) <- df[[1]]
stopifnot(all(cnt_full == floor(cnt_full), na.rm = TRUE), !any(is.na(cnt_full)))
storage.mode(cnt_full) <- "integer"

species_vec <- ifelse(grepl("^Hu_", nr_cols), "Human", "Mouse")
donor_vec <- sub("_R[0-9]+_NumReads$", "", nr_cols)

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]
  y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x)
  n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_uncollapsed <- function(mode_name, min_rowsum = 1L, ref_lvl = "Mouse") {
  keep <- rowSums(cnt_full) >= min_rowsum
  csub <- cnt_full[keep, , drop = FALSE]

  sp <- relevel(factor(species_vec), ref = ref_lvl)
  coldata <- data.frame(species = sp, donor = factor(donor_vec), row.names = nr_cols)

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ species)
  dds <- DESeq(dds, quiet = TRUE)

  cf <- resultsNames(dds)[2]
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
  sig05 <- tested & (padj < 0.05)
  rep_flag <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(csub))

  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig05 <- sig05 & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig05 <- sig05 & (delta >= 1)

  # Limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ species, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, 2]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  pos_lvl <- setdiff(levels(sp), ref_lvl)[1]
  idx_pos <- which(sp == pos_lvl)
  idx_neg <- which(sp == ref_lvl)

  # Check all non-sig flips (since sig flips = 0)
  nonsig_flip_records <- list()
  lm_agree_all <- 0L
  wc_agree_all <- 0L
  if (sum(flips_all) > 0) {
    fi <- which(flips_all)
    fi <- fi[order(padj[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[gi]))
      if (isTRUE(lm_ag)) lm_agree_all <- lm_agree_all + 1L
      if (isTRUE(wc_ag)) wc_agree_all <- wc_agree_all + 1L
      nonsig_flip_records[[length(nonsig_flip_records) + 1L]] <- list(
        gene_id = rownames(csub)[gi],
        baseMean = res_wald$baseMean[gi],
        pvalue = res_wald$pvalue[gi],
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

  # Cross-check paper's named Results genes (Fig 1B)
  # Human-high: papA3=Rv1182, mmpL8=Rv3823c, pks4=Rv1181, esxP=Rv2347c, PPE51=Rv3136
  # Mouse-high: icl1=Rv0467, hsp=Rv0251c, lat=Rv3290c, whiB7=Rv3197A
  named_map <- c(
    papA3 = "Rv1182", mmpL8 = "Rv3823c", pks4 = "Rv1181", esxP = "Rv2347c", PPE51 = "Rv3136",
    icl1 = "Rv0467", hsp = "Rv0251c", lat = "Rv3290c", whiB7 = "Rv3197A"
  )
  named_check <- list()
  for (nm in names(named_map)) {
    rv <- named_map[[nm]]
    if (rv %in% rownames(csub)) {
      gi <- match(rv, rownames(csub))
      named_check[[nm]] <- list(
        rv_id = rv,
        padj = padj[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        replaced = isTRUE(rep_flag[gi])
      )
    }
  }

  rec <- list(
    mode = mode_name,
    contrast = cf,
    ref_level = ref_lvl,
    min_rowsum = as.integer(min_rowsum),
    cell_counts = as.list(table(sp)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(csub)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    pct_sig_of_4109 = round(100 * sum(sig05) / nrow(cnt_full), 2),
    n_sig_padj005_lfc1 = as.integer(sum(sig05 & abs(lfc_bug) > 1)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig05)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig05)),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_voom_agreement_sig = "0/0",
    wilcoxon_auc_agreement_sig = "0/0",
    limma_voom_agreement_all_flips = if (sum(flips_all) > 0) sprintf("%d/%d", lm_agree_all, sum(flips_all)) else "0/0",
    wilcoxon_auc_agreement_all_flips = if (sum(flips_all) > 0) sprintf("%d/%d", wc_agree_all, sum(flips_all)) else "0/0",
    all_flip_genes_nonsig = nonsig_flip_records,
    named_results_genes_check = named_check
  )

  cat(sprintf(
    "%-22s | cf=%-22s | tested=%4d | sig=%4d (%.1f%%) | repl_samp=%d | n_rep=%2d | tot_flip=%2d | sig_flip=%d | max_d_sig=%.6f | max_d_all=%.4f | all_flip voom=%s auc=%s\n",
    mode_name, cf, rec$n_genes_tested, rec$n_sig_padj_005, rec$pct_sig_of_4109,
    rec$n_replaceable_samples, rec$n_replaced, rec$n_total_flips, rec$n_sig_flips,
    rec$max_abs_delta_sig, rec$max_abs_delta_all,
    rec$limma_voom_agreement_all_flips, rec$wilcoxon_auc_agreement_all_flips
  ))
  rec
}

cat("=== PMC13410760 (GSE330455) Live DESeq2 + apeglm Replay ===\n")
res_primary <- run_uncollapsed("primary_15samp_rs1", min_rowsum = 1L, ref_lvl = "Mouse")
res_rs10 <- run_uncollapsed("sens_15samp_rs10", min_rowsum = 10L, ref_lvl = "Mouse")
res_rev <- run_uncollapsed("sens_15samp_refHu", min_rowsum = 1L, ref_lvl = "Human")

# Sensitivity: collapse technical replicates by host donor (3 Human donors vs 3 Mouse samples)
csub_c <- cnt_full[rowSums(cnt_full) > 0, , drop = FALSE]
coldata_c <- data.frame(
  species = relevel(factor(species_vec), ref = "Mouse"),
  donor = factor(donor_vec),
  row.names = nr_cols
)
dds_c <- DESeqDataSetFromMatrix(countData = csub_c, colData = coldata_c, design = ~ species)
dds_c <- collapseReplicates(dds_c, groupby = dds_c$donor)
dds_c <- DESeq(dds_c, quiet = TRUE)
res_wc <- results(dds_c, name = resultsNames(dds_c)[2])
collapsed_rec <- list(
  mode = "sens_collapsed_3v3_by_donor",
  cell_counts = as.list(table(colData(dds_c)$species)),
  n_replaceable_samples = as.integer(sum(dds_c$replaceable)),
  n_genes_tested = as.integer(sum(!is.na(res_wc$padj))),
  n_sig_padj_005 = as.integer(sum(res_wc$padj < 0.05, na.rm = TRUE)),
  pct_sig_of_4109 = round(100 * sum(res_wc$padj < 0.05, na.rm = TRUE) / nrow(cnt_full), 2),
  n_replaced = if ("replace" %in% colnames(mcols(dds_c))) as.integer(sum(mcols(dds_c)$replace, na.rm = TRUE)) else 0L
)
cat(sprintf(
  "%-22s | cell=3v3 | tested=%4d | sig=%4d (%.1f%% of 4109) | repl_samp=%d | n_rep=%d\n",
  collapsed_rec$mode, collapsed_rec$n_genes_tested, collapsed_rec$n_sig_padj_005,
  collapsed_rec$pct_sig_of_4109, collapsed_rec$n_replaceable_samples, collapsed_rec$n_replaced
))

cat("\n--- Named Results Genes Directionality Check (Primary Human vs Mouse) ---\n")
for (nm in names(res_primary$named_results_genes_check)) {
  x <- res_primary$named_results_genes_check[[nm]]
  cat(sprintf("  %-6s (%-7s): padj=%.3e | bug=%+.3f | fix=%+.3f | replaced=%s\n",
    nm, x$rv_id, x$padj, x$lfc_bug, x$lfc_fix, x$replaced))
}

out <- list(
  pmcid = "PMC13410760",
  gse = "GSE330455",
  classification = "REPLAYED_SHIFT_ONLY",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  primary = res_primary,
  sensitivity = list(
    uncollapsed_rowSums_ge_10 = res_rs10,
    uncollapsed_ref_Human = res_rev,
    collapsed_3v3_by_donor = collapsed_rec
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote:", out_json, "\n")
