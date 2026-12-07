#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13378363)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13378363
# ---------------------------------------------------------------------------
# Replay script for PMC13378363 (iScience 2026, DOI: 10.1016/j.isci.2026.116544)
# Dataset: GSE303444 (30 SOTON dMMR CRC tumors, 60,708 genes) + VDJServer SOTON_iSci_11311R1 (30 tumor TRB repertoires)
# Paper method:
#   - Stratified 30 dMMR CRC tumors into "high" and "low" TRB-CDR3 Gini index groups using Hartemink discretization.
#   - DESeq2 (v1.44.0) with FDR <= 0.05; log-fold changes modeled using apeglm.
#   - Published benchmark ([p47]): 378 DEGs at 5% FDR (196 positively correlated incl. CD274, ICAM1, IL23A, LAG3,
#     LILRB4, CCL3, CCL4, IRF1, JAK2, STAT1; 182 negatively correlated incl. CKMT2, CYP2B6, MT-ATP6/8, MT-CO1-3,
#     MT-CYB, MT-ND1-3, PDK4).
# Stage 1: Fast DESeq2 Wald sweep across k_low = 8..22 to locate exact split matching 378 DEGs (196 up, 182 down).
# Stage 2: Full buggy vs fixed lfcShrink(type="apeglm") + limma-voom + Wilcoxon AUC verification on best-match split,
#          median split (15 vs 15), and natural Gini-gap split (13 vs 17).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13378363")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC13378363", "replay_PMC13378363.json")

gini_df <- fread(file.path(data_dir, "soton_trb_gini.tsv"), sep = "\t", data.table = FALSE)
cnt_dt <- fread(file.path(data_dir, "GSE303444_rawcounts_matrix.txt.gz"), sep = "\t", data.table = FALSE)

gene_ids <- cnt_dt[[1]]
cnt_mat <- as.matrix(cnt_dt[, -1, drop = FALSE])
colnames(cnt_mat) <- trimws(colnames(cnt_mat))
storage.mode(cnt_mat) <- "integer"
rownames(cnt_mat) <- gene_ids

gini_df <- gini_df[order(gini_df$gini_prod_aa), ]
m_idx <- match(gini_df$geo_col, colnames(cnt_mat))
if (any(is.na(m_idx))) {
  stop("Unmatched tumor IDs: ", paste(gini_df$geo_col[is.na(m_idx)], collapse = ", "))
}
cnt_mat <- cnt_mat[, m_idx, drop = FALSE]
cat(sprintf("Matched %d genes x %d tumors (Gini range: %.4f - %.4f)\n",
            nrow(cnt_mat), ncol(cnt_mat), min(gini_df$gini_prod_aa), max(gini_df$gini_prod_aa)))

keep_genes <- rowSums(cnt_mat) >= 10L
cnt_f <- cnt_mat[keep_genes, , drop = FALSE]
cat(sprintf("Filtered genes (rowSums >= 10): %d\n", nrow(cnt_f)))

ens_nover <- sub("\\.[0-9]+$", "", rownames(cnt_f))
markers_up <- c(
  CD274 = "ENSG00000120217", ICAM1 = "ENSG00000090339", IL23A = "ENSG00000110944",
  LAG3 = "ENSG00000089692", LILRB4 = "ENSG00000186818", CCL3 = "ENSG00000277632",
  CCL4 = "ENSG00000275302", IRF1 = "ENSG00000125347", JAK2 = "ENSG00000096968",
  STAT1 = "ENSG00000115415"
)
markers_dn <- c(
  CKMT2 = "ENSG00000131730", CYP2B6 = "ENSG00000197408", PDK4 = "ENSG00000004799",
  MT_ATP6 = "ENSG00000198899", MT_CO1 = "ENSG00000198804", MT_CYB = "ENSG00000198727",
  MT_ND1 = "ENSG00000198888", MT_ND2 = "ENSG00000198763", MT_ND3 = "ENSG00000198840"
)

run_wald_scan <- function(k_low) {
  n_tot <- nrow(gini_df)
  grp <- factor(c(rep("Low", k_low), rep("High", n_tot - k_low)), levels = c("Low", "High"))
  cd <- data.frame(row.names = gini_df$geo_col, gini_group = grp)
  dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cnt_f, cd, design = ~ gini_group)))
  res_wald <- results(dds, name = "gini_group_High_vs_Low")
  sig <- !is.na(res_wald$padj) & res_wald$padj <= 0.05
  n_up <- sum(sig & res_wald$log2FoldChange > 0)
  n_dn <- sum(sig & res_wald$log2FoldChange < 0)
  rep_flag <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))
  up_hits <- sum(sapply(markers_up, function(eid) { ii <- which(ens_nover == eid); length(ii) > 0 && any(sig[ii] & res_wald$log2FoldChange[ii] > 0) }))
  dn_hits <- sum(sapply(markers_dn, function(eid) { ii <- which(ens_nover == eid); length(ii) > 0 && any(sig[ii] & res_wald$log2FoldChange[ii] < 0) }))
  cat(sprintf("  Scan k_low=%2d (Low=%2d High=%2d cut=%.4f): DEG=%4d (up=%3d dn=%3d) markers=%d/10+%d/9 replaced=%4d\n",
              k_low, k_low, n_tot - k_low, mean(gini_df$gini_prod_aa[c(k_low, k_low + 1)]),
              sum(sig), n_up, n_dn, up_hits, dn_hits, sum(rep_flag)))
  list(
    k_low = as.integer(k_low),
    n_low = as.integer(k_low),
    n_high = as.integer(n_tot - k_low),
    gini_cutpoint = as.numeric(mean(gini_df$gini_prod_aa[c(k_low, k_low + 1)])),
    n_genes_tested = as.integer(sum(!is.na(res_wald$padj))),
    n_replaced = as.integer(sum(rep_flag)),
    n_deg_fdr05 = as.integer(sum(sig)),
    n_deg_up = as.integer(n_up),
    n_deg_down = as.integer(n_dn),
    published_markers_up_hit = as.integer(up_hits),
    published_markers_dn_hit = as.integer(dn_hits)
  )
}

run_full_replay <- function(k_low) {
  n_tot <- nrow(gini_df)
  grp <- factor(c(rep("Low", k_low), rep("High", n_tot - k_low)), levels = c("Low", "High"))
  cd <- data.frame(row.names = gini_df$geo_col, gini_group = grp)
  dds <- suppressMessages(DESeq(DESeqDataSetFromMatrix(cnt_f, cd, design = ~ gini_group)))
  coef_name <- "gini_group_High_vs_Low"
  res_wald <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm"))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm"))

  rep_flag <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))
  bug_lfc <- res_bug$log2FoldChange
  fix_lfc <- res_fix$log2FoldChange
  wald_lfc <- res_wald$log2FoldChange
  padj <- res_wald$padj

  valid <- !is.na(bug_lfc) & !is.na(fix_lfc)
  sig <- !is.na(padj) & padj < 0.05
  flips <- valid & (sign(bug_lfc) != sign(fix_lfc)) & (bug_lfc != 0) & (fix_lfc != 0)
  sig_flips <- flips & sig
  delta <- abs(bug_lfc - fix_lfc)
  sig_delta_ge1 <- sig & valid & (delta >= 1.0)
  max_abs_delta_sig <- if (any(sig & valid)) max(delta[sig & valid], na.rm = TRUE) else 0.0

  up_hits <- sum(sapply(markers_up, function(eid) { ii <- which(ens_nover == eid); length(ii) > 0 && any(sig[ii] & wald_lfc[ii] > 0) }))
  dn_hits <- sum(sapply(markers_dn, function(eid) { ii <- which(ens_nover == eid); length(ii) > 0 && any(sig[ii] & wald_lfc[ii] < 0) }))

  cat(sprintf("\n=== FULL REPLAY k_low=%2d (Low=%2d High=%2d cut=%.4f) ===\n",
              k_low, k_low, n_tot - k_low, mean(gini_df$gini_prod_aa[c(k_low, k_low + 1)])))
  cat(sprintf("  tested=%d replaced=%d DEG=%d (up=%d dn=%d) markers=%d/10+%d/9\n",
              sum(!is.na(padj)), sum(rep_flag), sum(sig), sum(sig & wald_lfc > 0), sum(sig & wald_lfc < 0), up_hits, dn_hits))
  cat(sprintf("  total_flips=%d sig_flips(padj<0.05)=%d sig_delta>=1=%d max_abs_delta_sig=%.4f\n",
              sum(flips), sum(sig_flips), sum(sig_delta_ge1), max_abs_delta_sig))

  flip_details <- list()
  limma_agree <- NA_integer_
  wilcox_agree <- NA_integer_
  if (sum(sig_flips) > 0) {
    design_mat <- model.matrix(~ gini_group, data = as.data.frame(colData(dds)))
    dge <- calcNormFactors(DGEList(counts = cnt_f))
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
    norm_cnt <- counts(dds, normalized = TRUE)
    idx_high <- which(cd$gini_group == "High")
    idx_low <- which(cd$gini_group == "Low")
    l_ag <- 0L
    w_ag <- 0L
    for (gi in which(sig_flips)) {
      g <- rownames(dds)[gi]
      lv_lfc <- tt[g, "logFC"]
      x_h <- as.numeric(norm_cnt[g, idx_high])
      x_l <- as.numeric(norm_cnt[g, idx_low])
      rk <- rank(c(x_h, x_l))
      auc <- (sum(rk[seq_along(x_h)]) - length(x_h) * (length(x_h) + 1) / 2) / (length(x_h) * length(x_l))
      lv_ok <- sign(lv_lfc) == sign(fix_lfc[gi])
      wc_ok <- ((auc > 0.5 && fix_lfc[gi] > 0) || (auc < 0.5 && fix_lfc[gi] < 0))
      if (isTRUE(lv_ok)) l_ag <- l_ag + 1L
      if (isTRUE(wc_ok)) w_ag <- w_ag + 1L
      flip_details[[length(flip_details) + 1L]] <- list(
        gene = g,
        baseMean = as.numeric(res_wald$baseMean[gi]),
        wald_lfc = as.numeric(wald_lfc[gi]),
        buggy_apeglm_lfc = as.numeric(bug_lfc[gi]),
        fixed_apeglm_lfc = as.numeric(fix_lfc[gi]),
        abs_delta = as.numeric(delta[gi]),
        padj = as.numeric(padj[gi]),
        replaced = isTRUE(rep_flag[gi]),
        limma_voom_lfc = as.numeric(lv_lfc),
        limma_agrees_fixed = isTRUE(lv_ok),
        wilcox_auc = as.numeric(auc),
        wilcox_agrees_fixed = isTRUE(wc_ok),
        raw_max_high = max(cnt_f[gi, idx_high]),
        raw_med_high = median(cnt_f[gi, idx_high]),
        raw_max_low = max(cnt_f[gi, idx_low]),
        raw_med_low = median(cnt_f[gi, idx_low])
      )
    }
    limma_agree <- l_ag
    wilcox_agree <- w_ag
    cat(sprintf("  Verification (%d sig flips): limma-voom agrees fixed=%d/%d, Wilcoxon AUC agrees fixed=%d/%d\n",
                sum(sig_flips), l_ag, sum(sig_flips), w_ag, sum(sig_flips)))
  }

  list(
    k_low = as.integer(k_low),
    n_low = as.integer(k_low),
    n_high = as.integer(n_tot - k_low),
    gini_cutpoint = as.numeric(mean(gini_df$gini_prod_aa[c(k_low, k_low + 1)])),
    n_genes_tested = as.integer(sum(!is.na(padj))),
    n_replaced = as.integer(sum(rep_flag)),
    n_deg_fdr05 = as.integer(sum(sig)),
    n_deg_up = as.integer(sum(sig & wald_lfc > 0)),
    n_deg_down = as.integer(sum(sig & wald_lfc < 0)),
    published_markers_up_hit = as.integer(up_hits),
    published_markers_dn_hit = as.integer(dn_hits),
    n_total_flips = as.integer(sum(flips)),
    n_sig_flips = as.integer(sum(sig_flips)),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge1)),
    max_abs_delta_sig = as.numeric(max_abs_delta_sig),
    limma_voom_agrees_fixed = limma_agree,
    wilcoxon_auc_agrees_fixed = wilcox_agree,
    sig_flip_details = flip_details
  )
}

cat("=== Stage 1: Fast Wald scan k_low = 8..22 ===\n")
scan_res <- list()
for (k in 8:22) {
  scan_res[[paste0("k", k)]] <- run_wald_scan(k)
}

scores <- sapply(scan_res, function(x) {
  abs(x$n_deg_fdr05 - 378) + abs(x$n_deg_up - 196) + abs(x$n_deg_down - 182) - 25 * (x$published_markers_up_hit + x$published_markers_dn_hit)
})
best_key <- names(which.min(scores))
best_k <- scan_res[[best_key]]$k_low
cat("\nBest benchmark-matching split:", best_key, "(k_low =", best_k, ")\n")

cat("\n=== Stage 2: Full buggy vs fixed apeglm replay on key splits ===\n")
full_ks <- unique(c(best_k, 15L, 13L))
full_res <- list()
for (k in full_ks) {
  full_res[[paste0("k", k)]] <- run_full_replay(k)
}

out <- list(
  pmcid = "PMC13378363",
  accession = "GSE303444",
  vdjserver_study_id = "SOTON_iSci_11311R1",
  shrinkage_type = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  r_version = R.version.string,
  published_benchmark = list(total_deg = 378, up = 196, down = 182),
  best_match_key = best_key,
  wald_scan = scan_res,
  full_replays = full_res
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nWrote results to:", out_json, "\n")
