#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11515559)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11515559
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11515559")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11515559", "replay_PMC11515559_out.json")

cat("=== PMC11515559 (Cancer & Metabolism 2024, Ustjanzew et al.) Replay ===\n")

# 1. Load UCSC Xena TARGET-NBL expected counts, probemap, clinical, MOESM2, MOESM3
cnt_raw <- read.delim(gzfile(file.path(data_dir, "TARGET_NBL_xena_expected_count.tsv.gz")),
                      check.names = FALSE, row.names = 1)
clin <- read.delim(file.path(data_dir, "TARGET_NBL_clinical_merged.tsv"), stringsAsFactors = FALSE)
pm <- read.delim(file.path(data_dir, "gencode.v23.annotation.gene.probemap"), stringsAsFactors = FALSE)
moesm2 <- read.delim(file.path(data_dir, "MOESM2_Graph_Edge_Attributes.tsv"), stringsAsFactors = FALSE)
moesm3 <- read.delim(file.path(data_dir, "MOESM3_TARGET_NB_GNB_DGE.tsv"), stringsAsFactors = FALSE)

# Map Ensembl -> HGNC Gene Symbol (excluding unannotated clone-based symbols to match org.Hs.eg.db ~23k universe)
ens <- sub("\\..*", "", rownames(cnt_raw))
pm$ens <- sub("\\..*", "", pm$id)
sym <- pm$gene[match(ens, pm$ens)]
is_hgnc <- !is.na(sym) & !grepl("^(RP[0-9]+-|AC[0-9]{6}|AL[0-9]{6}|AP[0-9]{6}|CT[A-Z]-|KB-|LA16c-|XXbac-|GS1-|LL22NC|CH17-|WI2-)", sym)
keep_sym <- is_hgnc & !duplicated(sym)
cnt_mat <- as.matrix(cnt_raw[keep_sym, , drop = FALSE])
rownames(cnt_mat) <- sym[keep_sym]

# Back-transform log2(expected_count + 1) -> integer counts (NB_GNB_pathanalysis.Rmd L71)
cnt_int <- round((2^cnt_mat) - 1)
cnt_int[cnt_int < 0] <- 0
storage.mode(cnt_int) <- "integer"

# Exact cohort filtering (Rmd L135-143: exclude 6 Unknown diag, 1 Unknown MYCN, 1 GNB/+MYCN -> n=154)
keep_s <- clin$sample[clin$Diagnostic.Category != "Unknown" &
                      clin$MYCN.status != "Unknown" &
                      !(clin$Diagnostic.Category == "GNB" & clin$MYCN.status == "+MYCN")]
cnt_nbl <- cnt_int[, keep_s, drop = FALSE]
cnt_nbl <- cnt_nbl[rowSums(cnt_nbl) >= 10, , drop = FALSE]
cat(sprintf("HGNC-filtered TARGET-NBL matrix: %d genes x %d samples (MOESM3 had 23,335 genes)\n",
            nrow(cnt_nbl), ncol(cnt_nbl)))

# 2. Exact author normalization & GSL RAS matrix (Rmd L152-155, functions.R L26-75)
dds0 <- DESeqDataSetFromMatrix(cnt_nbl, data.frame(row.names = keep_s, grp = factor(rep("A", length(keep_s)))), ~1)
dds0 <- estimateSizeFactors(dds0)
norm_counts <- log10(counts(dds0, normalized = TRUE) + 1)

moesm2_uniq <- moesm2[!duplicated(moesm2$KEGG.reaction), ]
ras <- matrix(0, nrow = nrow(moesm2_uniq), ncol = ncol(norm_counts),
              dimnames = list(moesm2_uniq$KEGG.reaction, colnames(norm_counts)))
for (i in seq_len(nrow(moesm2_uniq))) {
  gs <- trimws(unlist(strsplit(moesm2_uniq$GeneSymbol[i], ",")))
  gs <- intersect(unique(gs), rownames(norm_counts))
  if (length(gs) > 0) {
    ras[i, ] <- colSums(norm_counts[gs, , drop = FALSE], na.rm = TRUE)
  }
}

# Unsupervised Ward.D2 clustering on t(RAS) (k=4 -> exact n=19 FUT-high cluster 1!)
hc <- hclust(dist(t(ras)), method = "ward.D2")
cl4 <- cutree(hc, k = 4)
r06025 <- ras["R06025", ]
cl_means <- tapply(r06025, cl4, mean)
cl1_id <- as.integer(names(which.max(cl_means)))
mask_ward <- (cl4 == cl1_id)

# Sensitivity clustering: top 19 samples by R06025 (FUT3/4/5/6/9 reaction activity)
mask_top19 <- rep(FALSE, length(keep_s))
mask_top19[order(r06025, decreasing = TRUE)[1:19]] <- TRUE
cat(sprintf("Ward.D2 k=4 cluster 1: n=%d vs %d | Top19 R06025 overlap: %d/19\n",
            sum(mask_ward), sum(!mask_ward), sum(mask_ward & mask_top19)))

run_audit <- function(mask, label) {
  cat(sprintf("\n================ %s (n1=%d vs n0=%d) ================\n", label, sum(mask), sum(!mask)))
  coldata <- data.frame(
    row.names = keep_s,
    cluster = factor(ifelse(mask, "1", "0_2_3_4"), levels = c("0_2_3_4", "1"))
  )
  dds <- DESeqDataSetFromMatrix(countData = cnt_nbl, colData = coldata, design = ~ cluster)
  dds <- DESeq(dds, quiet = TRUE)
  res_raw <- results(dds, alpha = 0.05, name = "cluster_1_vs_0_2_3_4")

  # Buggy default lfcShrink (unreplaced counts ❌)
  res_buggy <- suppressWarnings(
    lfcShrink(dds, coef = "cluster_1_vs_0_2_3_4", type = "apeglm", res = res_raw, quiet = TRUE)
  )

  # Fixed lfcShrink (replaced counts ✅)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- suppressWarnings(
    lfcShrink(dds_rep, coef = "cluster_1_vs_0_2_3_4", type = "apeglm", res = res_raw, quiet = TRUE)
  )

  replaced <- mcols(dds)$replace
  replaced[is.na(replaced)] <- FALSE
  n_replaced <- sum(replaced)

  b_lfc <- res_buggy$log2FoldChange
  f_lfc <- res_fixed$log2FoldChange
  u_lfc <- res_raw$log2FoldChange
  w_stat <- res_raw$stat
  padj <- res_raw$padj
  delta <- b_lfc - f_lfc

  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj) & (padj < 0.05)

  # Genuine Cook's-replacement sign flips (exclude non-replaced numerical zero noise)
  flips_all <- valid & replaced & (abs(delta) > 1e-4) & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all
  flips_sig_both01 <- flips_sig & (abs(b_lfc) > 0.01) & (abs(f_lfc) > 0.01)
  sig_d1 <- sig05 & replaced & (abs(delta) >= 1)

  # limma-voom independent check
  mm <- model.matrix(~ cluster, data = coldata)
  v <- voom(cnt_nbl, design = mm, plot = FALSE)
  fit_v <- eBayes(lmFit(v, mm))
  voom_lfc <- fit_v$coefficients[, "cluster1"]

  # Wilcoxon AUC on DESeq2 normalized counts (unreplaced!)
  nc <- counts(dds, normalized = TRUE)
  idx1 <- which(mask)
  idx0 <- which(!mask)
  n1 <- length(idx1); n0 <- length(idx0)
  calc_auc <- function(g_idx) {
    x <- nc[g_idx, idx1]; y <- nc[g_idx, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  flip_idx <- which(flips_sig)
  voom_agree <- 0L
  auc_agree <- 0L
  flip_table <- list()
  if (length(flip_idx) > 0) {
    aucs <- vapply(flip_idx, calc_auc, numeric(1))
    v_lfc_f <- voom_lfc[flip_idx]
    f_sgn <- sign(f_lfc[flip_idx])
    voom_agree <- sum(sign(v_lfc_f) == f_sgn)
    auc_agree <- sum(ifelse(aucs > 0.5, 1, ifelse(aucs < 0.5, -1, 0)) == f_sgn)

    ord <- order(abs(delta[flip_idx]), decreasing = TRUE)
    for (k in ord) {
      gi <- flip_idx[k]
      gname <- rownames(cnt_nbl)[gi]
      pub_r <- moesm3[moesm3$delabel == gname, ]
      flip_table[[length(flip_table) + 1]] <- list(
        gene = gname,
        baseMean = round(res_raw$baseMean[gi], 4),
        wald_stat = round(w_stat[gi], 4),
        padj = padj[gi],
        unshrunk_lfc = round(u_lfc[gi], 4),
        buggy_lfc = round(b_lfc[gi], 6),
        fixed_lfc = round(f_lfc[gi], 6),
        abs_delta = round(abs(delta[gi]), 4),
        voom_lfc = round(v_lfc_f[k], 4),
        wilcox_auc = round(aucs[k], 4),
        pub_moesm3_diff = if (nrow(pub_r) > 0) pub_r$diffexpressed[1] else "none",
        pub_moesm3_lfc = if (nrow(pub_r) > 0) round(pub_r$log2FoldChange[1], 3) else NA
      )
    }
  }

  # Top sig |delta| >= 1 shifts
  d1_idx <- which(sig_d1)
  top_shifts <- list()
  if (length(d1_idx) > 0) {
    ord_d <- order(abs(delta[d1_idx]), decreasing = TRUE)
    for (k in ord_d[seq_len(min(20, length(ord_d)))]) {
      gi <- d1_idx[k]
      gname <- rownames(cnt_nbl)[gi]
      pub_r <- moesm3[moesm3$delabel == gname, ]
      top_shifts[[length(top_shifts) + 1]] <- list(
        gene = gname,
        padj = padj[gi],
        buggy_lfc = round(b_lfc[gi], 4),
        fixed_lfc = round(f_lfc[gi], 4),
        abs_delta = round(abs(delta[gi]), 4),
        voom_lfc = round(voom_lfc[gi], 4),
        wilcox_auc = round(calc_auc(gi), 4),
        pub_moesm3_diff = if (nrow(pub_r) > 0) pub_r$diffexpressed[1] else "none",
        pub_moesm3_lfc = if (nrow(pub_r) > 0) round(pub_r$log2FoldChange[1], 3) else NA
      )
    }
  }

  # Cross-check against MOESM3 published DEGs
  lab <- moesm3[moesm3$delabel != "" & moesm3$delabel %in% rownames(cnt_nbl), ]
  g_lab <- lab$delabel
  pub_lfc <- lab$log2FoldChange
  b_lab <- res_buggy[g_lab, "log2FoldChange"]
  f_lab <- res_fixed[g_lab, "log2FoldChange"]
  p_lab <- res_raw[g_lab, "padj"]
  rep_lab <- replaced[match(g_lab, rownames(cnt_nbl))]

  cor_buggy_sp <- cor(b_lab, pub_lfc, method = "spearman", use = "complete.obs")
  cor_fixed_sp <- cor(f_lab, pub_lfc, method = "spearman", use = "complete.obs")
  cor_buggy_pe <- cor(b_lab, pub_lfc, method = "pearson", use = "complete.obs")
  cor_fixed_pe <- cor(f_lab, pub_lfc, method = "pearson", use = "complete.obs")

  up_m <- lab$diffexpressed == "UP"
  up_rep <- sum(rep_lab[up_m], na.rm = TRUE)
  up_drop_gt1 <- sum(abs(b_lab[up_m] - f_lab[up_m]) >= 1, na.rm = TRUE)
  up_flip_in_pub <- sum(rep_lab[up_m] & (abs(b_lab[up_m] - f_lab[up_m]) > 1e-4) & (sign(b_lab[up_m]) != sign(f_lab[up_m])), na.rm = TRUE)

  cat(sprintf("n_genes_tested=%d | n_replaced=%d | n_total_flips=%d | n_sig_flips(padj<0.05)=%d (both|lfc|>0.01: %d) | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f\n",
              sum(valid), n_replaced, sum(flips_all), sum(flips_sig), sum(flips_sig_both01), sum(sig_d1),
              if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0))
  cat(sprintf("Agreement on %d sig05 flips: limma-voom %d/%d | Wilcoxon AUC %d/%d\n",
              sum(flips_sig), voom_agree, sum(flips_sig), auc_agree, sum(flips_sig)))
  cat(sprintf("MOESM3 cross-check (%d labeled DEGs): Pearson buggy=%.4f vs fixed=%.4f | Spearman buggy=%.4f vs fixed=%.4f\n",
              length(g_lab), cor_buggy_pe, cor_fixed_pe, cor_buggy_sp, cor_fixed_sp))
  cat(sprintf("MOESM3 UP genes (%d matched): Cook's-replaced=%d | |delta|>=1=%d | sign_flips=%d\n",
              sum(up_m), up_rep, up_drop_gt1, up_flip_in_pub))

  for (ft in flip_table) {
    cat(sprintf("  FLIP %-10s padj=%.2e wald=%+6.2f buggy=%+9.4f -> fixed=%+9.4f |d|=%.4f voom=%+6.3f AUC=%.3f MOESM3=%s(%s)\n",
                ft$gene, ft$padj, ft$wald_stat, ft$buggy_lfc, ft$fixed_lfc, ft$abs_delta,
                ft$voom_lfc, ft$wilcox_auc, ft$pub_moesm3_diff, ifelse(is.na(ft$pub_moesm3_lfc), "-", ft$pub_moesm3_lfc)))
  }

  list(
    label = label,
    n_cluster1 = sum(mask),
    n_other = sum(!mask),
    n_genes_tested = sum(valid),
    n_replaced = n_replaced,
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_flips_both_gt_001 = sum(flips_sig_both01),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0,
    voom_agree = voom_agree,
    auc_agree = auc_agree,
    moesm3_matched = length(g_lab),
    moesm3_pearson_buggy = cor_buggy_pe,
    moesm3_pearson_fixed = cor_fixed_pe,
    moesm3_spearman_buggy = cor_buggy_sp,
    moesm3_spearman_fixed = cor_fixed_sp,
    moesm3_up_matched = sum(up_m),
    moesm3_up_replaced = up_rep,
    moesm3_up_delta_ge_1 = up_drop_gt1,
    moesm3_up_sign_flips = up_flip_in_pub,
    sig_flips = flip_table,
    top_sig_shifts = top_shifts
  )
}

res_ward <- run_audit(mask_ward, "PRIMARY_Ward_RAS_n19_vs_135_HGNC27k")
res_top19 <- run_audit(mask_top19, "SENSITIVITY_Top19_R06025_n19_vs_135_HGNC27k")

write_json(list(primary = res_ward, sensitivity = res_top19),
           out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nWrote", out_json, "\n")
