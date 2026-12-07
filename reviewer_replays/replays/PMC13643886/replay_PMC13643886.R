#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13643886)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13643886
# ---------------------------------------------------------------------------
# Replay of PMC13643886 (Mol Oncol 2026-10-07, GSE198834 + Wiley supp Table S3/S6-S13/S34)
# Forensic check:
#   1) Authors' exact Table_S10..S13.csv (1,349 miRNAs) two-group DESeq2 models matching published
#      Table_S6..S9.csv & Figs S14-S22 (comparing unshrunk results() vs buggy apeglm vs fixed apeglm!)
#   2) Authors' exact Table_S3_filtered228.csv (228 filtered miRNAs x 155 samples) pooled Cancer (37)
#      vs Healthy (118) DESeq2 model matching Figs S7-S8 & S16 (18 p<0.05: 14 up, 4 down; 1 padj<0.05)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv("DESEQ2_DATA_DIR",
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13643886"))
supp_dir <- file.path(data_dir, "supp")

wilcox_auc <- function(x_num, x_den) {
  r <- rank(c(x_num, x_den))
  n1 <- length(x_num); n2 <- length(x_den)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_contrast <- function(cnt_mat, group_vec, ref_lvl, num_lvl, label, pub_csv = NULL) {
  keep <- group_vec %in% c(ref_lvl, num_lvl)
  m <- cnt_mat[, keep, drop = FALSE]
  g <- factor(group_vec[keep], levels = c(ref_lvl, num_lvl))
  coldata <- data.frame(group = g, row.names = colnames(m))

  dds <- DESeqDataSetFromMatrix(countData = m, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- paste0("group_", make.names(num_lvl), "_vs_", make.names(ref_lvl))
  if (!(coef_name %in% resultsNames(dds))) {
    rn <- resultsNames(dds)
    coef_name <- rn[length(rn)]
  }

  res_unsh <- results(dds, name = coef_name)
  res_bug <- suppressMessages(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  rep_mask <- if ("replaceCounts" %in% assayNames(dds)) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }
  names(rep_mask) <- rownames(dds)

  tested <- !is.na(res_bug$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig05 <- tested & (res_bug$padj < 0.05)
  p05 <- !is.na(res_bug$pvalue) & (res_bug$pvalue < 0.05)
  b_lfc <- res_bug$log2FoldChange
  f_lfc <- res_fix$log2FoldChange
  u_lfc <- res_unsh$log2FoldChange
  delta <- abs(b_lfc - f_lfc)

  flip_all <- tested & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flip_sig <- sig05 & flip_all
  flip_p05 <- p05 & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0) & !is.na(b_lfc) & !is.na(f_lfc)
  sig_d1 <- sig05 & (delta >= 1.0)
  p05_d1 <- p05 & !is.na(delta) & (delta >= 1.0)
  max_d_sig <- if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0
  max_d_p05 <- if (any(p05 & !is.na(delta))) max(delta[p05], na.rm = TRUE) else 0
  max_d_all <- if (any(tested)) max(delta[tested], na.rm = TRUE) else 0

  # limma-voom + Wilcoxon AUC
  dge <- DGEList(counts = m)
  dge <- calcNormFactors(dge)
  design <- model.matrix(~ g)
  v <- voom(dge, design, plot = FALSE)
  fit <- eBayes(lmFit(v, design))
  voom_lfc <- fit$coefficients[, 2]
  names(voom_lfc) <- rownames(m)
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_num <- which(g == num_lvl)
  idx_ref <- which(g == ref_lvl)

  # Published cross-check
  pub_check <- list()
  if (!is.null(pub_csv) && file.exists(pub_csv)) {
    pub <- read.csv(pub_csv, check.names = FALSE, row.names = 1, stringsAsFactors = FALSE)
    common <- intersect(rownames(pub), rownames(res_unsh))
    pub_lfc <- as.numeric(pub[common, "log2FoldChange"])
    pub_p <- as.numeric(pub[common, "pvalue"])
    pub_padj <- as.numeric(pub[common, "padj"])
    pub_bm <- as.numeric(pub[common, "baseMean"])
    ok_u <- !is.na(pub_lfc) & !is.na(res_unsh[common, "log2FoldChange"])
    ok_b <- !is.na(pub_lfc) & !is.na(res_bug[common, "log2FoldChange"])
    ok_f <- !is.na(pub_lfc) & !is.na(res_fix[common, "log2FoldChange"])
    pub_check <- list(
      file = basename(pub_csv),
      has_stat_column = "stat" %in% colnames(pub),
      n_common = length(common),
      pub_n_padj_lt_005 = sum(!is.na(pub_padj) & pub_padj < 0.05),
      pub_n_p_lt_005 = sum(!is.na(pub_p) & pub_p < 0.05),
      max_abs_diff_baseMean = max(abs(pub_bm[ok_u] - res_unsh[common, "baseMean"][ok_u]), na.rm = TRUE),
      max_abs_diff_vs_unshrunk = max(abs(pub_lfc[ok_u] - res_unsh[common, "log2FoldChange"][ok_u]), na.rm = TRUE),
      median_abs_diff_vs_unshrunk = median(abs(pub_lfc[ok_u] - res_unsh[common, "log2FoldChange"][ok_u]), na.rm = TRUE),
      max_abs_diff_vs_buggy_apeglm = max(abs(pub_lfc[ok_b] - res_bug[common, "log2FoldChange"][ok_b]), na.rm = TRUE),
      median_abs_diff_vs_buggy_apeglm = median(abs(pub_lfc[ok_b] - res_bug[common, "log2FoldChange"][ok_b]), na.rm = TRUE),
      max_abs_diff_vs_fixed_apeglm = max(abs(pub_lfc[ok_f] - res_fix[common, "log2FoldChange"][ok_f]), na.rm = TRUE),
      cor_vs_unshrunk = cor(pub_lfc[ok_u], res_unsh[common, "log2FoldChange"][ok_u]),
      cor_vs_buggy_apeglm = cor(pub_lfc[ok_b], res_bug[common, "log2FoldChange"][ok_b]),
      cor_vs_fixed_apeglm = cor(pub_lfc[ok_f], res_fix[common, "log2FoldChange"][ok_f])
    )
    # Also check flipped orientation (in case ref/num reversed in published CSV)
    pub_check$max_abs_diff_vs_neg_unshrunk <- max(abs(pub_lfc[ok_u] + res_unsh[common, "log2FoldChange"][ok_u]), na.rm = TRUE)
    pub_check$cor_vs_neg_unshrunk <- cor(pub_lfc[ok_u], -res_unsh[common, "log2FoldChange"][ok_u])
  }

  # Inspect top shifted / flipped genes (padj < 0.05 or p < 0.05)
  flip_sig_rows <- list()
  voom_ag <- 0L; auc_ag <- 0L
  for (gn in rownames(dds)[which(flip_sig)]) {
    b <- res_bug[gn, "log2FoldChange"]; f <- res_fix[gn, "log2FoldChange"]
    vl <- unname(voom_lfc[gn])
    auc <- wilcox_auc(norm_cnt[gn, idx_num], norm_cnt[gn, idx_ref])
    va <- (sign(vl) == sign(f))
    aa <- ((auc > 0.5 && f > 0) || (auc < 0.5 && f < 0))
    if (isTRUE(va)) voom_ag <- voom_ag + 1L
    if (isTRUE(aa)) auc_ag <- auc_ag + 1L
    flip_sig_rows[[length(flip_sig_rows) + 1L]] <- list(
      gene = gn, baseMean = res_bug[gn, "baseMean"],
      pvalue = res_bug[gn, "pvalue"], padj = res_bug[gn, "padj"],
      unshrunk_lfc = res_unsh[gn, "log2FoldChange"],
      buggy_lfc = b, fixed_lfc = f, abs_delta = abs(b - f),
      voom_lfc = vl, voom_agrees_fixed = va,
      wilcoxon_auc = auc, auc_agrees_fixed = aa
    )
  }

  flip_p05_rows <- list()
  for (gn in rownames(dds)[which(flip_p05)]) {
    b <- res_bug[gn, "log2FoldChange"]; f <- res_fix[gn, "log2FoldChange"]
    vl <- unname(voom_lfc[gn])
    auc <- wilcox_auc(norm_cnt[gn, idx_num], norm_cnt[gn, idx_ref])
    flip_p05_rows[[length(flip_p05_rows) + 1L]] <- list(
      gene = gn, baseMean = res_bug[gn, "baseMean"],
      pvalue = res_bug[gn, "pvalue"], padj = res_bug[gn, "padj"],
      unshrunk_lfc = res_unsh[gn, "log2FoldChange"],
      buggy_lfc = b, fixed_lfc = f, abs_delta = abs(b - f),
      voom_lfc = vl, wilcoxon_auc = auc
    )
  }

  # Top sig05 or p05 by delta
  sig_genes_info <- list()
  if (any(sig05)) {
    for (gn in rownames(dds)[which(sig05)]) {
      sig_genes_info[[length(sig_genes_info) + 1L]] <- list(
        gene = gn, baseMean = res_bug[gn, "baseMean"],
        pvalue = res_bug[gn, "pvalue"], padj = res_bug[gn, "padj"],
        unshrunk_lfc = res_unsh[gn, "log2FoldChange"],
        buggy_lfc = res_bug[gn, "log2FoldChange"],
        fixed_lfc = res_fix[gn, "log2FoldChange"],
        replaced = unname(rep_mask[gn]),
        abs_delta = abs(res_bug[gn, "log2FoldChange"] - res_fix[gn, "log2FoldChange"])
      )
    }
  }

  cat(sprintf("%-28s | n=%2d vs %2d | tested=%4d | p05=%2d (up=%2d,dn=%2d) | sig05=%2d | rep=%3d | tot_fl=%2d | p05_fl=%2d | sig_fl=%2d | maxd_sig=%.4f | maxd_p05=%.4f",
      label, sum(g == num_lvl), sum(g == ref_lvl), sum(tested),
      sum(p05), sum(p05 & u_lfc > 0, na.rm=TRUE), sum(p05 & u_lfc < 0, na.rm=TRUE),
      sum(sig05), sum(rep_mask), sum(flip_all), sum(flip_p05), sum(flip_sig), max_d_sig, max_d_p05))
  if (length(pub_check) > 0) {
    cat(sprintf(" | pub_vs_unsh=%.2e (r=%.5f) vs_bug=%.3f (r=%.4f)",
        min(pub_check$max_abs_diff_vs_unshrunk, pub_check$max_abs_diff_vs_neg_unshrunk),
        max(abs(pub_check$cor_vs_unshrunk), abs(pub_check$cor_vs_neg_unshrunk)),
        pub_check$max_abs_diff_vs_buggy_apeglm, pub_check$cor_vs_buggy_apeglm))
  }
  cat("\n")

  list(
    contrast = label,
    n_num = sum(g == num_lvl), n_ref = sum(g == ref_lvl),
    n_features = nrow(m),
    n_genes_tested = sum(tested),
    n_p_lt_005 = sum(p05),
    n_p_lt_005_up_unshrunk = sum(p05 & u_lfc > 0, na.rm = TRUE),
    n_p_lt_005_dn_unshrunk = sum(p05 & u_lfc < 0, na.rm = TRUE),
    n_sig_005 = sum(sig05),
    n_replaced = sum(rep_mask),
    n_replaced_sig = sum(rep_mask & sig05),
    n_replaced_p05 = sum(rep_mask & p05),
    n_total_flips = sum(flip_all),
    n_p05_flips = sum(flip_p05),
    n_sig_flips = sum(flip_sig),
    n_sig_delta_ge_1 = sum(sig_d1),
    n_p05_delta_ge_1 = sum(p05_d1),
    max_abs_delta_sig = max_d_sig,
    max_abs_delta_p05 = max_d_p05,
    max_abs_delta_all = max_d_all,
    voom_agreement = sprintf("%d/%d", voom_ag, sum(flip_sig)),
    auc_agreement = sprintf("%d/%d", auc_ag, sum(flip_sig)),
    sig_flip_genes = flip_sig_rows,
    p05_flip_genes = flip_p05_rows,
    sig_genes = sig_genes_info,
    published_crosscheck = pub_check
  )
}

read_transposed_table <- function(path) {
  df <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  gcol <- if ("CRC_status" %in% colnames(df)) "CRC_status" else "group"
  mir_cols <- grep("^hsa-", colnames(df))
  mat <- t(as.matrix(df[, mir_cols, drop = FALSE]))
  storage.mode(mat) <- "integer"
  colnames(mat) <- df[[1]]
  rownames(mat) <- colnames(df)[mir_cols]
  list(mat = mat, group = as.character(df[[gcol]]), sample = as.character(df[[1]]))
}

cat("=== PMC13643886 (Mol Oncol 2026 / GSE198834 + Wiley Supp) Live DESeq2 + apeglm Forensic Replay ===\n")

results_list <- list()

# 1-4: Exact 1,349-miRNA pairwise tables (Table_S10..S13 vs published Table_S6..S9)
t13 <- read_transposed_table(file.path(supp_dir, "Table_S13.csv"))
results_list$TableS6_CLS_vs_CTRL <- run_contrast(t13$mat, t13$group, "CTRL", "C-LS", "TableS6_CLS_vs_CTRL", file.path(supp_dir, "Table_S6.csv"))

t10 <- read_transposed_table(file.path(supp_dir, "Table_S10.csv"))
results_list$TableS7_CRC_vs_CTRL <- run_contrast(t10$mat, t10$group, "CTRL", "CRC", "TableS7_CRC_vs_CTRL", file.path(supp_dir, "Table_S7.csv"))

t11 <- read_transposed_table(file.path(supp_dir, "Table_S11.csv"))
results_list$TableS8_CLS_vs_HLS <- run_contrast(t11$mat, t11$group, "H-LS", "C-LS", "TableS8_CLS_vs_HLS", file.path(supp_dir, "Table_S8.csv"))

t12 <- read_transposed_table(file.path(supp_dir, "Table_S12.csv"))
results_list$TableS9_CRC_vs_HLS <- run_contrast(t12$mat, t12$group, "H-LS", "CRC", "TableS9_CRC_vs_HLS", file.path(supp_dir, "Table_S9.csv"))

# 5: Exact 228-miRNA filtered count matrix (Table_S3_filtered228.csv) pooled Cancer (37) vs Healthy (118)
# Get sample groups from Table_S34.csv (note: Table_S34 has 83 H-LS, 11 C-LS -> 35 Cancer, 120 Healthy;
# also check GSE198834 series_matrix 81 H-LS, 13 C-LS -> 37 Cancer, 118 Healthy matching Fig S7-S8 legend!)
t34 <- read_transposed_table(file.path(supp_dir, "Table_S34.csv"))
s3 <- read.csv(file.path(supp_dir, "Table_S3_filtered228.csv"), check.names = FALSE, stringsAsFactors = FALSE)
m228 <- as.matrix(s3[, -1, drop = FALSE])
storage.mode(m228) <- "integer"
rownames(m228) <- s3[[1]]
# Align with Table_S34
idx34 <- match(colnames(m228), t34$sample)
grp34 <- ifelse(t34$group[idx34] %in% c("C-LS", "CRC"), "Cancer", "Healthy")
results_list$FigS7S8_228_Cancer_vs_Healthy_S34 <- run_contrast(m228, grp34, "Healthy", "Cancer", "FigS7S8_228_Cancer_vs_Healthy_S34")

# 6: Also run 155-sample GSM-aligned GEO matrix (529 miRNAs AND the 228 Table_S3 miRNAs, Cancer=37 vs Healthy=118)
geo_mat <- as.matrix(read.delim(gzfile(file.path(data_dir, "GSE198834_gsm_rawCounts.tsv.gz")), row.names = 1, check.names = FALSE))
storage.mode(geo_mat) <- "integer"
sm <- readLines(gzfile(file.path(data_dir, "GSE198834_series_matrix.txt.gz")))
parse_tab <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
gsms <- parse_tab(sm[grepl("^!Sample_geo_accession", sm)][1])
clines <- sm[grepl("^!Sample_characteristics_ch1", sm)]
grp_raw <- parse_tab(clines[grep("^!Sample_characteristics_ch1\\t\"health:", clines)][1])
grp_ch <- sub("^health:\\s*", "", grp_raw)
names(grp_ch) <- gsms
grp_ch <- grp_ch[colnames(geo_mat)]
results_list$GEO_529_Cancer37_vs_Healthy118 <- run_contrast(geo_mat, grp_ch, "Healthy", "Cancer", "GEO_529_Cancer37_vs_Healthy118")
m228_geo <- geo_mat[intersect(rownames(m228), rownames(geo_mat)), , drop = FALSE]
results_list$GEO_228_Cancer37_vs_Healthy118 <- run_contrast(m228_geo, grp_ch, "Healthy", "Cancer", "GEO_228_Cancer37_vs_Healthy118")

out <- list(
  pmcid = "PMC13643886",
  geo = "GSE198834",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  edgeR_version = as.character(packageVersion("edgeR")),
  contrasts = results_list
)
out_path <- file.path(data_dir, "replay_result.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Wrote:", out_path, "\n")
