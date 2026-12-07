#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13356667)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13356667
# ---------------------------------------------------------------------------
# Replay script for PMC13356667 (CMGH 2026; GSE328885; SIRT1intKO liver regeneration)
# Tests DESeq2 Cook's-replacement split-brain bug in lfcShrink(type="apeglm" | "normal")
# Design: ~ genotype + timepoint + genotype:timepoint (equivalently 6-level ~ group)
# SIRT1intKO 24h has n = 7 replicates (>= minReplicatesForReplace = 7).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13356667")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC13356667_out.json")

cat("=== PMC13356667 Replay (GSE328885) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load Salmon merged gene counts
cnt_file <- file.path(data_dir, "GSE328885_salmon.merged.gene_counts.tsv.gz")
df_cnt <- read.delim(cnt_file, check.names = FALSE, stringsAsFactors = FALSE)
cat("Loaded counts:", nrow(df_cnt), "genes x", ncol(df_cnt) - 2, "samples\n")

# Check whether counts are integers or fractional
raw_mat <- as.matrix(df_cnt[, -(1:2)])
frac_max <- max(abs(raw_mat - round(raw_mat)))
cat("Max deviation from integer in raw counts:", frac_max, "\n")
cnt_mat <- round(raw_mat)
storage.mode(cnt_mat) <- "integer"
# Keep unique gene_id as rownames; store gene_name mapping
rownames(cnt_mat) <- df_cnt$gene_id
gene_names <- setNames(df_cnt$gene_name, df_cnt$gene_id)

# 2. Parse GSE328885_series_matrix.txt.gz for exact sample metadata
sm_file <- file.path(data_dir, "GSE328885_series_matrix.txt.gz")
sm_lines <- readLines(gzfile(sm_file))
parse_sm <- function(prefix) {
  hits <- sm_lines[startsWith(sm_lines, prefix)]
  lapply(hits, function(l) {
    parts <- strsplit(l, "\t", fixed = TRUE)[[1]][-1]
    gsub('^"|"$', "", parts)
  })
}
gsms <- parse_sm("!Sample_geo_accession")[[1]]
titles <- parse_sm("!Sample_title")[[1]]
descs <- parse_sm("!Sample_description")
lib_line <- Filter(function(v) any(grepl("^Library name:", v)), descs)[[1]]
lib_ids <- sub("^Library name:\\s*", "", lib_line)
chars <- parse_sm("!Sample_characteristics_ch1")
geno_line <- Filter(function(v) any(grepl("^genotype:", v)), chars)[[1]]
trt_line <- Filter(function(v) any(grepl("^treatment:", v)), chars)[[1]]

meta34 <- data.frame(
  sample = lib_ids,
  gsm = gsms,
  title = titles,
  genotype = ifelse(grepl("SIRT1", geno_line), "KO", "WT"),
  timepoint = ifelse(grepl("24 h", trt_line), "24h",
                     ifelse(grepl("6 h", trt_line), "6h", "0h")),
  stringsAsFactors = FALSE
)
meta34$group <- paste0(meta34$genotype, "_", meta34$timepoint)
rownames(meta34) <- meta34$sample

cat("34 GEO samples cell counts:\n")
print(table(meta34$group))

extra_cols <- setdiff(colnames(cnt_mat), meta34$sample)
cat("Extra columns in count matrix not in GEO GSMs:", paste(extra_cols, collapse = ", "), "\n")

# 3. Load published mmc1.xlsx (ko_24h_vs_ko_0h; use CSV fallback if readxl not installed)
csv_ko24 <- file.path(data_dir, "mmc1_ko24.csv")
xlsx_file <- file.path(data_dir, "mmc1.xlsx")
if (requireNamespace("readxl", quietly = TRUE) && file.exists(xlsx_file)) {
  pub_ko24 <- as.data.frame(readxl::read_excel(xlsx_file, sheet = "ko_24h_vs_ko_0h"))
  colnames(pub_ko24)[1] <- "gene_name"
  pub_wt24 <- as.data.frame(readxl::read_excel(xlsx_file, sheet = "wt_24h_vs_wt_0h"))
  colnames(pub_wt24)[1] <- "gene_name"
} else {
  pub_ko24 <- read.csv(csv_ko24, stringsAsFactors = FALSE)
  pub_wt24 <- NULL
}

cat("Published mmc1.xlsx ko_24h_vs_ko_0h rows:", nrow(pub_ko24), "\n")
# Verify whether mmc1.xlsx LFC/lfcSE == stat (unshrunk Wald test)
valid_stat <- !is.na(pub_ko24$stat) & !is.na(pub_ko24$log2FoldChange) & !is.na(pub_ko24$lfcSE) & pub_ko24$lfcSE > 0
max_stat_diff <- max(abs(pub_ko24$log2FoldChange[valid_stat] / pub_ko24$lfcSE[valid_stat] - pub_ko24$stat[valid_stat]))
cat("Published mmc1.xlsx max |LFC/lfcSE - stat|:", max_stat_diff, "\n")
cat("Published mmc1.xlsx ko_24h_vs_ko_0h DEGs (padj<0.05 & |LFC|>1):",
    sum(!is.na(pub_ko24$padj) & pub_ko24$padj < 0.05 & abs(pub_ko24$log2FoldChange) > 1), "\n")
if (!is.null(pub_wt24)) {
  cat("Published mmc1.xlsx wt_24h_vs_wt_0h DEGs (padj<0.05 & |LFC|>1):",
      sum(!is.na(pub_wt24$padj) & pub_wt24$padj < 0.05 & abs(pub_wt24$log2FoldChange) > 1), "\n")
}

# 4. Determine exact sample set (34 vs 35 with 1695 as WT_24h) by matching published baseMean of Syt12 & Lcn2
syt_id <- df_cnt$gene_id[df_cnt$gene_name == "Syt12"][1]
lcn_id <- df_cnt$gene_id[df_cnt$gene_name == "Lcn2"][1]
pub_syt_bm <- pub_ko24$baseMean[pub_ko24$gene_name == "Syt12"][1]
pub_lcn_bm <- pub_ko24$baseMean[pub_ko24$gene_name == "Lcn2"][1]

meta35 <- rbind(
  meta34,
  data.frame(sample = "1695", gsm = "UNLISTED_1695", title = "WT_24h_candidate_1695",
             genotype = "WT", timepoint = "24h", group = "WT_24h", stringsAsFactors = FALSE)
)
rownames(meta35) <- meta35$sample

check_baseMean <- function(meta_df, label) {
  m <- cnt_mat[, meta_df$sample, drop = FALSE]
  sf <- estimateSizeFactorsForMatrix(m)
  bm_syt <- mean(m[syt_id, ] / sf)
  bm_lcn <- mean(m[lcn_id, ] / sf)
  cat(sprintf("  [%s] Syt12 baseMean=%.10f (pub=%.10f, diff=%.3e) | Lcn2 baseMean=%.10f (pub=%.10f, diff=%.3e)\n",
              label, bm_syt, pub_syt_bm, abs(bm_syt - pub_syt_bm),
              bm_lcn, pub_lcn_bm, abs(bm_lcn - pub_lcn_bm)))
  abs(bm_syt - pub_syt_bm)
}
cat("Checking sample set against published baseMean:\n")
diff34 <- check_baseMean(meta34, "34_GEO_samples")
diff35 <- check_baseMean(meta35, "35_samples_with_1695_as_WT24h")

# Pick whichever matches mmc1.xlsx baseMean closely
if (diff35 < diff34) {
  meta_use <- meta35
  sample_set_label <- "35_samples_including_1695_as_WT24h"
} else {
  meta_use <- meta34
  sample_set_label <- "34_GEO_samples"
}
cat("Selected exact sample set:", sample_set_label, "\n")
print(table(meta_use$group))

# 5. Run full 6-group DESeq2 model with KO_0h as reference so ko_24h_vs_ko_0h is a direct coefficient for apeglm!
# Note: ~ group (with KO_0h ref) has identical model matrix column space & identical Cook's distances / replacements to ~ genotype + timepoint + genotype:timepoint.
meta_use$group <- factor(meta_use$group, levels = c("KO_0h", "KO_6h", "KO_24h", "WT_0h", "WT_6h", "WT_24h"))
cnt_use <- cnt_mat[, meta_use$sample, drop = FALSE]

dds <- DESeqDataSetFromMatrix(countData = cnt_use, colData = meta_use, design = ~ group)
dds <- DESeq(dds)

# Also verify identical Cook's replacements under interaction formula ~ genotype + timepoint + genotype:timepoint
meta_int <- meta_use
meta_int$genotype <- factor(meta_int$genotype, levels = c("KO", "WT"))
meta_int$timepoint <- factor(meta_int$timepoint, levels = c("0h", "6h", "24h"))
dds_int <- DESeqDataSetFromMatrix(countData = cnt_use, colData = meta_int,
                                  design = ~ genotype + timepoint + genotype:timepoint)
dds_int <- DESeq(dds_int)

res_unshrunk <- results(dds, name = "group_KO_24h_vs_KO_0h")
res_int_unshrunk <- results(dds_int, name = "timepoint_24h_vs_0h")

cat("Max |LFC_group - LFC_interaction|:",
    max(abs(res_unshrunk$log2FoldChange - res_int_unshrunk$log2FoldChange), na.rm = TRUE), "\n")
cat("n_replaced (group):", sum(mcols(dds)$replace, na.rm = TRUE),
    "| n_replaced (interaction):", sum(mcols(dds_int)$replace, na.rm = TRUE), "\n")

# Cross-check unshrunk results vs published mmc1.xlsx ko_24h_vs_ko_0h
# Map by gene_name (handle duplicates by exact row order since both have 78298 rows!)
# First check if pub_ko24 gene_name matches df_cnt$gene_name when sorted by padj/stat
dup_names <- duplicated(df_cnt$gene_name) | duplicated(df_cnt$gene_name, fromLast = TRUE)
uniq_idx <- which(!dup_names)
m_pub <- match(df_cnt$gene_name[uniq_idx], pub_ko24$gene_name)
ok_pub <- !is.na(m_pub) & !is.na(res_unshrunk$log2FoldChange[uniq_idx]) & !is.na(pub_ko24$log2FoldChange[m_pub])
cor_unshrunk_pub_lfc <- cor(res_unshrunk$log2FoldChange[uniq_idx][ok_pub],
                            pub_ko24$log2FoldChange[m_pub][ok_pub], method = "pearson")
max_unshrunk_pub_lfc <- max(abs(res_unshrunk$log2FoldChange[uniq_idx][ok_pub] -
                                pub_ko24$log2FoldChange[m_pub][ok_pub]))
cor_unshrunk_pub_bm <- cor(res_unshrunk$baseMean[uniq_idx][ok_pub],
                           pub_ko24$baseMean[m_pub][ok_pub], method = "pearson")
max_unshrunk_pub_bm <- max(abs(res_unshrunk$baseMean[uniq_idx][ok_pub] -
                               pub_ko24$baseMean[m_pub][ok_pub]))
cat(sprintf("Published mmc1.xlsx vs unshrunk DESeq2 (n=%d unique genes): baseMean r=%.10f maxDiff=%.3e | LFC r=%.10f maxDiff=%.3e\n",
            sum(ok_pub), cor_unshrunk_pub_bm, max_unshrunk_pub_bm, cor_unshrunk_pub_lfc, max_unshrunk_pub_lfc))

# 6. Prepare fixed dds_rep with Cook's-replaced counts
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

# 7. Helper to run shrinkage comparison + limma-voom + Wilcoxon AUC
# Prepare limma-voom on the same samples & design
norm_counts <- counts(dds, normalized = TRUE)
design_mat <- model.matrix(~ group, data = meta_use)
keep_voom <- rowSums(cnt_use > 0) > 0
v <- voom(cnt_use[keep_voom, ], design_mat, plot = FALSE)
fit_v <- eBayes(lmFit(v, design_mat))
voom_lfc_ko24 <- setNames(fit_v$coefficients[, "groupKO_24h"], rownames(cnt_use)[keep_voom])
voom_lfc_ko24_vs_wt24 <- setNames(fit_v$coefficients[, "groupKO_24h"] - fit_v$coefficients[, "groupWT_24h"],
                                  rownames(cnt_use)[keep_voom])

compute_wilcox_auc <- function(mat, g1_idx, g2_idx) {
  # AUC > 0.5 means g1 > g2 (positive LFC)
  n1 <- length(g1_idx); n2 <- length(g2_idx)
  sapply(seq_len(nrow(mat)), function(i) {
    x1 <- mat[i, g1_idx]; x2 <- mat[i, g2_idx]
    r <- rank(c(x1, x2))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  })
}

analyze_shrink <- function(dds_obj, dds_rep_obj, coef_name, shrink_type, g1_idx, g2_idx, voom_vec) {
  res_bug <- lfcShrink(dds_obj, coef = coef_name, type = shrink_type, quiet = TRUE)
  res_fix <- lfcShrink(dds_rep_obj, coef = coef_name, type = shrink_type, quiet = TRUE)
  res_raw <- results(dds_obj, name = coef_name)

  replaced <- !is.na(mcols(dds_obj)$replace) & mcols(dds_obj)$replace
  tested <- !is.na(res_raw$padj)
  sig <- tested & (res_raw$padj < 0.05)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  delta <- lfc_bug - lfc_fix
  abs_delta <- abs(delta)

  valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
  flips_all <- valid & (sign(lfc_bug) * sign(lfc_fix) < 0)
  flips_sig <- sig & flips_all
  sig_d1 <- sig & valid & (abs_delta >= 1.0)

  # Correlation with published mmc1.xlsx (for ko_24h_vs_ko_0h)
  ok_b <- !is.na(m_pub) & !is.na(lfc_bug[uniq_idx]) & !is.na(pub_ko24$log2FoldChange[m_pub])
  cor_bug_pub <- cor(lfc_bug[uniq_idx][ok_b], pub_ko24$log2FoldChange[m_pub][ok_b], method = "pearson")

  # Inspect flipped significant genes (or top shifted significant genes)
  idx_report <- which(flips_sig)
  if (length(idx_report) == 0) {
    idx_report <- which(sig & replaced)
    idx_report <- idx_report[order(abs_delta[idx_report], decreasing = TRUE)]
    idx_report <- head(idx_report, 10)
  } else {
    idx_report <- idx_report[order(abs_delta[idx_report], decreasing = TRUE)]
  }

  # Compute Wilcoxon AUC for genes in idx_report (and all flipped_sig)
  gene_details <- list()
  voom_agree_fix <- 0; voom_total <- 0
  auc_agree_fix <- 0; auc_total <- 0
  if (length(idx_report) > 0) {
    aucs <- compute_wilcox_auc(norm_counts[idx_report, , drop = FALSE], g1_idx, g2_idx)
    for (k in seq_along(idx_report)) {
      gi <- idx_report[k]
      gid <- rownames(cnt_use)[gi]
      gname <- unname(gene_names[gid])
      vlfc <- unname(voom_vec[gid])
      auc_val <- aucs[k]
      is_flip <- isTRUE(flips_sig[gi])
      if (is_flip) {
        if (!is.na(vlfc) && vlfc != 0) {
          voom_total <- voom_total + 1
          if (sign(vlfc) == sign(lfc_fix[gi])) voom_agree_fix <- voom_agree_fix + 1
        }
        if (!is.na(auc_val) && auc_val != 0.5) {
          auc_total <- auc_total + 1
          if (sign(auc_val - 0.5) == sign(lfc_fix[gi])) auc_agree_fix <- auc_agree_fix + 1
        }
      }
      gene_details[[k]] <- list(
        gene_id = gid,
        gene_name = gname,
        baseMean = res_raw$baseMean[gi],
        padj = res_raw$padj[gi],
        lfc_unshrunk = res_raw$log2FoldChange[gi],
        lfc_buggy_default = lfc_bug[gi],
        lfc_fixed_replaced = lfc_fix[gi],
        abs_delta = abs_delta[gi],
        is_sig_flip = is_flip,
        direction_buggy = ifelse(lfc_bug[gi] > 0, "UP (❌)", "DOWN (❌)"),
        direction_fixed = ifelse(lfc_fix[gi] > 0, "UP (✅)", "DOWN (✅)"),
        voom_lfc = vlfc,
        wilcoxon_auc = auc_val,
        replaced = isTRUE(replaced[gi])
      )
    }
  }

  list(
    coef = coef_name,
    shrink_type = shrink_type,
    n_genes_total = nrow(dds_obj),
    n_genes_tested = sum(tested),
    n_sig_padj_005 = sum(sig),
    n_sig_deg_lfc1_unshrunk = sum(sig & abs(res_raw$log2FoldChange) > 1, na.rm = TRUE),
    n_sig_deg_lfc1_buggy = sum(sig & abs(lfc_bug) > 1, na.rm = TRUE),
    n_sig_deg_lfc1_fixed = sum(sig & abs(lfc_fix) > 1, na.rm = TRUE),
    n_replaced = sum(replaced),
    n_replaced_sig = sum(replaced & sig),
    n_total_flips = sum(flips_all),
    n_sig_flips = sum(flips_sig),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
    max_abs_delta_all = if (any(valid)) max(abs_delta[valid]) else 0,
    cor_buggy_vs_pub_mmc1 = cor_bug_pub,
    voom_agreement_with_fixed_on_sig_flips = if (voom_total > 0) sprintf("%d/%d (%.1f%%)", voom_agree_fix, voom_total, 100 * voom_agree_fix / voom_total) else "NA (0 sig flips)",
    wilcoxon_auc_agreement_with_fixed_on_sig_flips = if (auc_total > 0) sprintf("%d/%d (%.1f%%)", auc_agree_fix, auc_total, 100 * auc_agree_fix / auc_total) else "NA (0 sig flips)",
    top_genes = gene_details
  )
}

ko24_idx <- which(meta_use$group == "KO_24h")
ko0_idx  <- which(meta_use$group == "KO_0h")
wt24_idx <- which(meta_use$group == "WT_24h")

cat("\n--- Running lfcShrink(apeglm) on group_KO_24h_vs_KO_0h ---\n")
res_apeglm <- analyze_shrink(dds, dds_rep, "group_KO_24h_vs_KO_0h", "apeglm", ko24_idx, ko0_idx, voom_lfc_ko24)
cat(sprintf("apeglm KO_24h_vs_KO_0h: tested=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, max_d_all=%.4f\n",
            res_apeglm$n_genes_tested, res_apeglm$n_replaced, res_apeglm$n_replaced_sig,
            res_apeglm$n_total_flips, res_apeglm$n_sig_flips, res_apeglm$n_sig_delta_ge_1,
            res_apeglm$max_abs_delta_sig, res_apeglm$max_abs_delta_all))

cat("\n--- Running lfcShrink(normal) on group_KO_24h_vs_KO_0h ---\n")
res_normal <- analyze_shrink(dds, dds_rep, "group_KO_24h_vs_KO_0h", "normal", ko24_idx, ko0_idx, voom_lfc_ko24)
cat(sprintf("normal KO_24h_vs_KO_0h: tested=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, max_d_all=%.4f\n",
            res_normal$n_genes_tested, res_normal$n_replaced, res_normal$n_replaced_sig,
            res_normal$n_total_flips, res_normal$n_sig_flips, res_normal$n_sig_delta_ge_1,
            res_normal$max_abs_delta_sig, res_normal$max_abs_delta_all))

# Also test pairwise KO_24h vs KO_0h only (in case authors also ran per-genotype subsets)
cat("\n--- Running per-genotype subset KO (0h, 6h, 24h) ---\n")
meta_ko <- meta_use[meta_use$genotype == "KO", ]
meta_ko$timepoint <- factor(meta_ko$timepoint, levels = c("0h", "6h", "24h"))
dds_ko <- DESeq(DESeqDataSetFromMatrix(cnt_mat[, meta_ko$sample], meta_ko, design = ~ timepoint))
dds_ko_rep <- dds_ko
if ("replaceCounts" %in% assayNames(dds_ko_rep)) counts(dds_ko_rep) <- counts(dds_ko, replaced = TRUE)
res_ko_raw <- results(dds_ko, name = "timepoint_24h_vs_0h")
res_ko_ape_bug <- lfcShrink(dds_ko, coef = "timepoint_24h_vs_0h", type = "apeglm", quiet = TRUE)
res_ko_ape_fix <- lfcShrink(dds_ko_rep, coef = "timepoint_24h_vs_0h", type = "apeglm", quiet = TRUE)
ko_sig <- !is.na(res_ko_raw$padj) & res_ko_raw$padj < 0.05
ko_flips_sig <- ko_sig & !is.na(res_ko_ape_bug$log2FoldChange) & !is.na(res_ko_ape_fix$log2FoldChange) &
  (sign(res_ko_ape_bug$log2FoldChange) * sign(res_ko_ape_fix$log2FoldChange) < 0)
cat(sprintf("KO-only subset (0h/6h/24h): replaced=%d, sig_flips=%d, max_d_sig=%.4f\n",
            sum(mcols(dds_ko)$replace, na.rm = TRUE),
            sum(ko_flips_sig),
            max(abs(res_ko_ape_bug$log2FoldChange[ko_sig] - res_ko_ape_fix$log2FoldChange[ko_sig]), na.rm = TRUE)))

out <- list(
  pmcid = "PMC13356667",
  accession = "GSE328885",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  sample_set_selected = sample_set_label,
  cell_counts = as.list(table(meta_use$group)),
  baseMean_diff_34 = diff34,
  baseMean_diff_35 = diff35,
  published_mmc1_check = list(
    max_abs_lfc_over_se_minus_stat = max_stat_diff,
    n_pub_degs_ko24 = sum(!is.na(pub_ko24$padj) & pub_ko24$padj < 0.05 & abs(pub_ko24$log2FoldChange) > 1),
    n_pub_degs_wt24 = if (!is.null(pub_wt24)) sum(!is.na(pub_wt24$padj) & pub_wt24$padj < 0.05 & abs(pub_wt24$log2FoldChange) > 1) else NA,
    n_unique_genes_matched = sum(ok_pub),
    cor_unshrunk_baseMean_vs_pub = cor_unshrunk_pub_bm,
    max_diff_unshrunk_baseMean_vs_pub = max_unshrunk_pub_bm,
    cor_unshrunk_lfc_vs_pub = cor_unshrunk_pub_lfc,
    max_diff_unshrunk_lfc_vs_pub = max_unshrunk_pub_lfc
  ),
  full_model_apeglm_ko24_vs_ko0 = res_apeglm,
  full_model_normal_ko24_vs_ko0 = res_normal,
  ko_subset_apeglm_24_vs_0 = list(
    n_replaced = sum(mcols(dds_ko)$replace, na.rm = TRUE),
    n_sig_flips = sum(ko_flips_sig),
    max_abs_delta_sig = max(abs(res_ko_ape_bug$log2FoldChange[ko_sig] - res_ko_ape_fix$log2FoldChange[ko_sig]), na.rm = TRUE)
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved:", out_json, "\n")
