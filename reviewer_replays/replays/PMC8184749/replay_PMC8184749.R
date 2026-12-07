#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8184749)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8184749
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-Replacement Split-Brain Replay: PMC8184749
# ==============================================================================
# Paper:      "Systems genetics in Diversity Outbred mice inform BMD GWAS and
#             identify determinants of bone strength"
#             (Al-Barghouthi et al., Nature Communications 2021)
# PMCID:      PMC8184749
# DOI:        10.1038/s41467-021-23649-0
# Data:       - GEO GSE152708_gene_counts.csv.gz (23,648 genes x 192 DO mice)
#             - GitHub basel-maher/DO_project:
#                 data/pheno_data/Harvest Records.csv (Sex, Age at Sac)
#                 data/pheno_data/DO mice 4-point bending.csv (Max Load [N])
#                 src/DESEQ.R (exact author DESeq2 + apeglm script)
#             - PRJNA640164 SRA run filenames -> exact 4x48 sequencing pools
#               (batch 1: runs 1,3,4,8[,9]; batch 2: runs 2,5,6,7[,9];
#                batch 3: runs 10-13; batch 4: runs 14-17)
#             - Nature Comm MOESM4.xlsx:
#                 Supplementary Data 5 (published sex DEGs)
#                 Supplementary Data 6 (published bone strength DEGs)
# Designs:    1) Bone strength (Supp Data 6): ~ sex + batch + age_bin + max_load_bin
#                lfcShrink(DE, type="apeglm", coef="max_load_bin_lo_vs_hi")
#             2) Sex (Supp Data 5):           ~ batch + age_bin + sex
#                lfcShrink(DEsex, type="apeglm", coef="sex_M_vs_F")
# Validation: limma-voom (same full design) & Wilcoxon rank-sum AUC on DESeq2
#             normalized counts + exact published-table cross-check
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8184749")

cat("=== Environment ===\n")
cat(sprintf("R: %s | DESeq2: %s | apeglm: %s | limma: %s\n",
            R.version.string, as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")), as.character(packageVersion("limma"))))

# 1. Load raw integer count matrix (23,648 x 192)
counts_df <- read.csv(gzfile(file.path(data_dir, "GSE152708_gene_counts.csv.gz")),
                      row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
counts_mat <- as.matrix(counts_df)
storage.mode(counts_mat) <- "integer"
cat(sprintf("Counts loaded: %d genes x %d mice\n", nrow(counts_mat), ncol(counts_mat)))

# 2. Load harvest metadata, 4-point bending Max Load, and exact SRA sequencing batches
harvest <- read.csv(file.path(data_dir, "harvest.csv"), check.names = FALSE, stringsAsFactors = FALSE)
harvest$mouse_id <- as.character(harvest$`Mouse ID`)
# Handle any duplicate/blank rows cleanly
harvest <- harvest[!is.na(harvest$mouse_id) & nzchar(trimws(harvest$mouse_id)), ]
harvest <- harvest[!duplicated(harvest$mouse_id), ]

bending <- read.csv(file.path(data_dir, "bending.csv"), check.names = FALSE, stringsAsFactors = FALSE)
bending$mouse_id <- sub("^DO-", "", trimws(bending$Specimen))
bending <- bending[!duplicated(bending$mouse_id), ]

runs_df <- read.delim(file.path(data_dir, "mouse_runs.tsv"), stringsAsFactors = FALSE)
runs_df$mouse_id <- as.character(runs_df$mouse_id)
runs_df$batch <- ifelse(grepl("(^|,)1(,|$)", runs_df$runs), "1",
                 ifelse(grepl("(^|,)2(,|$)", runs_df$runs), "2",
                 ifelse(grepl("(^|,)10(,|$)", runs_df$runs), "3",
                 ifelse(grepl("(^|,)14(,|$)", runs_df$runs), "4", NA_character_))))
stopifnot(!any(is.na(runs_df$batch)))

# Assemble colData matching exact colnames(counts_mat)
mids <- colnames(counts_mat)
m_harv <- match(mids, harvest$mouse_id)
m_bend <- match(mids, bending$mouse_id)
m_runs <- match(mids, runs_df$mouse_id)
stopifnot(!any(is.na(m_harv)), !any(is.na(m_bend)), !any(is.na(m_runs)))

coldata <- data.frame(
  mouse_id = mids,
  sex = factor(trimws(harvest$Sex[m_harv]), levels = c("F", "M")),
  age_days = as.numeric(harvest$`Age at Sac (days)`[m_harv]),
  batch = factor(runs_df$batch[m_runs], levels = c("1", "2", "3", "4")),
  max_load = as.numeric(bending$`Max Load [N]`[m_bend]),
  row.names = mids,
  stringsAsFactors = FALSE
)
coldata$age_bin <- factor(ifelse(coldata$age_days <= 85, "lo", "hi"), levels = c("hi", "lo"))

# Split bone strength into hi/lo by median within each sex (exact src/DESEQ.R logic)
med_M <- median(coldata$max_load[coldata$sex == "M"], na.rm = TRUE)
med_F <- median(coldata$max_load[coldata$sex == "F"], na.rm = TRUE)
coldata$max_load_bin <- NA_character_
coldata$max_load_bin[coldata$sex == "M" & coldata$max_load <= med_M] <- "lo"
coldata$max_load_bin[coldata$sex == "M" & coldata$max_load >  med_M] <- "hi"
coldata$max_load_bin[coldata$sex == "F" & coldata$max_load <= med_F] <- "lo"
coldata$max_load_bin[coldata$sex == "F" & coldata$max_load >  med_F] <- "hi"
coldata$max_load_bin <- factor(coldata$max_load_bin, levels = c("hi", "lo"))
stopifnot(!any(is.na(coldata$max_load_bin)), !any(is.na(coldata$age_bin)))

cat("Batch counts:\n"); print(table(coldata$batch))
cat("Sex x max_load_bin:\n"); print(table(coldata$sex, coldata$max_load_bin))
cat("Sex x age_bin:\n"); print(table(coldata$sex, coldata$age_bin))

# Load published Supp Data 5 (sex) and Supp Data 6 (bone strength)
pub_s5 <- tryCatch(as.data.frame(read_excel(file.path(data_dir, "MOESM4.xlsx"), sheet = "Supplementary Data 5")), error = function(e) NULL)
pub_s6 <- tryCatch(as.data.frame(read_excel(file.path(data_dir, "MOESM4.xlsx"), sheet = "Supplementary Data 6")), error = function(e) NULL)
if (!is.null(pub_s5)) cat(sprintf("Loaded Supp Data 5 (sex): %d rows, cols: %s\n", nrow(pub_s5), paste(names(pub_s5), collapse=", ")))
if (!is.null(pub_s6)) cat(sprintf("Loaded Supp Data 6 (max_load): %d rows, cols: %s\n", nrow(pub_s6), paste(names(pub_s6), collapse=", ")))

run_contrast <- function(design_formula, coef_name, voom_coef, group_col, num_lvl, den_lvl, pub_df, label) {
  cat(sprintf("\n=== Running %s (%s | coef=%s) ===\n", label, deparse(design_formula), coef_name))
  dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = coef_name)
  res_bug  <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Validation 1: limma-voom on identical design
  des <- model.matrix(design_formula, data = coldata)
  v <- voom(counts_mat, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  voom_lfc <- setNames(tt[rownames(dds), "logFC"], rownames(dds))

  # Validation 2: Wilcoxon rank-sum AUC on DESeq2 normalized counts
  nc <- counts(dds, normalized = TRUE)
  idx1 <- which(as.character(coldata[[group_col]]) == num_lvl)
  idx0 <- which(as.character(coldata[[group_col]]) == den_lvl)
  n1 <- length(idx1); n0 <- length(idx0)
  wilcox_auc <- vapply(seq_len(nrow(nc)), function(i) {
    x <- nc[i, idx1]; y <- nc[i, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
  names(wilcox_auc) <- rownames(nc)
  wilcox_dir <- ifelse(wilcox_auc > 0.5, 1, ifelse(wilcox_auc < 0.5, -1, 0))

  replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
  flips <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  sig05 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.05)
  sig10 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.10)
  sig05_flips <- flips & sig05
  sig10_flips <- flips & sig10

  # Published table cross-check
  pub_check <- list()
  pub_sig_overlap <- list()
  if (!is.null(pub_df) && nrow(pub_df) > 0) {
    # Locate gene column and numeric columns robustly
    gcol <- intersect(c("symbol", "Symbol", "Gene", "gene", "...1", names(pub_df)[1]), names(pub_df))[1]
    lfc_col <- grep("log2FoldChange", names(pub_df), ignore.case = TRUE, value = TRUE)[1]
    bm_col  <- grep("baseMean", names(pub_df), ignore.case = TRUE, value = TRUE)[1]
    p_col   <- grep("^pvalue$", names(pub_df), ignore.case = TRUE, value = TRUE)[1]
    padj_col <- grep("^padj$", names(pub_df), ignore.case = TRUE, value = TRUE)[1]
    if (!is.na(gcol) && !is.na(lfc_col)) {
      # Also try first column if gcol has low overlap
      gvals <- as.character(pub_df[[gcol]])
      if (length(intersect(gvals, rownames(res_bug))) < length(intersect(as.character(pub_df[[1]]), rownames(res_bug)))) {
        gcol <- names(pub_df)[1]
        gvals <- as.character(pub_df[[gcol]])
      }
      keep_pub <- !is.na(gvals) & gvals %in% rownames(res_bug) & !duplicated(gvals)
      sub_pub <- pub_df[keep_pub, , drop = FALSE]
      common <- as.character(sub_pub[[gcol]])
      pub_lfc <- suppressWarnings(as.numeric(sub_pub[[lfc_col]]))
      pub_bm  <- if (!is.na(bm_col)) suppressWarnings(as.numeric(sub_pub[[bm_col]])) else rep(NA_real_, length(common))
      pub_p   <- if (!is.na(p_col))  suppressWarnings(as.numeric(sub_pub[[p_col]]))  else rep(NA_real_, length(common))
      rep_bug_lfc <- as.numeric(res_bug[common, "log2FoldChange"])
      rep_fix_lfc <- as.numeric(res_fix[common, "log2FoldChange"])
      rep_bm      <- as.numeric(res_bug[common, "baseMean"])
      rep_p       <- as.numeric(res_bug[common, "pvalue"])
      pub_check <- list(
        n_pub_rows = nrow(pub_df),
        n_matched = length(common),
        gene_col_used = gcol,
        r_baseMean = round(cor(pub_bm, rep_bm, use = "complete.obs"), 6),
        r_lfc_vs_buggy = round(cor(pub_lfc, rep_bug_lfc, use = "complete.obs"), 6),
        r_lfc_vs_fixed = round(cor(pub_lfc, rep_fix_lfc, use = "complete.obs"), 6),
        median_abs_diff_lfc_buggy = round(median(abs(pub_lfc - rep_bug_lfc), na.rm = TRUE), 5),
        r_neglog10p = round(cor(-log10(pmax(pub_p, 1e-300)), -log10(pmax(rep_p, 1e-300)), use = "complete.obs"), 6),
        n_pub_genes_replaced = sum(replaced[common]),
        n_pub_genes_sig05_flipped = sum(sig05_flips[common]),
        n_pub_genes_delta_ge_05 = sum(delta[common] >= 0.5, na.rm = TRUE),
        n_pub_genes_delta_ge_10 = sum(delta[common] >= 1.0, na.rm = TRUE)
      )
      # Capture top published genes affected by Cook's replacement
      pub_aff <- common[replaced[common]]
      if (length(pub_aff) > 0) {
        ord_p <- pub_aff[order(-delta[pub_aff])]
        pub_sig_overlap <- lapply(head(ord_p, 20), function(g) {
          idx_p <- match(g, common)
          list(
            gene = g,
            pub_baseMean = round(pub_bm[idx_p], 2),
            pub_lfc = round(pub_lfc[idx_p], 5),
            pub_pvalue = signif(pub_p[idx_p], 4),
            rep_baseMean = round(as.numeric(res_bug[g, "baseMean"]), 2),
            rep_padj = signif(as.numeric(res_bug[g, "padj"]), 4),
            wald_lfc = signif(as.numeric(res_wald[g, "log2FoldChange"]), 6),
            bug_lfc = signif(as.numeric(res_bug[g, "log2FoldChange"]), 6),
            fix_lfc = signif(as.numeric(res_fix[g, "log2FoldChange"]), 6),
            abs_delta = signif(as.numeric(delta[g]), 6),
            flipped = isTRUE(flips[g]),
            voom_lfc = round(as.numeric(voom_lfc[g]), 4),
            wilcox_auc = round(as.numeric(wilcox_auc[g]), 4)
          )
        })
      }
    }
  }

  sig_idx <- which(sig05_flips)
  tot_idx <- which(flips)
  voom_sig_fixed <- sum(sign(voom_lfc[sig_idx]) == sign(res_fix$log2FoldChange[sig_idx]), na.rm = TRUE)
  voom_tot_fixed <- sum(sign(voom_lfc[tot_idx]) == sign(res_fix$log2FoldChange[tot_idx]), na.rm = TRUE)
  wilcox_sig_nz <- sum(wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_sig_fixed <- sum(wilcox_dir[sig_idx] == sign(res_fix$log2FoldChange[sig_idx]) & wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_tot_nz <- sum(wilcox_dir[tot_idx] != 0, na.rm = TRUE)
  wilcox_tot_fixed <- sum(wilcox_dir[tot_idx] == sign(res_fix$log2FoldChange[tot_idx]) & wilcox_dir[tot_idx] != 0, na.rm = TRUE)

  top_flips <- if (length(sig_idx) > 0) {
    ord <- sig_idx[order(-delta[sig_idx])]
    lapply(head(ord, 20), function(i) {
      g <- rownames(dds)[i]
      list(
        gene = g,
        baseMean = round(as.numeric(res_bug$baseMean[i]), 2),
        pvalue = signif(as.numeric(res_bug$pvalue[i]), 6),
        padj = signif(as.numeric(res_bug$padj[i]), 6),
        wald_lfc = signif(as.numeric(res_wald$log2FoldChange[i]), 6),
        bug_lfc = signif(as.numeric(res_bug$log2FoldChange[i]), 6),
        fix_lfc = signif(as.numeric(res_fix$log2FoldChange[i]), 6),
        abs_delta = signif(as.numeric(delta[i]), 6),
        voom_lfc = round(as.numeric(voom_lfc[i]), 4),
        wilcox_auc = round(as.numeric(wilcox_auc[i]), 4),
        voom_agrees_fix = sign(voom_lfc[i]) == sign(res_fix$log2FoldChange[i]),
        wilcox_agrees_fix = (wilcox_dir[i] != 0) && (wilcox_dir[i] == sign(res_fix$log2FoldChange[i]))
      )
    })
  } else list()

  out <- list(
    label = label,
    design = deparse(design_formula),
    coef = coef_name,
    n_samples = ncol(dds),
    n_group_num = n1,
    n_group_den = n0,
    n_genes_tested = nrow(dds),
    n_replaced = sum(replaced),
    n_sig05_total = sum(sig05),
    n_sig05_replaced = sum(sig05 & replaced),
    n_total_flips = sum(flips),
    n_sig_flips_005 = sum(sig05_flips),
    n_sig_flips_010 = sum(sig10_flips),
    n_sig_delta_ge_1 = sum(sig05 & (delta >= 1.0)),
    max_abs_delta_all = round(max(delta[ok], na.rm = TRUE), 4),
    max_abs_delta_sig = if (any(sig05)) round(max(delta[sig05], na.rm = TRUE), 4) else 0,
    voom_sig_fixed = voom_sig_fixed,
    voom_sig_total = length(sig_idx),
    voom_all_flips_fixed = voom_tot_fixed,
    voom_all_flips_total = length(tot_idx),
    wilcox_sig_fixed = wilcox_sig_fixed,
    wilcox_sig_total = wilcox_sig_nz,
    wilcox_all_flips_fixed = wilcox_tot_fixed,
    wilcox_all_flips_total = wilcox_tot_nz,
    published_crosscheck = pub_check,
    published_affected_genes = pub_sig_overlap,
    top_sig_flips = top_flips
  )

  cat(sprintf("[%s] nG=%d | rep=%d | sig05=%d (rep=%d) | tot_flips=%d | sig05_flips=%d | sig10_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom_sig=%d/%d | wilcox_sig=%d/%d\n",
              label, out$n_genes_tested, out$n_replaced, out$n_sig05_total, out$n_sig05_replaced,
              out$n_total_flips, out$n_sig_flips_005, out$n_sig_flips_010, out$n_sig_delta_ge_1,
              out$max_abs_delta_sig, out$voom_sig_fixed, out$voom_sig_total,
              out$wilcox_sig_fixed, out$wilcox_sig_total))
  out
}

res_bone <- run_contrast(~ sex + batch + age_bin + max_load_bin,
                         "max_load_bin_lo_vs_hi", "max_load_binlo",
                         "max_load_bin", "lo", "hi", pub_s6, "bone_strength_max_load_lo_vs_hi")

res_sex  <- run_contrast(~ batch + age_bin + sex,
                         "sex_M_vs_F", "sexM",
                         "sex", "M", "F", pub_s5, "sex_M_vs_F")

summary_obj <- list(
  pmcid = "PMC8184749",
  doi = "10.1038/s41467-021-23649-0",
  versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  bone_strength_max_load_lo_vs_hi = res_bone,
  sex_M_vs_F = res_sex
)

cat("\nJSON_SUMMARY_START\n")
cat(toJSON(summary_obj, auto_unbox = TRUE, pretty = TRUE, digits = NA))
cat("\nJSON_SUMMARY_END\n")
