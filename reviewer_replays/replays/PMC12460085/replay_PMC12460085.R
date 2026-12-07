#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12460085)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12460085
# ---------------------------------------------------------------------------
# Standalone replay script for PMC12460085
# Andrieu et al., Frontiers in Endocrinology (2025-09-11), DOI: 10.3389/fendo.2025.1576240
# "Dual specificity phosphatase 1 as a non-invasive circulating biomarker candidate in preeclampsia"
#
# Data: GEO GSE262147 (GSE262147_tablecounts_raw.csv.gz, GSE262147_tableannot.csv.gz,
#                      GSE262147_series_matrix.txt.gz)
# 53 samples:
#   V1 (blood at PE diagnosis): 10 PE vs 10 Control (T)
#   V2 (blood postpartum):      10 PE vs  8 Control (T)
#   BP (placental biopsy):       9 PE vs  6 Control (T)
#
# Replays all 4 unpaired designs explicitly labeled in Figure 2A:
#   1. PEvsTWithTimeAsCovariate: ~ time + group (N=53; 5/6 cells n>=7)
#   2. PEvsTForV1:               ~ group on V1  (10 PE vs 10 T)
#   3. PEvsTForV2:               ~ group on V2  (10 PE vs  8 T)
#   4. PEvsTForBP:               ~ group on BP  ( 9 PE vs  6 T)
# (The other 4 Figure 2A designs include Pair as covariate -> n=1 per pair-group cell -> immune.)
# Shrinkage: lfcShrink(..., type = "apeglm") as specified in Methods.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12460085")
geo_dir <- file.path(base_dir, "geo")
out_json <- file.path(base_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Parse GSE262147 series_matrix.txt.gz for exact sample mapping (D586Txxx -> PE/T, V1/V2/BP)
sm_lines <- readLines(gzfile(file.path(geo_dir, "GSE262147_series_matrix.txt.gz")))
parse_sm_row <- function(prefix) {
  ln <- sm_lines[startsWith(sm_lines, paste0(prefix, "\t"))][1]
  vals <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}

coldata_all <- data.frame(
  gsm = parse_sm_row("!Sample_geo_accession"),
  sample_id = parse_sm_row("!Sample_description"),
  title = parse_sm_row("!Sample_title"),
  stringsAsFactors = FALSE
)
coldata_all$group <- ifelse(grepl("^PE_", coldata_all$title), "PE", "T")
coldata_all$time <- sub("^.*_(V1|V2|BP)$", "\\1", coldata_all$title)
coldata_all$patient <- sub("^(PE|T)_([0-9]+)(bis)?_(V1|V2|BP)$", "\\1_\\2", coldata_all$title)
coldata_all$group <- factor(coldata_all$group, levels = c("T", "PE"))
coldata_all$time <- factor(coldata_all$time, levels = c("V1", "BP", "V2"))
rownames(coldata_all) <- coldata_all$sample_id

cat("Sample counts by time x group:\n")
print(table(coldata_all$time, coldata_all$group))

# 2. Load raw integer counts and gene annotations
cnt_df <- read.csv(file.path(geo_dir, "GSE262147_tablecounts_raw.csv.gz"),
                   row.names = 1, check.names = FALSE)
annot_df <- read.csv(file.path(geo_dir, "GSE262147_tableannot.csv.gz"),
                     row.names = 1, stringsAsFactors = FALSE)
stopifnot(identical(rownames(cnt_df), annot_df$gene_id))
gene_sym_map <- setNames(annot_df$gene_name, annot_df$gene_id)

stopifnot(all(coldata_all$sample_id %in% colnames(cnt_df)))
cnt_mat <- as.matrix(cnt_df[, coldata_all$sample_id, drop = FALSE])
storage.mode(cnt_mat) <- "integer"
cat("Loaded counts:", nrow(cnt_mat), "genes x", ncol(cnt_mat), "samples\n")

# 25-gene PE signature from Supplementary Table S2
pe_sig25 <- c(
  "ARMC12", "ANG", "FSTL1", "DUSP1", "FN1", "FLT1", "NRP1", "GRB10",
  "ITGA2B", "THBS1", "SDK1", "EPCAM",
  "IRS2", "STAG3", "MIR25", "ESRG", "GPER1", "PER1", "BIN2",
  "CD163", "TNFRSF21",
  "TCN2", "SPAG6", "A2M", "ADAMTS2"
)

run_design_audit <- function(counts_sub, col_sub, design_formula, label,
                             prefilter = "nonzero", wilcox_strata_col = NULL) {
  cat("\n============================================================\n")
  cat("Design:", label, "| Formula:", deparse(design_formula),
      "| N =", ncol(counts_sub), "(PE =", sum(col_sub$group == "PE"),
      ", T =", sum(col_sub$group == "T"), ")\n")

  if (prefilter == "rowMeans_ge_1") {
    keep <- rowMeans(counts_sub) >= 1
  } else if (prefilter == "nonzero") {
    keep <- rowSums(counts_sub) > 0
  } else if (prefilter == "ge10_3") {
    keep <- rowSums(counts_sub >= 10) >= 3
  } else {
    keep <- rep(TRUE, nrow(counts_sub))
  }
  counts_sub <- counts_sub[keep, , drop = FALSE]
  cat("Genes after prefilter (", prefilter, "):", nrow(counts_sub), "\n")
  flush.console()

  dds <- DESeqDataSetFromMatrix(
    countData = counts_sub,
    colData   = col_sub,
    design    = design_formula
  )
  dds <- DESeq(dds)

  coef_name <- "group_PE_vs_T"
  stopifnot(coef_name %in% resultsNames(dds))
  cat("sum(dds$replaceable):", sum(dds$replaceable),
      "| replaceCounts present:", "replaceCounts" %in% assayNames(dds), "\n")

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom comparator
  mm <- model.matrix(design_formula, data = col_sub)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "groupPE", number = Inf, sort.by = "none")

  norm_counts <- counts(dds, normalized = TRUE)
  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  case_mask <- col_sub$group == "PE"
  ctrl_mask <- col_sub$group == "T"

  replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace

  df <- data.frame(
    gene_id = rownames(dds),
    gene_symbol = unname(gene_sym_map[rownames(dds)]),
    baseMean = res_mle$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue = res_mle$pvalue,
    padj = res_mle$padj,
    is_replaced = replaced_flag,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05

  # Check paper Fig 2 thresholds (padj < 0.05, |LFC| > 0.1)
  n_up_bug <- sum(df$sig05 & df$buggy_lfc > 0.1, na.rm = TRUE)
  n_dn_bug <- sum(df$sig05 & df$buggy_lfc < -0.1, na.rm = TRUE)
  n_up_fix <- sum(df$sig05 & df$fixed_lfc > 0.1, na.rm = TRUE)
  n_dn_fix <- sum(df$sig05 & df$fixed_lfc < -0.1, na.rm = TRUE)
  n_sig05_total <- sum(df$sig05)

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("n_tested=%d | n_sig05=%d (bug up=%d/dn=%d, fix up=%d/dn=%d) | n_replaced=%d | total_flips=%d | sig05_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              n_tested, n_sig05_total, n_up_bug, n_dn_bug, n_up_fix, n_dn_fix,
              n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1,
              max_abs_delta_sig, max_abs_delta_all))

  # Stratified or pooled Wilcoxon AUC on counts(dds, normalized = TRUE)
  calc_auc_gene <- function(g) {
    if (is.null(wilcox_strata_col)) {
      return(calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask]))
    } else {
      # Weighted average of within-stratum Wilcoxon AUCs (van Elteren)
      strata <- unique(col_sub[[wilcox_strata_col]])
      aucs <- numeric(0)
      wts <- numeric(0)
      for (st in strata) {
        m1 <- col_sub[[wilcox_strata_col]] == st & case_mask
        m0 <- col_sub[[wilcox_strata_col]] == st & ctrl_mask
        if (sum(m1) > 0 && sum(m0) > 0) {
          aucs <- c(aucs, calc_wilcox_auc(norm_counts[g, m1], norm_counts[g, m0]))
          wts <- c(wts, sum(m1) * sum(m0))
        }
      }
      return(sum(aucs * wts) / sum(wts))
    }
  }

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, calc_auc_gene)
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$in_pe_sig25 <- sub_df$gene_symbol %in% pe_sig25
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
  top_shifts_df <- add_details(head(df[df$sig05 & df$is_replaced, ][order(-df$abs_delta[df$sig05 & df$is_replaced]), ], 15))

  if (nrow(sig_flips_df) > 0) {
    cat("\n--- SIGNIFICANT (padj < 0.05) SIGN FLIPS ---\n")
    print(sig_flips_df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced", "in_pe_sig25")])
  } else if (nrow(top_shifts_df) > 0) {
    cat("\n--- TOP SIGNIFICANT (padj < 0.05) REPLACED SHIFTS ---\n")
    print(head(top_shifts_df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "n_samples_replaced", "in_pe_sig25")], 10))
  }

  # Check 25-gene PE signature
  sig25_sub <- df[df$gene_symbol %in% pe_sig25, ]
  n_sig25_sig <- sum(sig25_sub$sig05)
  n_sig25_rep <- sum(sig25_sub$is_replaced)
  n_sig25_flip <- sum(sig25_sub$sign_flip)
  cat(sprintf("25-gene PE signature check: %d/25 sig05, %d replaced, %d flipped\n",
              n_sig25_sig, n_sig25_rep, n_sig25_flip))
  if (n_sig25_rep > 0) {
    print(sig25_sub[sig25_sub$is_replaced, c("gene_symbol", "buggy_lfc", "fixed_lfc", "padj", "delta_lfc", "sign_flip")])
  }

  list(
    label = label,
    formula = deparse(design_formula),
    n_samples = ncol(counts_sub),
    n_pe = sum(col_sub$group == "PE"),
    n_ctrl = sum(col_sub$group == "T"),
    replaceable_samples = sum(dds$replaceable),
    n_genes_input = nrow(counts_sub),
    n_genes_tested = n_tested,
    n_sig05_total = n_sig05_total,
    n_up_bug_01 = n_up_bug,
    n_dn_bug_01 = n_dn_bug,
    n_up_fix_01 = n_up_fix,
    n_dn_fix_01 = n_dn_fix,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    voom_agree = sprintf("%d/%d", sum(sig_flips_df$voom_agrees_fixed), nrow(sig_flips_df)),
    wilcox_agree = sprintf("%d/%d", sum(sig_flips_df$auc_agrees_fixed), nrow(sig_flips_df)),
    pe_sig25_sig05 = n_sig25_sig,
    pe_sig25_replaced = n_sig25_rep,
    sig_flips = sig_flips_df,
    top_sig_shifts = top_shifts_df
  )
}

results_list <- list()

# 1. PEvsTWithTimeAsCovariate: ~ time + group (N=53; rowMeans >= 1 gives exact 23,919 genes matching Fig 1B)
results_list[["PEvsTWithTimeAsCovariate"]] <- run_design_audit(
  cnt_mat, coldata_all, ~ time + group, "PEvsTWithTimeAsCovariate",
  prefilter = "rowMeans_ge_1", wilcox_strata_col = "time"
)

# 2. PEvsTForV1: ~ group on V1 (10 PE vs 10 T)
v1_idx <- coldata_all$time == "V1"
results_list[["PEvsTForV1"]] <- run_design_audit(
  cnt_mat[, v1_idx, drop = FALSE], droplevels(coldata_all[v1_idx, ]),
  ~ group, "PEvsTForV1", prefilter = "rowMeans_ge_1"
)

# 3. PEvsTForV2: ~ group on V2 (10 PE vs 8 T)
v2_idx <- coldata_all$time == "V2"
results_list[["PEvsTForV2"]] <- run_design_audit(
  cnt_mat[, v2_idx, drop = FALSE], droplevels(coldata_all[v2_idx, ]),
  ~ group, "PEvsTForV2", prefilter = "rowMeans_ge_1"
)

# 4. PEvsTForBP: ~ group on BP (9 PE vs 6 T)
bp_idx <- coldata_all$time == "BP"
results_list[["PEvsTForBP"]] <- run_design_audit(
  cnt_mat[, bp_idx, drop = FALSE], droplevels(coldata_all[bp_idx, ]),
  ~ group, "PEvsTForBP", prefilter = "rowMeans_ge_1"
)

# Check union of sig05 genes across these 4 designs
cat("\nDone all 4 unpaired designs.\n")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(results_list, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote", out_json, "\n")
