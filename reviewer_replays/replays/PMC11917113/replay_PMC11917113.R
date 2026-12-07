#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11917113)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11917113
# ---------------------------------------------------------------------------
# Standalone replay script for PMC11917113
# Haynes et al., Protein Science (2025-03-18), DOI: 10.1002/pro.70088
# "High-throughput amino acid-level characterization of the interactions of
#  plasminogen activator inhibitor-1 with variably divergent proteases"
#
# Primary source: author GitHub https://github.com/hayneslm/PAI-1_and_divergent_proteases
#   - Code: #1_DESeq2.R (lines 41-87), #2_Compare_DESeq2_results.R, #4_DMSheatmaps.R
#   - Raw integer counts: counts_trimmed copy/amp1_counts.txt .. amp12_counts.txt
#
# Design: ~ condition (ref = "Input"), fitType = "parametric", 29 samples:
#   Input (n = 11), uPA (n = 11), FXIIa (n = 4), TMPRSS2 (n = 3)
# Contrasts (all 3 passed to lfcShrink(dds, coef = condition, type = "apeglm")):
#   1. condition_uPA_vs_Input      (11 vs 11)
#   2. condition_FXIIa_vs_Input    (4 vs 11)
#   3. condition_TMPRSS2_vs_Input  (3 vs 11)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11917113")
repo_dir <- file.path(base_dir, "repo")
cnt_dir  <- file.path(repo_dir, "counts_trimmed copy")
out_json <- file.path(base_dir, "replay_output.json")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# 1. Load raw integer counts identically to author #1_DESeq2.R lines 41-53
all_amp_list <- lapply(1:12, function(i) {
  df <- read.delim(
    file.path(cnt_dir, paste0("amp", i, "_counts.txt")),
    header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE
  )
  rownames(df) <- df$rowname
  df$rowname <- NULL
  df
})
all_amp_df <- do.call(rbind, all_amp_list)
countData <- as.matrix(all_amp_df)
storage.mode(countData) <- "integer"

# Cross-check against all_amplicon_data.txt in repo
all_amp_file <- read.delim(
  file.path(cnt_dir, "all_amplicon_data.txt"),
  header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE
)
rownames(all_amp_file) <- all_amp_file$rowname
all_amp_file$rowname <- NULL
all_amp_mat <- as.matrix(all_amp_file)
storage.mode(all_amp_mat) <- "integer"
cat("rbind(amp1..12) identical to all_amplicon_data.txt:", identical(countData, all_amp_mat), "\n")
cat("Loaded count matrix:", nrow(countData), "variants x", ncol(countData), "samples\n")

# 2. Exact colData from #1_DESeq2.R lines 55-60
colData <- data.frame(
  condition = factor(c(
    "Input", "Input", "Input", "Input", "uPA", "uPA", "uPA", "uPA",
    "FXIIa", "FXIIa", "FXIIa", "FXIIa", "uPA", "Input",
    "uPA", "uPA", "Input", "Input", "uPA",
    "Input",
    "Input", "TMPRSS2", "uPA", "Input", "TMPRSS2", "uPA", "Input",
    "TMPRSS2", "uPA"
  )),
  row.names = colnames(countData)
)
cat("Sample counts by condition:\n")
print(table(colData$condition))

# 3. Fit DESeq2 model identically to #1_DESeq2.R lines 64-66
dds <- DESeqDataSetFromMatrix(
  countData = countData,
  colData   = colData,
  design    = ~ condition
)
dds$condition <- relevel(dds$condition, ref = "Input")
dds <- DESeq(dds, fitType = "parametric")

cat("sum(dds$replaceable):", sum(dds$replaceable),
    "| replaceCounts present:", "replaceCounts" %in% assayNames(dds), "\n")
replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
cat("Total variants with Cook's replacement:", sum(replaced_flag), "/", nrow(dds), "\n")

# Fixed DESeqDataSet with replaced counts swapped into counts assay
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

# Verify variant classification identical to #2_Compare_DESeq2_results.R
classify_variant <- function(v) {
  aa  <- sub("^([A-Z])[0-9]+.*$", "\\1", v)
  mut <- sub("^[A-Z][0-9]+([A-Z])$", "\\1", v)
  ifelse(aa == mut, "wt",
         ifelse(mut == "X", "nonsense",
                ifelse(mut == "B", "amber", "missense")))
}
var_type <- classify_variant(rownames(dds))
cat("Variant types:\n")
print(table(var_type))

# limma-voom comparator on full ~ condition design (using releveled colData(dds))
mm <- model.matrix(~ condition, data = as.data.frame(colData(dds)))
v <- voom(counts(dds), mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))

norm_counts <- counts(dds, normalized = TRUE)
raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c

# Inspect all 3 contrasts from resultsNames(dds)[2:4]
coef_names <- resultsNames(dds)[2:4]
cat("Contrasts:", paste(coef_names, collapse = ", "), "\n")

contrast_results <- list()

for (coef_name in coef_names) {
  target_grp <- sub("^condition_(.*)_vs_Input$", "\\1", coef_name)
  voom_coef  <- paste0("condition", target_grp)
  stopifnot(voom_coef %in% colnames(mm))

  cat("\n============================================================\n")
  cat("Contrast:", coef_name, "(", target_grp, "n =", sum(colData$condition == target_grp),
      "vs Input n =", sum(colData$condition == "Input"), ")\n")

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  voom_tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")

  df <- data.frame(
    variant     = rownames(dds),
    var_type    = var_type,
    baseMean    = res_mle$baseMean,
    mle_lfc     = res_mle$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    fixed_lfc   = res_fix$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue      = res_mle$pvalue,
    padj        = res_mle$padj,
    is_replaced = replaced_flag,
    voom_lfc    = voom_tt[rownames(dds), "logFC"],
    voom_padj   = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05     <- !is.na(df$padj) & df$padj < 0.05
  df$sig10     <- !is.na(df$padj) & df$padj < 0.1
  # Paper's exact Figure 2 heatmap filter (#4_DMSheatmaps.R: baseMean >= 50)
  # and Figure/table filtered export (#2_Compare_DESeq2_results.R: padj < 0.1, baseMean > 50, missense)
  df$paper_hm_filt  <- !is.na(df$padj) & df$baseMean >= 50
  df$paper_sig_filt <- df$sig10 & df$baseMean > 50 & df$var_type == "missense"

  # Compute Wilcoxon AUC on counts(dds, normalized = TRUE) for sign-flipped or large-delta variants
  case_mask <- colData$condition == target_grp
  ctrl_mask <- colData$condition == "Input"

  sig_flips_df <- df[df$sig05 & df$sign_flip, , drop = FALSE]
  paper_sig_flips_df <- df[df$paper_sig_filt & df$sign_flip, , drop = FALSE]
  paper_hm_flips_df  <- df[df$paper_hm_filt & df$sign_flip, , drop = FALSE]

  # Helper to annotate flipped rows with Wilcoxon AUC & raw/replaced max counts
  annotate_flips <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- vapply(sub_df$variant, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    }, numeric(1))
    sub_df$voom_agrees_with <- ifelse(
      sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc), "fixed",
      ifelse(sign(sub_df$voom_lfc) == sign(sub_df$buggy_lfc), "buggy", "tie")
    )
    sub_df$wilcox_agrees_with <- ifelse(
      (sub_df$wilcox_auc > 0.5 & sub_df$fixed_lfc > 0) | (sub_df$wilcox_auc < 0.5 & sub_df$fixed_lfc < 0),
      "fixed",
      ifelse(
        (sub_df$wilcox_auc > 0.5 & sub_df$buggy_lfc > 0) | (sub_df$wilcox_auc < 0.5 & sub_df$buggy_lfc < 0),
        "buggy", "tie"
      )
    )
    sub_df$n_cells_replaced <- vapply(sub_df$variant, function(g) {
      sum(raw_c[g, ] != rep_c[g, ])
    }, integer(1))
    sub_df$max_raw_count <- vapply(sub_df$variant, function(g) max(raw_c[g, ]), numeric(1))
    sub_df$max_rep_count <- vapply(sub_df$variant, function(g) max(rep_c[g, ]), numeric(1))
    sub_df[order(-sub_df$abs_delta), , drop = FALSE]
  }

  sig_flips_df       <- annotate_flips(sig_flips_df)
  paper_sig_flips_df <- annotate_flips(paper_sig_flips_df)

  n_tested        <- sum(!is.na(df$pvalue))
  n_padj_non_na   <- sum(!is.na(df$padj))
  n_rep           <- sum(df$is_replaced)
  n_total_flips   <- sum(df$sign_flip)
  n_sig_flips     <- nrow(sig_flips_df)
  n_sig_d1        <- sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE)
  n_sig_d05       <- sum(df$sig05 & df$abs_delta >= 0.5, na.rm = TRUE)
  sig_df          <- df[df$sig05, , drop = FALSE]
  max_abs_d_sig   <- if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0
  max_abs_d_all   <- max(df$abs_delta, na.rm = TRUE)

  voom_fixed_n    <- sum(sig_flips_df$voom_agrees_with == "fixed")
  voom_buggy_n    <- sum(sig_flips_df$voom_agrees_with == "buggy")
  wilcox_fixed_n  <- sum(sig_flips_df$wilcox_agrees_with == "fixed")
  wilcox_buggy_n  <- sum(sig_flips_df$wilcox_agrees_with == "buggy")
  wilcox_tie_n    <- sum(sig_flips_df$wilcox_agrees_with == "tie")

  cat(sprintf("n_tested=%d (padj non-NA=%d) | n_replaced=%d | total_flips=%d | sig_flips(padj<0.05)=%d\n",
              n_tested, n_padj_non_na, n_rep, n_total_flips, n_sig_flips))
  cat(sprintf("n_sig_delta_ge_1=%d | n_sig_delta_ge_0.5=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_sig_d1, n_sig_d05, max_abs_d_sig, max_abs_d_all))
  cat(sprintf("Paper filters: paper_hm_flips(baseMean>=50)=%d | paper_sig_flips(padj<0.1, baseMean>50, missense)=%d\n",
              nrow(paper_hm_flips_df), nrow(paper_sig_flips_df)))
  cat(sprintf("Comparators on sig_flips: limma-voom agrees fixed=%d, buggy=%d | Wilcoxon AUC agrees fixed=%d, buggy=%d, tie=%d\n",
              voom_fixed_n, voom_buggy_n, wilcox_fixed_n, wilcox_buggy_n, wilcox_tie_n))

  if (nrow(sig_flips_df) > 0) {
    cat("Top sig_flips (padj<0.05):\n")
    print(head(sig_flips_df[, c("variant", "var_type", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "voom_agrees_with", "wilcox_agrees_with")], 15))
  }
  if (nrow(paper_sig_flips_df) > 0) {
    cat("Top paper_sig_flips (padj<0.1 & baseMean>50 & missense):\n")
    print(head(paper_sig_flips_df[, c("variant", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "voom_lfc", "wilcox_auc", "voom_agrees_with", "wilcox_agrees_with")], 15))
  }

  # Also print top delta among significant genes
  if (nrow(sig_df) > 0) {
    top_d <- sig_df[order(-sig_df$abs_delta), , drop = FALSE]
    cat("Top 10 |delta_lfc| among padj<0.05:\n")
    print(head(top_d[, c("variant", "var_type", "baseMean", "mle_lfc", "buggy_lfc", "fixed_lfc", "delta_lfc", "padj", "sign_flip")], 10))
  }

  contrast_results[[coef_name]] <- list(
    coef = coef_name,
    target_group = target_grp,
    n_target = sum(colData$condition == target_grp),
    n_ref_input = sum(colData$condition == "Input"),
    n_variants_total = nrow(dds),
    n_genes_tested = n_tested,
    n_padj_non_na = n_padj_non_na,
    n_replaced = n_rep,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_d1,
    n_sig_delta_ge_0.5 = n_sig_d05,
    max_abs_delta_sig = round(max_abs_d_sig, 6),
    max_abs_delta_all = round(max_abs_d_all, 6),
    n_paper_hm_flips_baseMean_ge_50 = nrow(paper_hm_flips_df),
    n_paper_sig_flips_padj01_bm50_missense = nrow(paper_sig_flips_df),
    limma_voom_agreement = list(
      fixed = voom_fixed_n,
      buggy = voom_buggy_n,
      total_sig_flips = n_sig_flips
    ),
    wilcoxon_auc_agreement = list(
      fixed = wilcox_fixed_n,
      buggy = wilcox_buggy_n,
      tie = wilcox_tie_n,
      total_sig_flips = n_sig_flips
    ),
    sig_flip_variants = if (nrow(sig_flips_df) > 0) head(sig_flips_df, 30) else list(),
    paper_sig_flip_variants = if (nrow(paper_sig_flips_df) > 0) head(paper_sig_flips_df, 30) else list()
  )
}

# Check missense representation matching paper claim ("5688 (79%) are represented in the I91L variant library")
n_missense_total <- sum(var_type == "missense")
n_missense_nonzero <- sum(var_type == "missense" & rowSums(countData[, colData$condition == "Input"]) > 0)
cat("\nPaper cross-check: missense rows =", n_missense_total,
    "| Input > 0 missense =", n_missense_nonzero, "\n")

out_obj <- list(
  pmcid = "PMC11917113",
  doi = "10.1002/pro.70088",
  design = "~ condition",
  fitType = "parametric",
  shrinkage = "apeglm",
  sample_counts = as.list(table(colData$condition)),
  n_variants_matrix = nrow(countData),
  n_replaced_global = sum(replaced_flag),
  contrasts = contrast_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay output to:", out_json, "\n")
