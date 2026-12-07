#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11333293)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11333293
# ---------------------------------------------------------------------------
# Standalone replay for PMC11333293 (Nature Aging, 2024-06-07; DOI: 10.1038/s43587-024-00635-x)
# Paper: "A mild increase in nutrient signaling to mTORC1 in mice leads to parenchymal damage,
#         myeloid inflammation and shortened lifespan"
# Dataset: NCBI GEO GSE255864 (NIA kidney aging cohort: 20 WT mice = 10 young [4mo: 5M+5F] vs
#          10 old [25mo: 5M+5F]; raw featureCounts files from GSE255864_RAW.tar).
# Methods ("Gene expression profiling of kidneys from NIA cohort"):
#   - Filter: genes with count > 10 in at least 10 samples (rowSums(cnt > 10) >= 10)
#   - DESeq2 v1.40.2 + lfcShrink(..., type = "apeglm") ("used for visualization and ranking")
# Note on design ambiguity:
#   - GSE255864 deposits 20 samples (5M+5F young vs 5M+5F old) with filter ">= 10 samples > 10"
#     (exact size of one age group n=10) and no mention of sex covariate in Methods or GEO.
#   - Extended Data Fig. 3b caption mentions "24-month-old wt (n = 5) versus 2-month-old (n = 5)",
#     suggesting either male-only (5v5) or sex-adjusted (~ sex + age, 4 cells of n=5) vs sex-pooled (~ age, 10v10).
#   This script evaluates ALL FOUR specifications:
#     1) Sex-pooled ~ age (10 old vs 10 young, all 20 samples, minReplicatesForReplace=7 triggers!)
#     2) Sex-adjusted ~ sex + age (20 samples, 4 cells of n=5 -> 0 replaceable)
#     3) Male-only ~ age (5 old vs 5 young -> 0 replaceable)
#     4) Female-only ~ age (5 old vs 5 young -> 0 replaceable)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11333293")
raw_dir  <- file.path(data_dir, "raw_255864")
out_json <- file.path(data_dir, "replay_result.json")

# Load ENSMUSG -> Symbol mapping
sym_df <- read.delim(file.path(data_dir, "ensmusg_to_symbol.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
sym_map <- setNames(sym_df$symbol, sym_df$ensembl_id)

# Exact sample metadata verified from GSE255864_series_matrix.txt.gz
meta_all <- data.frame(
  gsm = c(
    "GSM8081834","GSM8081835","GSM8081836","GSM8081837","GSM8081838",
    "GSM8081839","GSM8081840","GSM8081841","GSM8081842","GSM8081843",
    "GSM8081844","GSM8081845","GSM8081846","GSM8081847","GSM8081848",
    "GSM8081849","GSM8081850","GSM8081851","GSM8081852","GSM8081853"
  ),
  file = c(
    "GSM8081834_RdC1_1.txt.gz","GSM8081835_RdC1_2.txt.gz","GSM8081836_RdC1_25.txt.gz","GSM8081837_RdC1_26.txt.gz","GSM8081838_RdC1_27.txt.gz",
    "GSM8081839_RdC1_5.txt.gz","GSM8081840_RdC1_6.txt.gz","GSM8081841_RdC1_30.txt.gz","GSM8081842_RdC1_50.txt.gz","GSM8081843_RdC1_51.txt.gz",
    "GSM8081844_RdC1_9.txt.gz","GSM8081845_RdC1_10.txt.gz","GSM8081846_RdC1_33.txt.gz","GSM8081847_RdC1_34.txt.gz","GSM8081848_RdC1_53.txt.gz",
    "GSM8081849_RdC1_13.txt.gz","GSM8081850_RdC1_14.txt.gz","GSM8081851_RdC1_37.txt.gz","GSM8081852_RdC1_38.txt.gz","GSM8081853_RdC1_55.txt.gz"
  ),
  age = factor(c(rep("young", 10), rep("old", 10)), levels = c("young", "old")),
  sex = factor(c(rep("Male", 5), rep("Female", 5), rep("Male", 5), rep("Female", 5)), levels = c("Female", "Male")),
  stringsAsFactors = FALSE
)
rownames(meta_all) <- meta_all$gsm

# Read and assemble 20-sample integer count matrix
cnt_list <- lapply(seq_len(nrow(meta_all)), function(i) {
  df <- read.delim(gzfile(file.path(raw_dir, meta_all$file[i])), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  setNames(as.integer(df[[2]]), df[[1]])
})
gene_ids <- names(cnt_list[[1]])
for (k in seq_along(cnt_list)) stopifnot(identical(names(cnt_list[[k]]), gene_ids))
cnt_all <- do.call(cbind, cnt_list)
colnames(cnt_all) <- meta_all$gsm
rownames(cnt_all) <- gene_ids
storage.mode(cnt_all) <- "integer"

cat(sprintf("PMC11333293 GSE255864 assembled: %d genes x %d samples\n", nrow(cnt_all), ncol(cnt_all)))

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_model <- function(label, sub_idx, design_formula, filter_min_samples = 10L) {
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("Model: %s (design=%s, filter >= %d samples > 10)\n", label, deparse(design_formula), filter_min_samples))
  cat(sprintf("====================================================================\n"))
  cnt <- cnt_all[, sub_idx, drop = FALSE]
  meta <- droplevels(meta_all[sub_idx, , drop = FALSE])
  keep <- rowSums(cnt > 10L) >= filter_min_samples
  cnt_f <- cnt[keep, , drop = FALSE]
  cat(sprintf("Samples=%d | Genes after filter=%d / %d\n", ncol(cnt_f), nrow(cnt_f), nrow(cnt)))

  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "age_old_vs_young"
  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Independent comparators: limma-voom and Wilcoxon AUC
  mm <- model.matrix(design_formula, data = meta)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "ageold", number = Inf, sort.by = "none")
  voom_lfc <- voom_tt[rownames(dds), "logFC"]
  voom_padj <- voom_tt[rownames(dds), "adj.P.Val"]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(meta$age == "old")
  idx_neg <- which(meta$age == "young")

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  g_sym <- unname(sym_map[rownames(dds)])
  g_sym[is.na(g_sym)] <- rownames(dds)[is.na(g_sym)]

  df <- data.frame(
    gene_id     = rownames(dds),
    gene_symbol = g_sym,
    baseMean    = res_wald$baseMean,
    mle_lfc     = res_wald$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfc   = res_fix$log2FoldChange,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue      = res_wald$pvalue,
    padj        = res_wald$padj,
    is_replaced = is_rep,
    voom_lfc    = voom_lfc,
    voom_padj   = voom_padj,
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_replaced        <- sum(df$is_replaced)
  n_total_flips     <- sum(df$sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df    <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
  sig_replaced_df <- add_details(df[df$sig05 & df$is_replaced, , drop = FALSE][order(-df$abs_delta[df$sig05 & df$is_replaced]), , drop = FALSE])

  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  classification <- if (sum(dds$replaceable) == 0L) {
    "IMMUNE_CONFIRMED"
  } else if (n_replaced == 0L) {
    "REPLAYED_ZERO_REPLACED"
  } else if (n_sig_flips > 0L) {
    "REPLAYED_SIG_FLIP"
  } else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
    "REPLAYED_SHIFT_ONLY"
  } else {
    "REPLAYED_NEARMISS"
  }

  cat(sprintf("Classification: %s\n", classification))
  cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_replaced=%d | n_sig_replaced=%d\n",
              sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced, nrow(sig_replaced_df)))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("limma-voom agrees with fixed (sig flips): %d/%d | Wilcoxon AUC agrees with fixed: %d/%d\n",
              voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))

  if (nrow(sig_flips_df) > 0) {
    cat("\nSignificant sign flips (padj < 0.05):\n")
    print(head(sig_flips_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 20))
  }
  if (nrow(sig_replaced_df) > 0) {
    cat("\nTop significant Cook-replaced genes:\n")
    print(head(sig_replaced_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","sig_flip","voom_lfc","wilcox_auc","n_samples_replaced")], 15))
  }

  # Save ranked LFC table for GSEA comparison against Figure 3D
  write.table(
    df[, c("gene_id", "gene_symbol", "buggy_lfc", "fixed_lfc", "mle_lfc", "pvalue", "padj")],
    file = file.path(data_dir, sprintf("de_%s.tsv", label)),
    sep = "\t", quote = FALSE, row.names = FALSE
  )

  list(
    model = label,
    design_formula = deparse(design_formula),
    filter_min_samples = filter_min_samples,
    classification = classification,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(dds$replaceable),
    n_genes_input = nrow(dds),
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
    n_replaced = n_replaced,
    n_sig_replaced = nrow(sig_replaced_df),
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_sig_flips = voom_agree_n,
    wilcox_agree_sig_flips = wilcox_agree_n,
    sig_flips = sig_flips_df,
    top_sig_replaced = head(sig_replaced_df, 20)
  )
}

res_pooled <- run_model("sex_pooled_10v10", seq_len(20), ~ age, 10L)
res_sexadj <- run_model("sex_adjusted_20",  seq_len(20), ~ sex + age, 10L)
res_male   <- run_model("male_only_5v5",    which(meta_all$sex == "Male"), ~ age, 10L)
res_female <- run_model("female_only_5v5",  which(meta_all$sex == "Female"), ~ age, 10L)

out_obj <- list(
  pmcid = "PMC11333293",
  dataset = "GSE255864",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  models = list(
    sex_pooled_10v10 = res_pooled,
    sex_adjusted_20  = res_sexadj,
    male_only_5v5    = res_male,
    female_only_5v5  = res_female
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON:", out_json, "\n")
