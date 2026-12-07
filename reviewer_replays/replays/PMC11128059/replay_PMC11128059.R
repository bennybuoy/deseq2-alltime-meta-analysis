#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11128059)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11128059
# ---------------------------------------------------------------------------
# Standalone replay for PMC11128059 (Human Reproduction Open, 2024-05-22; DOI: 10.1093/hropen/hoae028)
# Paper: "Effects of chemical in vitro activation versus fragmentation on human ovarian tissue
#         and follicle growth in culture"
# Dataset: NCBI GEO GSE234765 (GSE234765_raw_count.txt.gz: 27 raw featureCounts samples from 11 women;
#          after removing QC outlier HOV1.H1 as in author GitHub tialiv/IVA_project:
#          26 samples -> Fresh_No n=10, Cultured_No [Frag] n=6, Cultured_Yes [Frag+cIVA] n=10)
# Author GitHub code:
#   1) code/DESeq2_fresh_vs_culture_IVA_included replicates removed.Rmd:
#      - keep <- rowSums(counts(dds) > 1) >= 7
#      - design = ~ cultures (unpaired 3-level categorical: Fresh_No=10, Cultured_No=6, Cultured_Yes=10)
#      - dds <- DESeq(dds)
#      - dds$cultures <- relevel(dds$cultures, ref = "Fresh_No")
#      - dds <- nbinomWaldTest(dds, maxit = 1000)
#      - lfcShrink(dds, coef = "cultures_Cultured_Yes_vs_Fresh_No", type = "apeglm")
#      - lfcShrink(dds, coef = "cultures_Cultured_No_vs_Fresh_No",  type = "apeglm")
#      Published DEG counts (FDR < 0.001): 3,119 (Frag+cIVA vs Fresh) and 2,900 (Frag vs Fresh).
#   2) code/DEseq2_analysis_activator_replicates_removed.Rmd:
#      - Cultured subset (16 samples: LN221+Frag=3, Matrigel+Frag=3, LN221+IVA=4, Matrigel+IVA=6)
#      - design = ~ Culture + Activator (max design cell n = 6 < 7 -> 0 replaceable samples)
#      Published DEG count (FDR < 0.1): 164 (Frag+cIVA vs Frag).

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11128059")
out_json <- file.path(data_dir, "replay_result.json")

sym_df <- read.delim(file.path(data_dir, "ensg_to_symbol.tsv"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
sym_map <- setNames(sym_df$symbol, sym_df$ensembl_id)

raw_df <- read.delim(
  gzfile(file.path(data_dir, "GSE234765_raw_count.txt.gz")),
  header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE
)
gene_ids <- as.character(raw_df[[1]])
cnt_all <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(cnt_all) <- gene_ids
cnt_all[is.na(cnt_all)] <- 0L
storage.mode(cnt_all) <- "integer"

# Exact sample metadata verified from GSE234765_series_matrix.txt.gz
meta_all <- data.frame(
  Sample = c(
    "HOV1.B1","HOV1.B3","HOV1.B4","HOV1.B5","HOV1.B6",
    "HOV1.C1","HOV1.C2","HOV1.C3","HOV1.C4","HOV1.C5","HOV1.C6",
    "HOV1.D1","HOV1.D2","HOV1.D3","HOV1.D4","HOV1.D5",
    "HOV1.F1","HOV1.F2","HOV1.F3",
    "HOV1.G1","HOV1.G2","HOV1.G3","HOV1.G6",
    "HOV1.H1","HOV1.H2","HOV1.H3","HOV1.H5"
  ),
  Patient = c(
    "P1","P3","P4","P5","P6",
    "P1","P2","P3","P4","P5","P6",
    "P1","P2","P3","P4","P7",
    "P8","P9","P10",
    "P8","P9","P10","P11",
    "P8","P9","P10","P2"
  ),
  Culture = c(
    "LN221","LN221","LN221","Matrigel","Matrigel",
    "Matrigel","Matrigel","Matrigel","Matrigel","Fresh","Fresh",
    "Fresh","Fresh","Fresh","Fresh","Fresh",
    "LN221","LN221","LN221",
    "Matrigel","Matrigel","Matrigel","Fresh",
    "Fresh","Fresh","Fresh","LN221"
  ),
  Activator = c(
    "No","No","Yes","Yes","Yes",
    "No","Yes","No","Yes","No","No",
    "No","No","No","No","No",
    "Yes","No","Yes",
    "Yes","No","Yes","No",
    "No","No","No","Yes"
  ),
  stringsAsFactors = FALSE
)
meta_all$cultures <- paste0(ifelse(meta_all$Culture == "Fresh", "Fresh", "Cultured"), "_", meta_all$Activator)
rownames(meta_all) <- meta_all$Sample

stopifnot(setequal(colnames(cnt_all), meta_all$Sample))

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

evaluate_contrast <- function(dds, res_wald, coef_name, meta, pos_grp, neg_grp, group_col, voom_coef, fdr_pub_thresh = 0.001) {
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Independent comparator 1: limma-voom on full model matrix
  mm <- model.matrix(design(dds), data = meta)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  voom_lfc <- voom_tt[rownames(dds), "logFC"]
  voom_padj <- voom_tt[rownames(dds), "adj.P.Val"]

  # Independent comparator 2: Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(meta[[group_col]] == pos_grp)
  idx_neg <- which(meta[[group_col]] == neg_grp)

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
    pvalue      = res_bug$pvalue,
    padj        = res_bug$padj,
    is_replaced = is_rep,
    voom_lfc    = voom_lfc,
    voom_padj   = voom_padj,
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sig_pub   <- df$tested & df$padj < fdr_pub_thresh
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$all_sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$sig_pub_flip <- df$sig_pub & df$sign_flip

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_sig_pub         <- sum(df$sig_pub)
  n_replaced        <- sum(df$is_replaced)
  n_replaced_padj_na <- sum(df$is_replaced & is.na(df$padj))
  n_total_flips     <- sum(df$sign_flip)
  n_all_flips_incl_na <- sum(df$all_sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_pub_flips   <- sum(df$sig_pub_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0
  max_abs_delta_incl_na <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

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
  } else if (n_replaced_padj_na == n_replaced) {
    "REPLAYED_NEARMISS"
  } else {
    "REPLAYED_SHIFT_ONLY"
  }

  cat(sprintf("\n--- Contrast: %s (pos=%s vs neg=%s) ---\n", coef_name, pos_grp, neg_grp))
  cat(sprintf("Classification: %s\n", classification))
  cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_sig_pub(FDR<%.3g)=%d | n_replaced=%d (padj_NA=%d) | n_sig_replaced=%d\n",
              sum(dds$replaceable), n_genes_tested, n_sig05, fdr_pub_thresh, n_sig_pub, n_replaced, n_replaced_padj_na, nrow(sig_replaced_df)))
  cat(sprintf("n_total_flips=%d (incl_padj_NA=%d) | n_sig_flips=%d | n_sig_pub_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f (incl_NA=%.4f)\n",
              n_total_flips, n_all_flips_incl_na, n_sig_flips, n_sig_pub_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all, max_abs_delta_incl_na))
  cat(sprintf("limma-voom agrees with fixed (sig flips): %d/%d | Wilcoxon AUC agrees with fixed: %d/%d\n",
              voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))

  if (nrow(sig_flips_df) > 0) {
    cat("\nSignificant sign flips (padj < 0.05):\n")
    print(head(sig_flips_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 25))
  } else if (nrow(sig_replaced_df) > 0) {
    cat("\nTop significant Cook-replaced shifts:\n")
    print(head(sig_replaced_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","voom_lfc","wilcox_auc","n_samples_replaced")], 15))
  }

  list(
    coef = coef_name,
    classification = classification,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(dds$replaceable),
    n_genes_input = nrow(dds),
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
    n_sig_pub = n_sig_pub,
    fdr_pub_thresh = fdr_pub_thresh,
    n_replaced = n_replaced,
    n_replaced_padj_na = n_replaced_padj_na,
    n_sig_replaced = nrow(sig_replaced_df),
    n_total_flips = n_total_flips,
    n_all_flips_incl_na = n_all_flips_incl_na,
    n_sig_flips = n_sig_flips,
    n_sig_pub_flips = n_sig_pub_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    max_abs_delta_incl_na = max_abs_delta_incl_na,
    voom_agree_sig_flips = voom_agree_n,
    wilcox_agree_sig_flips = wilcox_agree_n,
    sig_flips = head(sig_flips_df, 30),
    top_sig_replaced = head(sig_replaced_df, 20)
  )
}

# ==============================================================================
# MODEL 1: Exact author Rmd (DESeq2_fresh_vs_culture_IVA_included replicates removed.Rmd)
#   26 QC-passing samples (HOV1.H1 removed): Fresh_No=10, Cultured_No=6, Cultured_Yes=10
# ==============================================================================
cat("======================================================================\n")
cat("MODEL 1: Author exact ~ cultures (HOV1.H1 removed, n=26: 10 vs 6 vs 10)\n")
cat("======================================================================\n")
meta26 <- meta_all[meta_all$Sample != "HOV1.H1", , drop = FALSE]
meta26$cultures <- factor(meta26$cultures) # default alphabetical levels: Cultured_No, Cultured_Yes, Fresh_No
cnt26 <- cnt_all[, meta26$Sample, drop = FALSE]

dds26 <- DESeqDataSetFromMatrix(countData = cnt26, colData = meta26, design = ~ cultures)
keep26 <- rowSums(counts(dds26) > 1L) >= 7L
dds26 <- dds26[keep26, ]
cat(sprintf("Model 1 after rowSums(counts > 1) >= 7: %d genes x %d samples\n", nrow(dds26), ncol(dds26)))
print(table(meta26$cultures))

# Replicate exact author sequence: DESeq() -> relevel(ref="Fresh_No") -> nbinomWaldTest(maxit=1000)
dds26 <- DESeq(dds26, quiet = TRUE)
dds26$cultures <- relevel(dds26$cultures, ref = "Fresh_No")
meta26$cultures <- relevel(meta26$cultures, ref = "Fresh_No")
dds26 <- nbinomWaldTest(dds26, maxit = 1000, quiet = TRUE)

res_iva_wald  <- results(dds26, name = "cultures_Cultured_Yes_vs_Fresh_No")
res_frag_wald <- results(dds26, name = "cultures_Cultured_No_vs_Fresh_No")

r_iva_vs_fresh  <- evaluate_contrast(dds26, res_iva_wald,  "cultures_Cultured_Yes_vs_Fresh_No", meta26, "Cultured_Yes", "Fresh_No", "cultures", "culturesCultured_Yes", 0.001)
r_frag_vs_fresh <- evaluate_contrast(dds26, res_frag_wald, "cultures_Cultured_No_vs_Fresh_No",  meta26, "Cultured_No",  "Fresh_No", "cultures", "culturesCultured_No",  0.001)

# ==============================================================================
# MODEL 2: Counterfactual standard DESeq2 ordering — relevel(ref='Fresh_No') BEFORE DESeq()
#   (Author Rmd line 227 had `#dds$cultures <- relevel(dds$cultures, ref = "Fresh_No")` commented out;
#    unshrunk results() on lines 236-289 give 3,118 & 2,901 DEGs matching published 3,119 & 2,900.)
# ==============================================================================
cat("\n======================================================================\n")
cat("MODEL 2: Counterfactual — relevel(ref='Fresh_No') BEFORE DESeq()\n")
cat("======================================================================\n")
dds26_b <- DESeqDataSetFromMatrix(countData = cnt26, colData = meta26, design = ~ cultures)
dds26_b <- dds26_b[keep26, ]
dds26_b <- DESeq(dds26_b, quiet = TRUE)
res_iva_wald_b  <- results(dds26_b, name = "cultures_Cultured_Yes_vs_Fresh_No")
res_frag_wald_b <- results(dds26_b, name = "cultures_Cultured_No_vs_Fresh_No")

sig_iva_unshrunk  <- rownames(res_iva_wald_b)[!is.na(res_iva_wald_b$padj) & res_iva_wald_b$padj < 0.001]
sig_frag_unshrunk <- rownames(res_frag_wald_b)[!is.na(res_frag_wald_b$padj) & res_frag_wald_b$padj < 0.001]
shared_unshrunk   <- length(intersect(sig_iva_unshrunk, sig_frag_unshrunk))
cat(sprintf("Published unshrunk DEG cross-check (FDR<0.001): Frag+cIVA=%d (pub 3119), Frag=%d (pub 2900), Shared=%d (pub 2319)\n",
            length(sig_iva_unshrunk), length(sig_frag_unshrunk), shared_unshrunk))

r_iva_sens  <- evaluate_contrast(dds26_b, res_iva_wald_b,  "cultures_Cultured_Yes_vs_Fresh_No", meta26, "Cultured_Yes", "Fresh_No", "cultures", "culturesCultured_Yes", 0.001)
r_frag_sens <- evaluate_contrast(dds26_b, res_frag_wald_b, "cultures_Cultured_No_vs_Fresh_No",  meta26, "Cultured_No",  "Fresh_No", "cultures", "culturesCultured_No",  0.001)

# ==============================================================================
# MODEL 3: Secondary author Rmd (DEseq2_analysis_activator_replicates_removed.Rmd)
#   16 cultured samples: ~ Culture + Activator (cells: 3, 3, 4, 6 -> max n=6 < 7)
# ==============================================================================
cat("\n======================================================================\n")
cat("MODEL 3: Author Activator Rmd (~ Culture + Activator, n=16, max cell=6)\n")
cat("======================================================================\n")
meta16 <- meta_all[meta_all$Culture != "Fresh", , drop = FALSE]
meta16$Culture   <- factor(meta16$Culture)
meta16$Activator <- relevel(factor(meta16$Activator), ref = "No")
cnt16 <- cnt_all[, meta16$Sample, drop = FALSE]
print(table(meta16$Culture, meta16$Activator))

dds16 <- DESeqDataSetFromMatrix(countData = cnt16, colData = meta16, design = ~ Culture + Activator)
keep16 <- rowSums(counts(dds16) > 1L) >= 7L
dds16 <- dds16[keep16, ]
dds16 <- DESeq(dds16, quiet = TRUE)
res_act_wald <- results(dds16, name = "Activator_Yes_vs_No")
r_act <- evaluate_contrast(dds16, res_act_wald, "Activator_Yes_vs_No", meta16, "Yes", "No", "Activator", "ActivatorYes", 0.1)

out_obj <- list(
  pmcid = "PMC11128059",
  dataset = "GSE234765",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  published_deg_crosscheck = list(
    Frag_cIVA_vs_Fresh_unshrunk_fdr001 = length(sig_iva_unshrunk),
    Frag_cIVA_vs_Fresh_published = 3119L,
    Frag_vs_Fresh_unshrunk_fdr001 = length(sig_frag_unshrunk),
    Frag_vs_Fresh_published = 2900L,
    Shared_unshrunk_fdr001 = shared_unshrunk,
    Shared_published = 2319L,
    Activator_fdr01 = r_act$n_sig_pub,
    Activator_published = 164L
  ),
  contrasts = list(
    Frag_cIVA_vs_Fresh_exact_author = r_iva_vs_fresh,
    Frag_vs_Fresh_exact_author      = r_frag_vs_fresh,
    Frag_cIVA_vs_Fresh_pre_relevel  = r_iva_sens,
    Frag_vs_Fresh_pre_relevel       = r_frag_sens,
    Frag_cIVA_vs_Frag_activator     = r_act
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON:", out_json, "\n")
