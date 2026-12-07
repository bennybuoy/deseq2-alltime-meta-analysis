#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9729884)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9729884
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9729884 (Soltis et al., Cell Reports Medicine 2022)
# ==============================================================================
# PMCID:        PMC9729884
# DOI:          10.1016/j.xcrm.2022.100819
# Journal:      Cell Reports Medicine (2022-11-15)
# Accession:    NCI GDC Publication APOLLO-LUAD-2022:
#                 RNA_quant_files_20181226.tar.gz (87 HTSeq raw count + TPM files)
#                 https://api.gdc.cancer.gov/data/8e7edd0c-2f7b-483a-b492-8c1d581e9b68
#               Published Table S1A (EuropePMC mmc2.xls): subtypePred (PI=27, PP=30, TRU=30)
# Design:       ~ subtype (one-vs-rest: TRU vs Rest [30 vs 57], PP vs Rest [30 vs 57],
#               PI vs Rest [27 vs 60]; plus 3-group pairwise ~ subtypePred:
#               ProxInflam vs TRU, ProxProlif vs TRU, ProxInflam vs ProxProlif)
#               Filter: cohort mean TPM > 1 (exact paper threshold); DE criteria:
#               padj <= 0.1 and |shrunken LFC| >= 0.322 (also reporting standard padj < 0.05).
# Shrinkage:    DESeq2 v1.16.1 lfcShrink(..., type = "normal") — in v1.16.1, "normal"
#               was the sole lfcShrink shrinkage estimator (prior to apeglm in v1.20).
# Bug Audited:  DESeq2 Cook's-replacement split-brain in lfcShrink(type="normal")
#               Default (buggy ❌) vs Fixed (fixed ✅):
#                 dds_rep <- dds
#                 if ("replaceCounts" %in% assayNames(dds_rep))
#                   counts(dds_rep) <- counts(dds, replaced = TRUE)
#                 lfcShrink(dds_rep, ..., type = "normal")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(readxl)
  library(data.table)
  library(jsonlite)
})

base_dir   <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9729884"))
quant_dir  <- file.path(base_dir, "RNA_quant_files")
mmc2_file  <- file.path(base_dir, "mmc2.xls")
out_json   <- Sys.getenv("OUT_JSON", file.path(base_dir, "replay_PMC9729884.json"))

stopifnot(dir.exists(quant_dir), file.exists(mmc2_file))

# --- 1. Load Table S1A clinical & RNA subtype metadata (n = 87) ---
clin <- as.data.frame(read_excel(mmc2_file, sheet = "Table S1A Sample Information"))
stopifnot(all(c("caseId", "subtypePred") %in% colnames(clin)))
rownames(clin) <- clin$caseId

# --- 2. Assemble raw integer count matrix & TPM matrix across all 87 tumors ---
files <- list.files(quant_dir, pattern = "\\.counts\\.quant\\.txt$", full.names = TRUE)
ids   <- sub("\\.counts\\.quant\\.txt$", "", basename(files))
stopifnot(length(files) == 87, all(clin$caseId %in% ids))
files <- files[match(clin$caseId, ids)]

first_dt <- fread(files[1], select = c("Gene", "count", "TPM"))
genes <- first_dt$Gene
cnt_mat <- matrix(0L, nrow = length(genes), ncol = nrow(clin),
                  dimnames = list(genes, clin$caseId))
tpm_mat <- matrix(0.0, nrow = length(genes), ncol = nrow(clin),
                  dimnames = list(genes, clin$caseId))

for (i in seq_along(files)) {
  dt <- fread(files[i], select = c("Gene", "count", "TPM"))
  stopifnot(identical(dt$Gene, genes))
  cnt_mat[, i] <- as.integer(round(dt$count))
  tpm_mat[, i] <- as.numeric(dt$TPM)
}

mean_tpm <- rowMeans(tpm_mat)
keep_tpm1 <- mean_tpm > 1.0
cat(sprintf("Loaded APOLLO1 LUAD: %d total genes x %d tumors | mean TPM > 1: %d genes\n",
            nrow(cnt_mat), ncol(cnt_mat), sum(keep_tpm1)))
cat("RNA subtypePred counts:\n")
print(table(clin$subtypePred))

cnt_filt <- cnt_mat[keep_tpm1, , drop = FALSE]

# --- Helper: audit a contrast under lfcShrink(type="normal") ---
audit_normal <- function(dds, contrast_vec, group_var, pos_level, neg_level,
                         mm_voom, voom_coef, label) {
  res_unshrunk <- results(dds, contrast = contrast_vec)
  res_buggy <- lfcShrink(dds, contrast = contrast_vec, type = "normal", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, contrast = contrast_vec, type = "normal", quiet = TRUE)

  replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
    as.logical(mcols(dds)$replace)
  } else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # Limma-voom orthogonal check
  dge <- DGEList(counts = counts(dds))
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm_voom, plot = FALSE)
  fit <- eBayes(lmFit(v, mm_voom))
  tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (raw)
  norm_cnt <- counts(dds, normalized = TRUE)
  grp <- as.character(colData(dds)[[group_var]])
  pos_idx <- which(grp == pos_level)
  neg_idx <- which(grp == neg_level)
  calc_auc <- function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    n1 <- length(pos_idx); n0 <- length(neg_idx)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  df <- data.frame(
    gene         = rownames(dds),
    baseMean     = res_buggy$baseMean,
    mean_tpm     = mean_tpm[rownames(dds)],
    lfc_unshrunk = res_unshrunk$log2FoldChange,
    lfc_buggy    = res_buggy$log2FoldChange,
    lfc_fixed    = res_fixed$log2FoldChange,
    padj         = res_buggy$padj,
    pvalue       = res_buggy$pvalue,
    replaced     = replaced_flag,
    max_cooks    = if ("maxCooks" %in% colnames(mcols(dds))) mcols(dds)$maxCooks else NA_real_,
    voom_lfc     = voom_lfc[rownames(dds)],
    stringsAsFactors = FALSE
  )
  df$abs_delta <- abs(df$lfc_buggy - df$lfc_fixed)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)

  tested   <- !is.na(df$pvalue)
  sig05    <- !is.na(df$padj) & df$padj < 0.05
  sig10    <- !is.na(df$padj) & df$padj <= 0.10
  sig_flips <- df[sig05 & df$sign_flip, , drop = FALSE]
  sig10_flips <- df[sig10 & df$sign_flip, , drop = FALSE]
  sig10_lfc_flips <- df[sig10 & df$sign_flip & (abs(df$lfc_buggy) >= 0.322 | abs(df$lfc_fixed) >= 0.322), , drop = FALSE]
  sig_delta1 <- df[sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1, , drop = FALSE]

  if (nrow(sig_flips) > 0) {
    sig_flips$wilcox_auc <- vapply(sig_flips$gene, function(g) calc_auc(norm_cnt[g, ]), numeric(1))
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
    v_ok <- !is.na(sig_flips$voom_lfc) & sig_flips$voom_lfc != 0
    voom_fixed <- sum(sign(sig_flips$voom_lfc[v_ok]) == sign(sig_flips$lfc_fixed[v_ok]))
    voom_total <- sum(v_ok)
    w_dir <- sign(sig_flips$wilcox_auc - 0.5)
    w_ok <- !is.na(w_dir) & w_dir != 0
    wilcox_fixed <- sum(w_dir[w_ok] == sign(sig_flips$lfc_fixed[w_ok]))
    wilcox_total <- sum(w_ok)
  } else {
    sig_flips$wilcox_auc <- numeric(0)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
  }

  sig_df <- df[sig05 & !is.na(df$abs_delta), , drop = FALSE]
  max_abs_delta_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta) else 0

  top_flips_list <- if (nrow(sig_flips) > 0) {
    h <- head(sig_flips, 20)
    lapply(seq_len(nrow(h)), function(i) {
      r <- h[i, ]
      list(
        gene = r$gene, padj = r$padj, lfc_unshrunk = r$lfc_unshrunk,
        lfc_buggy = r$lfc_buggy, lfc_fixed = r$lfc_fixed, abs_delta = r$abs_delta,
        voom_lfc = r$voom_lfc, wilcox_auc = r$wilcox_auc,
        baseMean = r$baseMean, mean_tpm = r$mean_tpm, max_cooks = r$max_cooks
      )
    })
  } else list()

  cat(sprintf("  %-26s | tested=%5d | repl=%4d | sig05=%5d | flips=%3d | sig05_flips=%2d (padj<=0.1:%2d, |LFC|>=0.322:%2d) | d>=1=%3d | max|d|=%.3f | voom=%d/%d | wilcox=%d/%d\n",
              label, sum(tested), sum(replaced_flag), sum(sig05), sum(df$sign_flip),
              nrow(sig_flips), nrow(sig10_flips), nrow(sig10_lfc_flips),
              nrow(sig_delta1), max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  if (length(top_flips_list) > 0) {
    for (x in head(top_flips_list, 8)) {
      cat(sprintf("    %-14s padj=%.3e unshr=%+.3f buggy=%+.3f fixed=%+.3f |d|=%.3f voom=%+.3f auc=%.3f\n",
                  x$gene, x$padj, x$lfc_unshrunk, x$lfc_buggy, x$lfc_fixed, x$abs_delta, x$voom_lfc, x$wilcox_auc))
    }
  }

  list(
    label = label,
    contrast = paste(contrast_vec, collapse = "_"),
    n_pos = length(pos_idx),
    n_neg = length(neg_idx),
    n_genes_tested = sum(tested),
    n_replaced = sum(replaced_flag),
    n_sig_padj05 = sum(sig05),
    n_sig_padj10 = sum(sig10),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = nrow(sig_flips),
    n_sig10_flips = nrow(sig10_flips),
    n_sig10_lfc0322_flips = nrow(sig10_lfc_flips),
    n_sig_delta_ge_1 = nrow(sig_delta1),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips_list
  )
}

# --- 3. One-vs-Rest subtype contrasts (TRU, PP, PI — exact Table S3 / Fig 5 structure) ---
cat("\n=== One-vs-Rest subtypePred contrasts (mean TPM > 1, type='normal') ===\n")
ovr_results <- list()
for (sub in c("TRU", "ProxProlif", "ProxInflam")) {
  cd_ovr <- data.frame(
    caseId = clin$caseId,
    grp = factor(ifelse(clin$subtypePred == sub, sub, "Rest"), levels = c("Rest", sub)),
    row.names = clin$caseId
  )
  dds_ovr <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = cd_ovr, design = ~ grp)
  dds_ovr <- DESeq(dds_ovr, quiet = TRUE)
  mm_ovr  <- model.matrix(~ grp, data = cd_ovr)
  ovr_results[[sub]] <- audit_normal(dds_ovr, c("grp", sub, "Rest"), "grp", sub, "Rest",
                                     mm_ovr, 2, paste0(sub, "_vs_Rest"))
}

# --- 4. 3-group pairwise subtypePred model (~ subtypePred, type='normal') ---
cat("\n=== 3-Group pairwise subtypePred contrasts (mean TPM > 1, type='normal') ===\n")
cd_3 <- data.frame(
  caseId = clin$caseId,
  subtypePred = factor(clin$subtypePred, levels = c("TRU", "ProxProlif", "ProxInflam")),
  row.names = clin$caseId
)
dds_3 <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = cd_3, design = ~ subtypePred)
dds_3 <- DESeq(dds_3, quiet = TRUE)
mm_3  <- model.matrix(~ subtypePred, data = cd_3)

pw_results <- list(
  ProxProlif_vs_TRU = audit_normal(dds_3, c("subtypePred", "ProxProlif", "TRU"),
                                   "subtypePred", "ProxProlif", "TRU", mm_3, "subtypePredProxProlif", "ProxProlif_vs_TRU"),
  ProxInflam_vs_TRU = audit_normal(dds_3, c("subtypePred", "ProxInflam", "TRU"),
                                   "subtypePred", "ProxInflam", "TRU", mm_3, "subtypePredProxInflam", "ProxInflam_vs_TRU")
)
# Also ProxInflam vs ProxProlif with ProxProlif as ref
cd_3b <- cd_3
cd_3b$subtypePred <- relevel(cd_3b$subtypePred, ref = "ProxProlif")
dds_3b <- DESeqDataSetFromMatrix(countData = cnt_filt, colData = cd_3b, design = ~ subtypePred)
dds_3b <- DESeq(dds_3b, quiet = TRUE)
mm_3b  <- model.matrix(~ subtypePred, data = cd_3b)
pw_results$ProxInflam_vs_ProxProlif <- audit_normal(
  dds_3b, c("subtypePred", "ProxInflam", "ProxProlif"),
  "subtypePred", "ProxInflam", "ProxProlif", mm_3b, "subtypePredProxInflam", "ProxInflam_vs_ProxProlif"
)

out <- list(
  pmcid = "PMC9729884",
  doi = "10.1016/j.xcrm.2022.100819",
  accession = "GDC APOLLO-LUAD-2022 (RNA_quant_files_20181226.tar.gz) + Table S1A (mmc2.xls)",
  packages = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  n_samples = ncol(cnt_filt),
  n_genes_mean_tpm_gt1 = nrow(cnt_filt),
  subtype_counts = as.list(table(clin$subtypePred)),
  one_vs_rest = ovr_results,
  pairwise_3group = pw_results
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
cat("Saved JSON to:", out_json, "\n")
