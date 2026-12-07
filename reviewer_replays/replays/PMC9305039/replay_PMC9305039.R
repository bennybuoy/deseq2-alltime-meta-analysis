#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9305039)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9305039
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC9305039
# DOI:        10.1038/s41467-022-31951-8
# Journal:    Nature Communications (2022-07-22)
# Title:      Myasthenia gravis-specific aberrant neuromuscular gene expression
#             by medullary thymic epithelial cells in thymoma
# Accession:  TCGA-THYM (GDC counts + GDC BCR Biotab clinical_patient_thym.txt)
# Code:       github.com/yyoshiaki/MG_thymoma_Manuscript_2021 (200703_TCGA_RNAseq.R)
# Design:     ~ primary_pathology_history_myasthenia_gravis (YES vs NO),
#             filter rowMeans(counts) >= 5; exact author script calls
#             res <- results(ddsSE, name=..., alpha=0.1, lfcThreshold=1) and
#             computes res1 <- lfcShrink(ddsSE, contrast=..., res=res, type="normal")
#             on line 195, but NEVER passes res1 to EnhancedVolcano(res.vol) or
#             write.csv(res) -> Saved-by-Unshrunk Export (REPLAYED_NEARMISS).
# Shrinkage:  normal (counterfactual replay of line 195 lfcShrink(..., type="normal")
#             plus standard lfcThreshold=0 normal & apeglm sensitivities)
# Versions:   DESeq2, apeglm, limma recorded in output JSON
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9305039")
rds_path <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "THYM_clean.rds")
out_json <- if (length(args) >= 3) args[3] else file.path(data_dir, "replay_PMC9305039_summary.json")

clin_file <- file.path(data_dir, "nationwidechildrens.org_clinical_patient_thym.txt")
stopifnot(file.exists(rds_path), file.exists(clin_file))

tcga <- readRDS(rds_path)
cnt_all <- tcga$counts
smeta   <- tcga$sample_meta
ginfo   <- tcga$gene_info

# Keep primary tumors only (01) and deduplicate by 12-char patient_id (per author script lines 39-42)
keep_s <- smeta$sample_type_code == "01"
cnt <- cnt_all[, keep_s, drop = FALSE]
sm  <- smeta[keep_s, , drop = FALSE]
keep_uniq <- !duplicated(sm$patient_id)
cnt <- cnt[, keep_uniq, drop = FALSE]
sm  <- sm[keep_uniq, , drop = FALSE]
colnames(cnt) <- sm$patient_id

# Parse GDC BCR Biotab clinical_patient_thym.txt (skip rows 2-3 header/CDE metadata)
clin_raw <- read.delim(clin_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
clin_df  <- clin_raw[-(1:2), , drop = FALSE]
clin_df  <- clin_df[!duplicated(clin_df$bcr_patient_barcode), , drop = FALSE]
rownames(clin_df) <- clin_df$bcr_patient_barcode

# Match patients with valid YES/NO history_myasthenia_gravis
mg_raw <- clin_df[colnames(cnt), "history_myasthenia_gravis"]
mg_clean <- toupper(trimws(mg_raw))
valid_pt <- !is.na(mg_clean) & mg_clean %in% c("YES", "NO")
cnt <- cnt[, valid_pt, drop = FALSE]
mg_fac <- factor(mg_clean[valid_pt], levels = c("NO", "YES"))

# Map gene symbols and deduplicate as in author script lines 36, 59-60
gnames <- ginfo$gene_name
ok_g <- !is.na(gnames) & nzchar(gnames) & !duplicated(gnames)
cnt <- cnt[ok_g, , drop = FALSE]
rownames(cnt) <- gnames[ok_g]
storage.mode(cnt) <- "integer"

# Exact author filter: rowMeans(counts(ddsSE)) >= 5 (line 71)
cnt <- cnt[rowMeans(cnt) >= 5, , drop = FALSE]

coldata <- data.frame(
  patient_id = colnames(cnt),
  primary_pathology_history_myasthenia_gravis = mg_fac,
  row.names = colnames(cnt),
  stringsAsFactors = FALSE
)
cat("TCGA-THYM matched patients:", nrow(coldata), "\n")
print(table(coldata$primary_pathology_history_myasthenia_gravis))

dds <- DESeqDataSetFromMatrix(
  countData = cnt,
  colData = coldata,
  design = ~ primary_pathology_history_myasthenia_gravis
)
dds <- DESeq(dds, quiet = TRUE)

coef_name <- "primary_pathology_history_myasthenia_gravis_YES_vs_NO"
# Exact author line 77 (unshrunk results exported to DESeq2.res.csv and plotted in EnhancedVolcano)
res_author <- results(dds, name = coef_name, alpha = 0.1, lfcThreshold = 1)
res_std    <- results(dds, name = coef_name)

# Published cross-check: paper reports 93 up and 91 down in MG (padj < 0.1, |LFC| > 1)
pub_up <- sum(!is.na(res_author$padj) & res_author$padj < 0.1 & res_author$log2FoldChange > 1)
pub_dn <- sum(!is.na(res_author$padj) & res_author$padj < 0.1 & res_author$log2FoldChange < -1)
cat(sprintf("Author unshrunk cross-check (padj<0.1, |LFC|>1, lfcThreshold=1): up=%d down=%d (published: 93 up, 91 down)\n", pub_up, pub_dn))

dds_rep <- dds
has_rep <- "replaceCounts" %in% assayNames(dds_rep)
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
rep_mask <- if (has_rep) {
  rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
} else {
  rep(FALSE, nrow(dds))
}

# limma-voom and Wilcoxon AUC on normalized counts
dge <- calcNormFactors(DGEList(counts = cnt))
mm <- model.matrix(~ primary_pathology_history_myasthenia_gravis, data = coldata)
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_lfc <- fit$coefficients[, 2]

norm_cnt <- counts(dds, normalized = TRUE)
idx_pos <- which(coldata$primary_pathology_history_myasthenia_gravis == "YES")
idx_neg <- which(coldata$primary_pathology_history_myasthenia_gravis == "NO")
calc_auc <- function(x) {
  r <- rank(c(x[idx_pos], x[idx_neg]))
  n1 <- length(idx_pos); n2 <- length(idx_neg)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

eval_shrink <- function(res_b, res_f, padj_vec, unsh_lfc, label) {
  b_lfc <- res_b$log2FoldChange
  f_lfc <- res_f$log2FoldChange
  delta <- f_lfc - b_lfc
  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj_vec) & padj_vec < 0.05
  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all

  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(cnt))
  if (length(check_idx) > 0) {
    auc_vec[check_idx] <- apply(norm_cnt[check_idx, , drop = FALSE], 1, calc_auc)
  }

  agree_v <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    list(fixed = as.integer(sum(!is.na(voom_lfc[idx]) & sign(voom_lfc[idx]) == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }
  agree_w <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    ws <- ifelse(auc_vec[idx] > 0.5, 1, ifelse(auc_vec[idx] < 0.5, -1, 0))
    list(fixed = as.integer(sum(!is.na(ws) & ws == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }

  sig_idx <- which(flips_sig)
  all_idx <- which(flips_all)
  v_sig <- agree_v(sig_idx); w_sig <- agree_w(sig_idx)
  v_all <- agree_v(all_idx); w_all <- agree_w(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene = rownames(cnt)[i],
      baseMean = round(res_std$baseMean[i], 3),
      padj = signif(padj_vec[i], 6),
      unshrunk_lfc = signif(unsh_lfc[i], 6),
      buggy_lfc = signif(b_lfc[i], 6),
      fixed_lfc = signif(f_lfc[i], 6),
      delta = signif(delta[i], 6),
      voom_lfc = signif(voom_lfc[i], 6),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  out <- list(
    model_label = label,
    primary_contrast = coef_name,
    n_samples = ncol(cnt),
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_mask)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig05 & abs(delta) >= 1)),
    max_abs_delta_sig = if (any(sig05)) round(max(abs(delta[sig05])), 6) else 0,
    max_abs_delta_all = if (any(valid)) round(max(abs(delta[valid])), 6) else 0,
    voom_fixed = v_sig$fixed,
    voom_total = v_sig$total,
    wilcox_fixed = w_sig$fixed,
    wilcox_total = w_sig$total,
    voom_all_flips_fixed = v_all$fixed,
    voom_all_flips_total = v_all$total,
    wilcox_all_flips_fixed = w_all$fixed,
    wilcox_all_flips_total = w_all$total,
    top_sig_flips = top_flips
  )
  cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d\n",
              label, out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig, out$voom_fixed, out$voom_total,
              out$wilcox_fixed, out$wilcox_total))
  out
}

# 1) Verbatim line 195 counterfactual: type='normal' with res=res_std (padj<0.05) and with res=res_author (lfcThreshold=1)
res_norm_b <- suppressMessages(lfcShrink(dds,     contrast = c("primary_pathology_history_myasthenia_gravis", "YES", "NO"), res = res_std, type = "normal"))
res_norm_f <- suppressMessages(lfcShrink(dds_rep, contrast = c("primary_pathology_history_myasthenia_gravis", "YES", "NO"), res = res_std, type = "normal"))
cf_normal_std <- eval_shrink(res_norm_b, res_norm_f, res_std$padj, res_std$log2FoldChange, "Counterfactual_normal_padj05")

res_norm_auth_b <- suppressMessages(lfcShrink(dds,     contrast = c("primary_pathology_history_myasthenia_gravis", "YES", "NO"), res = res_author, type = "normal"))
res_norm_auth_f <- suppressMessages(lfcShrink(dds_rep, contrast = c("primary_pathology_history_myasthenia_gravis", "YES", "NO"), res = res_author, type = "normal"))
cf_normal_auth <- eval_shrink(res_norm_auth_b, res_norm_auth_f, res_author$padj, res_author$log2FoldChange, "Counterfactual_normal_author_lfcThresh1")

# 2) Sensitivity: apeglm counterfactual
res_ape_b <- lfcShrink(dds,     coef = coef_name, type = "apeglm", quiet = TRUE)
res_ape_f <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
cf_apeglm <- eval_shrink(res_ape_b, res_ape_f, res_std$padj, res_std$log2FoldChange, "Sensitivity_apeglm")

summary_obj <- list(
  pmcid = "PMC9305039",
  accession = "TCGA-THYM",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  cell_counts = as.list(table(coldata$primary_pathology_history_myasthenia_gravis)),
  published_crosscheck = list(
    unshrunk_padj01_lfc1_up = as.integer(pub_up),
    unshrunk_padj01_lfc1_dn = as.integer(pub_dn),
    published_up = 93L,
    published_dn = 91L
  ),
  primary = cf_normal_std,
  counterfactual_normal_author_lfcThresh1 = cf_normal_auth,
  sensitivity_apeglm = cf_apeglm
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
