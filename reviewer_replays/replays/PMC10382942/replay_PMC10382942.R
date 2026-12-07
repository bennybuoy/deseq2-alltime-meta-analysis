#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10382942)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10382942
# ---------------------------------------------------------------------------
# Standalone replay script for PMC10382942 (Burkhart et al., Patterns 2023; DOI: 10.1016/j.patter.2023.100758)
# Exact author pipeline from github.com/joshuaburkhart/reticula:
#   - src/r/process_srp035988_data/final_dataset_processing_a.R
#   - src/r/process_srp035988_data/final_dataset_processing_b.R
#   - src/r/validation/srp035988/traditional_de_comparison.R
# Dataset: Recount2 SRA:SRP035988 (83 normal skin vs 95 lesional psoriatic skin = 178 samples)
# Published table: Data S2 (https://ars.els-cdn.com/content/image/1-s2.0-S2666389923001034-mmc3.csv, 5,401 transcripts)
# Shrinkage: lfcShrink(..., type = "normal") [exact author call] + apeglm sensitivity
# Compares buggy default lfcShrink (❌) vs replacement-consistent lfcShrink (✅)

suppressPackageStartupMessages({
  library(DESeq2)
  library(SummarizedExperiment)
  library(limma)
  library(jsonlite)
})

data_dir <- Sys.getenv("PMC10382942_DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10382942"))
out_json <- Sys.getenv("PMC10382942_OUT_JSON", file.path(data_dir, "replay_PMC10382942_out.json"))

cat("=== PMC10382942 Replay (SRP035988 psoriasis, n=83 normal vs n=95 lesional) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

load(file.path(data_dir, "rse_gene.Rdata"))
pub_df <- read.csv(file.path(data_dir, "Data_S2_mmc3.csv"), stringsAsFactors = FALSE)
rownames(pub_df) <- pub_df$EnsemblID
cat("Published Data S2 rows:", nrow(pub_df),
    "| default:", sum(pub_df$Sig_W_Default_Thresholds == TRUE, na.rm = TRUE),
    "| strict:", sum(pub_df$Sig_W_Strict_Thresholds == TRUE, na.rm = TRUE),
    "| relaxed:", sum(pub_df$Sig_W_Relaxed_Thresholds == TRUE, na.rm = TRUE), "\n")

# Exact sample extraction from final_dataset_processing_a.R
chars <- rse_gene$characteristics
g <- vapply(seq_along(chars), function(i) {
  unlist(strsplit(chars[[i]][1], ": "))[2]
}, character(1))

idx <- sort(c(which(g == "lesional psoriatic skin"), which(g == "normal skin")))
g <- g[idx]
stopifnot(length(g) == 178L)
cat("Sample counts:\n")
print(table(g))

mat_all <- as.matrix(SummarizedExperiment::assay(rse_gene)[, idx])
ens_wo <- gsub("\\.[0-9]+", "", rownames(mat_all))
dup <- duplicated(ens_wo)
if (any(dup)) {
  mat_all <- mat_all[!dup, , drop = FALSE]
  ens_wo <- ens_wo[!dup]
}
rownames(mat_all) <- ens_wo

# Exact 5,401 transcripts from Data S2 (2020 Reactome gene set used in manuscript)
exact_ids <- intersect(pub_df$EnsemblID, ens_wo)
cat("Exact Data S2 Ensembl IDs matched in SRP035988:", length(exact_ids), "of", nrow(pub_df), "\n")
mat_exact <- mat_all[exact_ids, , drop = FALSE]

run_audit <- function(raw_mat, group_vec, label, shrink_type = "normal", pub_table = NULL) {
  cat(sprintf("\n--- Contrast: %s (shrink=%s, n_genes=%d, n_samples=%d) ---\n",
              label, shrink_type, nrow(raw_mat), ncol(raw_mat)))
  mx <- max(raw_mat)
  scale_factor <- (.Machine$integer.max - 1) / mx
  cnt <- round(raw_mat * scale_factor) + 1
  storage.mode(cnt) <- "integer"

  coldata <- data.frame(
    Sample = colnames(cnt),
    Tissue = factor(group_vec, levels = c("normal skin", "lesional psoriatic skin")),
    row.names = colnames(cnt)
  )
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata, design = ~ Tissue)
  dds$Tissue <- relevel(dds$Tissue, ref = "normal skin")
  dds_de <- DESeq(dds, betaPrior = FALSE, quiet = TRUE)
  coef_name <- resultsNames(dds_de)[2]

  if (shrink_type == "normal") {
    res <- results(dds_de, contrast = c("Tissue", "lesional psoriatic skin", "normal skin"))
    # Buggy default lfcShrink (❌)
    res_buggy <- lfcShrink(dds_de,
                           contrast = c("Tissue", "lesional psoriatic skin", "normal skin"),
                           res = res, type = "normal", quiet = TRUE)
  } else {
    res <- results(dds_de, name = coef_name)
    # Buggy default lfcShrink (❌)
    res_buggy <- lfcShrink(dds_de, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)
  }

  # Fixed replacement-consistent lfcShrink (✅)
  dds_rep <- dds_de
  counts(dds_rep) <- counts(dds_de, replaced = TRUE)
  if (shrink_type == "normal") {
    res_fixed <- lfcShrink(dds_rep,
                           contrast = c("Tissue", "lesional psoriatic skin", "normal skin"),
                           res = res, type = "normal", quiet = TRUE)
  } else {
    res_fixed <- lfcShrink(dds_rep, coef = coef_name, res = res, type = "apeglm", quiet = TRUE)
  }

  rep_flag <- mcols(dds_de)$replace
  rep_flag[is.na(rep_flag)] <- FALSE
  tested <- !is.na(res$padj)
  sig <- tested & (res$padj < 0.05)

  b <- res_buggy$log2FoldChange
  f <- res_fixed$log2FoldChange
  u <- res$log2FoldChange
  delta <- f - b
  abs_delta <- abs(delta)

  valid_bf <- !is.na(b) & !is.na(f) & (b != 0) & (f != 0)
  flip_all <- valid_bf & (sign(b) != sign(f))
  flip_sig <- flip_all & sig
  sig_d1 <- sig & !is.na(abs_delta) & (abs_delta >= 1.0)

  # Author published thresholds (from traditional_de_comparison.R: 10e-32 = 1e-31, 10e-6 = 1e-5)
  n_strict_b  <- sum(b > 2   & !is.na(res$padj)   & res$padj < 1e-31, na.rm = TRUE)
  n_default_b <- sum(b > 2   & !is.na(res$pvalue) & res$pvalue < 1e-5, na.rm = TRUE)
  n_relaxed_b <- sum(b > 0.5 & !is.na(res$padj)   & res$padj < 0.05, na.rm = TRUE)
  n_strict_f  <- sum(f > 2   & !is.na(res$padj)   & res$padj < 1e-31, na.rm = TRUE)
  n_default_f <- sum(f > 2   & !is.na(res$pvalue) & res$pvalue < 1e-5, na.rm = TRUE)
  n_relaxed_f <- sum(f > 0.5 & !is.na(res$padj)   & res$padj < 0.05, na.rm = TRUE)

  # Orthogonal validation: limma-voom + Wilcoxon AUC on DESeq2 normalized counts
  design_mat <- model.matrix(~ Tissue, data = coldata)
  v <- limma::voom(cnt, design_mat, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design_mat))
  voom_lfc <- fit$coefficients[, 2]

  norm_cnt <- counts(dds_de, normalized = TRUE)
  is_case <- coldata$Tissue == "lesional psoriatic skin"
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  calc_auc <- function(vals) {
    r <- rank(vals)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  # Published Data S2 cross-check
  pub_check <- NULL
  if (!is.null(pub_table)) {
    ov <- intersect(rownames(res), rownames(pub_table))
    p_lfc <- pub_table[ov, "log2FoldChange"]
    b_ov  <- setNames(b, rownames(res))[ov]
    f_ov  <- setNames(f, rownames(res))[ov]
    rep_ov <- setNames(rep_flag, rownames(res))[ov]
    ok_all <- !is.na(p_lfc) & !is.na(b_ov) & !is.na(f_ov)
    ok_rep <- ok_all & rep_ov
    sf_ids <- rownames(res)[flip_sig]
    sf_ov <- intersect(sf_ids, rownames(pub_table))
    pub_buggy_match <- sum(sign(pub_table[sf_ov, "log2FoldChange"]) == sign(setNames(b, rownames(res))[sf_ov]), na.rm = TRUE)
    pub_fixed_match <- sum(sign(pub_table[sf_ov, "log2FoldChange"]) == sign(setNames(f, rownames(res))[sf_ov]), na.rm = TRUE)
    pub_check <- list(
      n_pub_rows = nrow(pub_table),
      n_overlap_genes = length(ov),
      spearman_all_buggy = round(cor(p_lfc[ok_all], b_ov[ok_all], method = "spearman"), 6),
      spearman_all_fixed = round(cor(p_lfc[ok_all], f_ov[ok_all], method = "spearman"), 6),
      spearman_replaced_buggy = round(cor(p_lfc[ok_rep], b_ov[ok_rep], method = "spearman"), 6),
      spearman_replaced_fixed = round(cor(p_lfc[ok_rep], f_ov[ok_rep], method = "spearman"), 6),
      median_abs_diff_all_buggy = round(median(abs(p_lfc[ok_all] - b_ov[ok_all])), 6),
      median_abs_diff_all_fixed = round(median(abs(p_lfc[ok_all] - f_ov[ok_all])), 6),
      median_abs_diff_replaced_buggy = round(median(abs(p_lfc[ok_rep] - b_ov[ok_rep])), 6),
      median_abs_diff_replaced_fixed = round(median(abs(p_lfc[ok_rep] - f_ov[ok_rep])), 6),
      n_sig_flips_in_pub = length(sf_ov),
      pub_matches_buggy_sign_on_sig_flips = pub_buggy_match,
      pub_matches_fixed_sign_on_sig_flips = pub_fixed_match
    )
    cat(sprintf("  PUB Data S2 check (n=%d, rep=%d): spearman_rep buggy=%.6f vs fixed=%.6f | med|diff|_rep buggy=%.6f vs fixed=%.6f | sig_flips match buggy=%d/%d fixed=%d/%d\n",
                length(ov), sum(ok_rep),
                pub_check$spearman_replaced_buggy, pub_check$spearman_replaced_fixed,
                pub_check$median_abs_diff_replaced_buggy, pub_check$median_abs_diff_replaced_fixed,
                pub_buggy_match, length(sf_ov), pub_fixed_match, length(sf_ov)))
  }

  sig_flip_idx <- which(flip_sig)
  voom_fixed <- 0L
  wilcox_fixed <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (k in seq_along(ord)) {
      i <- ord[k]
      gid <- rownames(res)[i]
      vl <- as.numeric(voom_lfc[gid])
      auc <- calc_auc(norm_cnt[gid, ])
      if (!is.na(vl) && sign(vl) == sign(f[i])) voom_fixed <- voom_fixed + 1L
      if (!is.na(auc) && ((auc > 0.5 && f[i] > 0) || (auc < 0.5 && f[i] < 0))) wilcox_fixed <- wilcox_fixed + 1L
      if (k <= 25) {
        rec <- list(
          gene = gid,
          baseMean = round(as.numeric(res$baseMean[i]), 3),
          padj = signif(as.numeric(res$padj[i]), 4),
          pvalue = signif(as.numeric(res$pvalue[i]), 4),
          lfc_unshrunk = round(as.numeric(u[i]), 4),
          wald_stat = round(as.numeric(res$stat[i]), 4),
          lfc_buggy_default = round(as.numeric(b[i]), 4),
          lfc_fixed_replaced = round(as.numeric(f[i]), 4),
          abs_delta = round(as.numeric(abs_delta[i]), 4),
          direction_buggy = ifelse(b[i] > 0, "UP (❌)", "DOWN (❌)"),
          direction_fixed = ifelse(f[i] > 0, "UP (✅)", "DOWN (✅)"),
          voom_lfc = round(vl, 4),
          wilcoxon_auc = round(auc, 4)
        )
        if (!is.null(pub_table) && gid %in% rownames(pub_table)) {
          rec$pub_lfc <- round(as.numeric(pub_table[gid, "log2FoldChange"]), 4)
          rec$pub_padj <- signif(as.numeric(pub_table[gid, "padj"]), 4)
        }
        top_flips[[length(top_flips) + 1]] <- rec
      }
    }
  }

  max_d_sig <- if (any(sig & !is.na(abs_delta))) max(abs_delta[sig], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0

  out <- list(
    label = label,
    shrinkage_type = shrink_type,
    n_genes_input = nrow(cnt),
    n_genes_tested = sum(tested),
    n_replaced = sum(rep_flag),
    n_replaced_sig = sum(rep_flag & sig),
    n_total_flips = sum(flip_all),
    n_sig_flips = sum(flip_sig),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = round(max_d_sig, 4),
    max_abs_delta_all = round(max_d_all, 4),
    voom_fixed = voom_fixed,
    voom_total = sum(flip_sig),
    wilcox_fixed = wilcox_fixed,
    wilcox_total = sum(flip_sig),
    author_thresholds_buggy = list(strict = n_strict_b, default = n_default_b, relaxed = n_relaxed_b),
    author_thresholds_fixed = list(strict = n_strict_f, default = n_default_f, relaxed = n_relaxed_f),
    published_table_crosscheck = pub_check,
    top_sig_flips = top_flips
  )

  cat(sprintf("  tested=%d | replaced=%d (sig=%d) | flips=%d | sig_flips=%d | sig|d|>=1=%d | max|d|_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
              out$n_genes_tested, out$n_replaced, out$n_replaced_sig,
              out$n_total_flips, out$n_sig_flips, out$n_sig_delta_ge_1,
              out$max_abs_delta_sig, voom_fixed, out$n_sig_flips, wilcox_fixed, out$n_sig_flips))
  cat(sprintf("  author DE counts buggy=(strict:%d, def:%d, relax:%d) vs fixed=(strict:%d, def:%d, relax:%d) [paper: 117, 135, 904]\n",
              n_strict_b, n_default_b, n_relaxed_b, n_strict_f, n_default_f, n_relaxed_f))
  out
}

res_primary <- run_audit(mat_exact, g, "SRP035988_exact_5401_author_normal", "normal", pub_df)
res_apeglm  <- run_audit(mat_exact, g, "SRP035988_exact_5401_sensitivity_apeglm", "apeglm", pub_df)

all_out <- list(
  pmcid = "PMC10382942",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  sample_counts = as.list(table(g)),
  primary = res_primary,
  sensitivity_apeglm = res_apeglm
)

writeLines(jsonlite::toJSON(all_out, auto_unbox = TRUE, pretty = TRUE), out_json)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("Wrote JSON to:", out_json, "\n")
