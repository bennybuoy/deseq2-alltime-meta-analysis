#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10436499)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10436499
# ---------------------------------------------------------------------------
# Standalone replay script for PMC10436499 (Gremke et al., J Transl Med 2023; DOI: 10.1186/s12967-023-04433-8)
# "Claudin 6 is associated with a short overall survival and a distinct biological profile
#  in esophageal and gastric adenocarcinoma"
# Datasets: TCGA-ESCA (EAC adenocarcinoma vs benign normal) and TCGA-STAD (GAC vs benign normal)
#   staged at <DATA_DIR>{ESCA_clean.rds, STAD_clean.rds}
#   + GDC API histology table <DATA_DIR>
# Design: Pairwise tumor-subgroup (CLDN6-high or CLDN6-low) vs benign tissue (~ group)
#   using DESeq2 + lfcShrink(type = "apeglm"), comparing buggy default (❌) vs replaced-counts (✅).
# Paper cutoffs: EAC top 14/89 (15.7%) CLDN6-high vs bottom 75/89 (84.3%) CLDN6-low vs benign;
#                GAC top 68/371 (18.3%) CLDN6-high vs bottom 303/371 (81.7%) CLDN6-low vs benign;
#                Wald test with Bonferroni & BH padj < 0.05, |log2FC| >= 1.5.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

tcga_dir <- Sys.getenv("TCGA_RDS_DIR", Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"))
data_dir <- Sys.getenv("PMC10436499_DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10436499"))
out_json <- Sys.getenv("PMC10436499_OUT_JSON", file.path(data_dir, "replay_PMC10436499_out.json"))

cat("=== PMC10436499 Replay (TCGA-ESCA EAC & TCGA-STAD GAC, CLDN6 high/low vs benign) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

run_contrast <- function(cnt_mat, group_vec, gene_map, label) {
  cat(sprintf("\n--- Contrast: %s (case=%d vs benign=%d, input_genes=%d) ---\n",
              label, sum(group_vec == "Tumor"), sum(group_vec == "Benign"), nrow(cnt_mat)))
  keep <- rowSums(cnt_mat) > 0
  cnt <- cnt_mat[keep, , drop = FALSE]
  storage.mode(cnt) <- "integer"

  coldata <- data.frame(
    sample = colnames(cnt),
    group = factor(group_vec, levels = c("Benign", "Tumor")),
    row.names = colnames(cnt)
  )

  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, name = "group_Tumor_vs_Benign")

  # Buggy default lfcShrink (❌)
  res_buggy <- lfcShrink(dds, coef = "group_Tumor_vs_Benign", res = res, type = "apeglm", quiet = TRUE)

  # Fixed replacement-consistent lfcShrink (✅)
  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fixed <- lfcShrink(dds_rep, coef = "group_Tumor_vs_Benign", res = res, type = "apeglm", quiet = TRUE)

  rep_flag <- mcols(dds)$replace
  rep_flag[is.na(rep_flag)] <- FALSE
  tested <- !is.na(res$padj)
  sig_bh <- tested & (res$padj < 0.05)
  padj_bonf <- p.adjust(res$pvalue, method = "bonferroni")
  sig_bonf <- !is.na(padj_bonf) & (padj_bonf < 0.05)

  b <- res_buggy$log2FoldChange
  f <- res_fixed$log2FoldChange
  u <- res$log2FoldChange
  delta <- f - b
  abs_delta <- abs(delta)

  valid_bf <- !is.na(b) & !is.na(f) & (b != 0) & (f != 0)
  flip_all <- valid_bf & (sign(b) != sign(f))
  flip_sig <- flip_all & sig_bh
  flip_bonf <- flip_all & sig_bonf
  sig_d1 <- sig_bh & !is.na(abs_delta) & (abs_delta >= 1.0)

  # Table 4 comparison counts (Bonferroni < 0.05 & |lfc| >= 1.5)
  n_up_bonf_b <- sum(sig_bonf & !is.na(b) & b >= 1.5)
  n_dn_bonf_b <- sum(sig_bonf & !is.na(b) & b <= -1.5)
  n_up_bonf_f <- sum(sig_bonf & !is.na(f) & f >= 1.5)
  n_dn_bonf_f <- sum(sig_bonf & !is.na(f) & f <= -1.5)

  # Orthogonal validation: limma-voom + Wilcoxon AUC on DESeq2 normalized counts
  design_mat <- model.matrix(~ group, data = coldata)
  v <- limma::voom(cnt, design_mat, plot = FALSE)
  fit <- limma::eBayes(limma::lmFit(v, design_mat))
  voom_lfc <- fit$coefficients[, 2]

  norm_cnt <- counts(dds, normalized = TRUE)
  is_case <- coldata$group == "Tumor"
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  calc_auc <- function(vals) {
    r <- rank(vals)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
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
      gname <- unname(gene_map[gid])
      if (is.na(gname)) gname <- gid
      vl <- as.numeric(voom_lfc[gid])
      auc <- calc_auc(norm_cnt[gid, ])
      if (!is.na(vl) && sign(vl) == sign(f[i])) voom_fixed <- voom_fixed + 1L
      if (!is.na(auc) && ((auc > 0.5 && f[i] > 0) || (auc < 0.5 && f[i] < 0))) wilcox_fixed <- wilcox_fixed + 1L
      if (k <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = gid,
          gene_name = gname,
          baseMean = round(as.numeric(res$baseMean[i]), 3),
          padj = signif(as.numeric(res$padj[i]), 6),
          padj_bonf = signif(as.numeric(padj_bonf[i]), 6),
          lfc_unshrunk = signif(as.numeric(u[i]), 6),
          wald_stat = round(as.numeric(res$stat[i]), 4),
          lfc_buggy_default = signif(as.numeric(b[i]), 6),
          lfc_fixed_replaced = signif(as.numeric(f[i]), 6),
          abs_delta = round(as.numeric(abs_delta[i]), 4),
          direction_buggy = ifelse(b[i] > 0, "UP (❌)", "DOWN (❌)"),
          direction_fixed = ifelse(f[i] > 0, "UP (✅)", "DOWN (✅)"),
          voom_lfc = round(vl, 4),
          wilcoxon_auc = round(auc, 4)
        )
      }
    }
  }

  max_d_sig <- if (any(sig_bh & !is.na(abs_delta))) max(abs_delta[sig_bh], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0

  out <- list(
    label = label,
    n_tumor = sum(group_vec == "Tumor"),
    n_benign = sum(group_vec == "Benign"),
    n_genes_tested = sum(tested),
    n_sig_bh = sum(sig_bh),
    n_sig_bonf = sum(sig_bonf),
    n_replaced = sum(rep_flag),
    n_replaced_sig_bh = sum(rep_flag & sig_bh),
    n_total_flips = sum(flip_all),
    n_sig_flips = sum(flip_sig),
    n_sig_flips_bonf = sum(flip_bonf),
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = round(max_d_sig, 4),
    max_abs_delta_all = round(max_d_all, 4),
    voom_fixed = voom_fixed,
    voom_total = sum(flip_sig),
    wilcox_fixed = wilcox_fixed,
    wilcox_total = sum(flip_sig),
    table4_bonf_up_buggy = n_up_bonf_b,
    table4_bonf_dn_buggy = n_dn_bonf_b,
    table4_bonf_up_fixed = n_up_bonf_f,
    table4_bonf_dn_fixed = n_dn_bonf_f,
    top_sig_flips = top_flips
  )

  cat(sprintf("  tested=%d | sig_bh=%d | sig_bonf=%d (up=%d/%d dn=%d/%d) | replaced=%d | flips=%d | sig_flips=%d (bonf=%d) | sig|d|>=1=%d | max|d|_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
              out$n_genes_tested, out$n_sig_bh, out$n_sig_bonf,
              n_up_bonf_b, n_up_bonf_f, n_dn_bonf_b, n_dn_bonf_f,
              out$n_replaced, out$n_total_flips, out$n_sig_flips, out$n_sig_flips_bonf,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig,
              voom_fixed, out$n_sig_flips, wilcox_fixed, out$n_sig_flips))
  out
}

# === 1. TCGA-ESCA (EAC adenocarcinoma vs benign esophageal tissue) ===
esca <- readRDS(file.path(tcga_dir, "ESCA_clean.rds"))
hist_df <- read.delim(file.path(data_dir, "esca_histology.tsv"), stringsAsFactors = FALSE)
eac_patients <- hist_df$patient_id[grepl("adenocarcinoma", hist_df$primary_diagnosis, ignore.case = TRUE)]

sm_e <- esca$sample_meta
gi_e <- esca$gene_info
pc_e <- gi_e$gene_type == "protein_coding"
gene_map_e <- setNames(gi_e$gene_name, gi_e$gene_id)

idx_eac_t <- which(sm_e$sample_type_code == "01" & sm_e$patient_id %in% eac_patients)
idx_eac_n <- which(sm_e$sample_type_code == "11")
cat(sprintf("TCGA-ESCA: %d EAC primary tumors (matched histology) + %d benign normals\n",
            length(idx_eac_t), length(idx_eac_n)))

# Rank EAC tumors by CLDN6 CPM (matching paper's 14/89 = 15.73% CLDN6-high cutoff)
cldn6_id <- gi_e$gene_id[gi_e$gene_name == "CLDN6"][1]
lib_e <- colSums(esca$counts[, idx_eac_t, drop = FALSE])
cldn6_cpm_e <- as.numeric(esca$counts[cldn6_id, idx_eac_t]) / lib_e * 1e6
n_eac_high <- round(length(idx_eac_t) * (14 / 89))
ord_e <- order(cldn6_cpm_e, decreasing = TRUE)
idx_eac_hi <- idx_eac_t[ord_e[seq_len(n_eac_high)]]
idx_eac_lo <- idx_eac_t[ord_e[-seq_len(n_eac_high)]]

cnt_e_pc <- esca$counts[pc_e, , drop = FALSE]
res_eac_hi <- run_contrast(
  cnt_e_pc[, c(idx_eac_n, idx_eac_hi), drop = FALSE],
  c(rep("Benign", length(idx_eac_n)), rep("Tumor", length(idx_eac_hi))),
  gene_map_e, "EAC_CLDN6_high_vs_Benign"
)
res_eac_lo <- run_contrast(
  cnt_e_pc[, c(idx_eac_n, idx_eac_lo), drop = FALSE],
  c(rep("Benign", length(idx_eac_n)), rep("Tumor", length(idx_eac_lo))),
  gene_map_e, "EAC_CLDN6_low_vs_Benign"
)

# === 2. TCGA-STAD (GAC vs benign gastric tissue) ===
stad <- readRDS(file.path(tcga_dir, "STAD_clean.rds"))
sm_s <- stad$sample_meta
gi_s <- stad$gene_info
pc_s <- gi_s$gene_type == "protein_coding"
gene_map_s <- setNames(gi_s$gene_name, gi_s$gene_id)

idx_gac_t <- which(sm_s$sample_type_code == "01")
idx_gac_n <- which(sm_s$sample_type_code == "11")
cat(sprintf("\nTCGA-STAD: %d GAC primary tumors + %d benign normals\n",
            length(idx_gac_t), length(idx_gac_n)))

# Rank GAC tumors by CLDN6 CPM (matching paper's 68/371 = 18.33% CLDN6-high cutoff)
cldn6_id_s <- gi_s$gene_id[gi_s$gene_name == "CLDN6"][1]
lib_s <- colSums(stad$counts[, idx_gac_t, drop = FALSE])
cldn6_cpm_s <- as.numeric(stad$counts[cldn6_id_s, idx_gac_t]) / lib_s * 1e6
n_gac_high <- round(length(idx_gac_t) * (68 / 371))
ord_s <- order(cldn6_cpm_s, decreasing = TRUE)
idx_gac_hi <- idx_gac_t[ord_s[seq_len(n_gac_high)]]
idx_gac_lo <- idx_gac_t[ord_s[-seq_len(n_gac_high)]]

cnt_s_pc <- stad$counts[pc_s, , drop = FALSE]
res_gac_hi <- run_contrast(
  cnt_s_pc[, c(idx_gac_n, idx_gac_hi), drop = FALSE],
  c(rep("Benign", length(idx_gac_n)), rep("Tumor", length(idx_gac_hi))),
  gene_map_s, "GAC_CLDN6_high_vs_Benign"
)
res_gac_lo <- run_contrast(
  cnt_s_pc[, c(idx_gac_n, idx_gac_lo), drop = FALSE],
  c(rep("Benign", length(idx_gac_n)), rep("Tumor", length(idx_gac_lo))),
  gene_map_s, "GAC_CLDN6_low_vs_Benign"
)

all_out <- list(
  pmcid = "PMC10436499",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrasts = list(
    EAC_CLDN6_high_vs_Benign = res_eac_hi,
    EAC_CLDN6_low_vs_Benign = res_eac_lo,
    GAC_CLDN6_high_vs_Benign = res_gac_hi,
    GAC_CLDN6_low_vs_Benign = res_gac_lo
  )
)

writeLines(jsonlite::toJSON(all_out, auto_unbox = TRUE, pretty = TRUE, digits = NA), out_json)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("Wrote JSON to:", out_json, "\n")
