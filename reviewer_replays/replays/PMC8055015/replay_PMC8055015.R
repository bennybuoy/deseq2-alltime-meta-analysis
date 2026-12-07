#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8055015)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8055015
# ---------------------------------------------------------------------------
# Standalone Replay Script: PMC8055015
# Paper: Mironov et al., PLoS Computational Biology (2021), DOI: 10.1371/journal.pcbi.1008329
# Title: The comprehensive catalogue of human tandem alternative splice sites (TASS)
# Data: GTEx v7 gene read counts (GTEx_Analysis_2016-01-15_v7_RNASeQCv1.1.8_gene_reads.gct.gz; 51 tissues = 11,215 samples)
# Scope: Exact 103 RBPs (S4 Table) + 500 stratified expressed background genes (603 genes total),
#        with exact DESeq2 median-of-ratios sizeFactors computed across all 56,202 GTEx v7 genes.
# Benchmark: S5 Table published apeglm-shrunk RBP log2FoldChange (delta_RBP_t) across GTEx v7 tissues.
# Design: ~ is_tissue (each tissue vs all other 50 tissues; ref = "other")
# Audit: DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain bug (buggy default vs replaced-counts fix)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8055015")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8055015", "replay_PMC8055015.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | R %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            R.version.string))

# 1. Load precomputed exact 56,202-gene sizeFactors & tissue labels (11,215 samples across 51 S3 tissues)
sf_df <- fread(file.path(data_dir, "gtex_v7_sizefactors_51tissues.tsv"), data.table = FALSE)
rownames(sf_df) <- sf_df$SAMPID

# 2. Load S5 Table benchmarks
s5_df <- fread(file.path(data_dir, "S5_benchmarks.tsv"), data.table = FALSE)

# 3. Load compact integer count matrix (all 103 RBPs + 500 evenly-spaced expressed bg genes = 603 genes x 11,215 samples)
dt <- fread(file.path(data_dir, "gtex_v7_rbp_plus_bg.tsv.gz"), data.table = FALSE)
rbp_idx <- which(as.integer(dt$is_rbp) == 1L)
bg_idx_all <- which(as.integer(dt$is_rbp) == 0L)
bg_keep <- bg_idx_all[round(seq(1, length(bg_idx_all), length.out = 500))]
keep_rows <- c(rbp_idx, bg_keep)
dt <- dt[keep_rows, , drop = FALSE]

gene_ids <- as.character(dt$gene_id)
symbols  <- as.character(dt$symbol)
is_rbp   <- as.integer(dt$is_rbp) == 1L
mat <- as.matrix(dt[, -(1:3), drop = FALSE])
storage.mode(mat) <- "integer"
rownames(mat) <- gene_ids
rm(dt); gc()

stopifnot(identical(colnames(mat), sf_df$SAMPID))
cat(sprintf("Loaded GTEx v7 compact matrix: %d genes (%d RBPs + %d bg) x %d samples\n",
            nrow(mat), sum(is_rbp), sum(!is_rbp), ncol(mat)))
flush.console()

# Flagship tissues spanning highest S3/S5 coverage & diverse sample sizes
target_tissues <- c("Testis", "Liver", "Muscle - Skeletal")

run_tissue_audit <- function(tiss_name) {
  t0 <- proc.time()[["elapsed"]]
  cd <- data.frame(
    is_tissue = factor(ifelse(sf_df$SMTSD == tiss_name, "target", "other"), levels = c("other", "target")),
    row.names = sf_df$SAMPID
  )
  n_trt <- sum(cd$is_tissue == "target")
  n_ref <- sum(cd$is_tissue == "other")

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ is_tissue)
  sizeFactors(dds) <- sf_df$sizeFactor
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)
  n_replaced_rbp   <- sum(replaced_flag & is_rbp)

  coef_name <- "is_tissue_target_vs_other"
  res_un  <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # limma-voom (using exact precomputed library sizes proportional to sizeFactors)
  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ is_tissue, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))
  voom_lfc <- fit_v$coefficients[, "is_tissuetarget"]

  idx_trt <- which(cd$is_tissue == "target")
  idx_ref <- which(cd$is_tissue == "other")

  padj_v  <- res_un$padj
  pval_v  <- res_un$pvalue
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_un  <- res_un$log2FoldChange
  bmean   <- res_un$baseMean

  # RBP-specific BH FDR across the 103 RBPs (matching paper's 103-RBP adjustment)
  rbp_padj <- rep(NA_real_, nrow(dds))
  rbp_padj[is_rbp] <- p.adjust(pval_v[is_rbp], method = "BH")

  summarize_subset <- function(mask, padj_vec, sub_label) {
    tested <- mask & !is.na(padj_vec) & !is.na(lfc_bug) & !is.na(lfc_fix)
    sig <- tested & (padj_vec < 0.05)
    flip_all <- tested & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
    flip_sig <- sig & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
    abs_delta <- abs(lfc_fix - lfc_bug)
    sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
    max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0.0

    sig_flip_idx <- which(flip_sig)
    voom_fixed <- 0L
    voom_total <- 0L
    wilcox_fixed <- 0L
    wilcox_total <- 0L
    top_flips <- list()

    if (length(sig_flip_idx) > 0) {
      # Compute normalized counts only for flipped genes to keep RAM low on 11,215 samples
      ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
      sf_vec <- sizeFactors(dds)
      for (gi in ord) {
        vlfc <- unname(voom_lfc[gi])
        v_agree <- !is.na(vlfc) && vlfc != 0 && (sign(vlfc) == sign(lfc_fix[gi]))
        if (!is.na(vlfc) && vlfc != 0) {
          voom_total <- voom_total + 1L
          if (v_agree) voom_fixed <- voom_fixed + 1L
        }
        nc_row <- as.numeric(mat[gi, ]) / sf_vec
        x_trt <- nc_row[idx_trt]
        x_ref <- nc_row[idx_ref]
        wt <- suppressWarnings(wilcox.test(x_trt, x_ref, exact = FALSE))
        r_all <- rank(c(x_trt, x_ref))
        u_stat <- sum(r_all[seq_along(x_trt)]) - as.numeric(length(x_trt)) * (as.numeric(length(x_trt)) + 1) / 2
        auc_val <- u_stat / (as.numeric(length(x_trt)) * as.numeric(length(x_ref)))
        w_dir <- if (auc_val > 0.5) 1 else if (auc_val < 0.5) -1 else 0
        w_agree <- (w_dir != 0) && (w_dir == sign(lfc_fix[gi]))
        if (w_dir != 0) {
          wilcox_total <- wilcox_total + 1L
          if (w_agree) wilcox_fixed <- wilcox_fixed + 1L
        }
        if (length(top_flips) < 25) {
          top_flips[[length(top_flips) + 1]] <- list(
            gene_id = rownames(dds)[gi],
            gene = symbols[gi],
            is_rbp = is_rbp[gi],
            baseMean = unname(bmean[gi]),
            unshrunk_lfc = unname(lfc_un[gi]),
            buggy_lfc = unname(lfc_bug[gi]),
            fixed_lfc = unname(lfc_fix[gi]),
            abs_delta = unname(abs_delta[gi]),
            padj = unname(padj_vec[gi]),
            replaced = unname(replaced_flag[gi]),
            voom_lfc = vlfc,
            voom_agrees_fixed = v_agree,
            wilcox_auc = auc_val,
            wilcox_p = wt$p.value,
            wilcox_agrees_fixed = w_agree
          )
        }
      }
    }

    list(
      subset = sub_label,
      n_genes_tested = as.integer(sum(tested)),
      n_replaced = as.integer(sum(replaced_flag & mask)),
      n_sig_genes = as.integer(sum(sig)),
      n_total_flips = as.integer(sum(flip_all)),
      n_sig_flips = as.integer(sum(flip_sig)),
      n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
      max_abs_delta_sig = max_abs_delta_sig,
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      top_sig_flips = top_flips
    )
  }

  sub_all <- summarize_subset(rep(TRUE, nrow(dds)), padj_v, paste0("all_", nrow(dds), "_genes"))
  sub_rbp <- summarize_subset(is_rbp, rbp_padj, "103_RBPs")

  # Check S5 Table benchmark parity for this tissue
  s5_sub <- s5_df[s5_df$SMTSD == tiss_name, , drop = FALSE]
  bench <- list()
  if (nrow(s5_sub) > 0) {
    for (r in seq_len(nrow(s5_sub))) {
      sym_r <- s5_sub$RBP[r]
      gi <- which(symbols == sym_r & is_rbp)[1]
      if (!is.na(gi)) {
        bench[[length(bench) + 1]] <- list(
          rbp = sym_r,
          pub_dRBPt = s5_sub$pub_dRBPt[r],
          buggy_lfc = unname(lfc_bug[gi]),
          fixed_lfc = unname(lfc_fix[gi]),
          unshrunk_lfc = unname(lfc_un[gi]),
          rbp_padj = unname(rbp_padj[gi]),
          replaced = unname(replaced_flag[gi])
        )
      }
    }
  }

  dt_sec <- proc.time()[["elapsed"]] - t0
  cat(sprintf("[%-20s] (n=%3d vs %5d) %.1fs | ALL(%d): rep=%d flips=%d sig_flips=%d d>=1=%d max_d=%.4f voom=%d/%d wilcox=%d/%d | RBP(103): rep=%d sig_flips=%d max_d=%.4f\n",
              tiss_name, n_trt, n_ref, dt_sec, nrow(dds),
              sub_all$n_replaced, sub_all$n_total_flips, sub_all$n_sig_flips, sub_all$n_sig_delta_ge_1, sub_all$max_abs_delta_sig,
              sub_all$voom_fixed, sub_all$voom_total, sub_all$wilcox_fixed, sub_all$wilcox_total,
              sub_rbp$n_replaced, sub_rbp$n_sig_flips, sub_rbp$max_abs_delta_sig))
  flush.console()

  list(
    tissue = tiss_name,
    n_trt = as.integer(n_trt),
    n_ref = as.integer(n_ref),
    elapsed_sec = dt_sec,
    all_panel = sub_all,
    rbp_103 = sub_rbp,
    s5_benchmarks = bench
  )
}

res_list <- list()
for (tn in target_tissues) {
  res_list[[tn]] <- run_tissue_audit(tn)
}

out_obj <- list(
  pmcid = "PMC8055015",
  doi = "10.1371/journal.pcbi.1008329",
  journal = "PLoS Computational Biology",
  year = 2021,
  accession = "GTEx v7 (51 S3 tissues = 11,215 samples; 103 RBPs + 500 stratified expressed genes)",
  design = "~ is_tissue (tissue vs all other 50 tissues)",
  shrinkage = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_samples = ncol(mat),
  n_genes_panel = nrow(mat),
  n_rbps = sum(is_rbp),
  tissues = res_list
)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON to:", out_json, "\n")
