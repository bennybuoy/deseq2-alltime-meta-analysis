#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12995289)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12995289
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12995289")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_result.json")

# Unzip eLife Source Data 1 if needed
sd_dir <- file.path(data_dir, "source_data_1")
if (!dir.exists(sd_dir)) {
  unzip(file.path(data_dir, "elife-108825-data1-v1.zip"), exdir = sd_dir)
}

# Parse GSE310044_series_matrix.txt.gz for exact sample metadata
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE310044_series_matrix.txt.gz")))
get_sm_row <- function(prefix, idx = 1) {
  hits <- sm_lines[startsWith(sm_lines, prefix)]
  vals <- strsplit(hits[idx], "\t")[[1]][-1]
  gsub('^"|"$', "", vals)
}
gsms <- get_sm_row("!Sample_geo_accession", 1)
titles <- get_sm_row("!Sample_title", 1)
tissues_all <- sub("^tissue: ", "", get_sm_row("!Sample_characteristics_ch1", 1))
treats_all <- sub("^treatment: ", "", get_sm_row("!Sample_characteristics_ch1", 3))
lib_all <- sub("_.*", "", sub("^Library name: ", "", get_sm_row("!Sample_description", 1)))

meta_all <- data.frame(
  gsm = gsms,
  title = titles,
  lib = lib_all,
  tissue = tissues_all,
  treat = treats_all,
  diet = factor(ifelse(startsWith(treats_all, "metr"), "MetR", "Ctrl"), levels = c("Ctrl", "MetR")),
  temperature = factor(ifelse(endsWith(treats_all, "ce"), "CE", "RT"), levels = c("RT", "CE")),
  stringsAsFactors = FALSE
)

# Pure-R ashr-like normal scale-mixture EB shrinkage (Stephens 2017) for forensic cross-check against eLife Source Data 1
fit_ashr <- function(bhat, se) {
  ok <- is.finite(bhat) & is.finite(se) & se > 0
  x <- bhat[ok]; s <- se[ok]
  smin <- min(s) / 10
  smax <- max(2 * sqrt(max(x^2 - s^2, 0.01)), 8 * smin)
  K <- 25
  sk <- c(0, smin * (smax / smin)^seq(0, 1, length.out = K - 1))
  V <- outer(s^2, sk^2, "+")
  L <- dnorm(matrix(x, length(x), K), 0, sqrt(V))
  pi_k <- rep(1 / K, K)
  for (it in 1:150) {
    W <- sweep(L, 2, pi_k, "*")
    W <- W / pmax(rowSums(W), 1e-300)
    pi_k <- colMeans(W)
  }
  shrink_fac <- sweep(1 / V, 2, sk^2, "*")
  pm <- rowSums(W * shrink_fac) * x
  out <- rep(NA_real_, length(bhat))
  out[ok] <- pm
  out
}

read_count_mat <- function(fn) {
  df <- read.delim(gzfile(file.path(data_dir, fn)), check.names = FALSE, stringsAsFactors = FALSE)
  gids <- as.character(df[[1]])
  mat <- as.matrix(df[, -1, drop = FALSE])
  rownames(mat) <- gids
  storage.mode(mat) <- "numeric"
  mat_int <- round(mat)
  storage.mode(mat_int) <- "integer"
  mat_int
}

mat_liver <- read_count_mat("GSE310044_Matrix_Raw_counts_wSalmon_Liver.txt.gz")
mat_ibat_iwat <- read_count_mat("GSE310044_Matrix_Raw_counts_wSalmon_iBAT_iWAT.txt.gz")
mat_ewat <- read_count_mat("GSE310044_Matrix_Raw_counts_wSalmon_eWAT.txt.gz")

run_tissue <- function(tissue_name, full_mat, pub_xlsx) {
  cat("\n============================================================\n")
  cat("TISSUE:", tissue_name, "\n")
  libs <- sub("_.*", "", colnames(full_mat))
  idx <- match(libs, meta_all$lib)
  stopifnot(!any(is.na(idx)))
  sub_meta <- meta_all[idx, ]
  keep_t <- sub_meta$tissue == tissue_name
  mat <- full_mat[, keep_t, drop = FALSE]
  cd <- sub_meta[keep_t, ]
  rownames(cd) <- colnames(mat)

  cat("Cell sizes (diet x temperature):\n")
  print(table(cd$diet, cd$temperature))

  # Methods: "Genes with fewer than 10 total counts across all samples were excluded prior to normalization."
  keep_g <- rowSums(mat) >= 10
  mat <- mat[keep_g, , drop = FALSE]

  # Interaction model: ~ diet + temperature + diet:temperature
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ diet + temperature + diet:temperature)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  counts(dds_rep) <- counts(dds, replaced = TRUE)

  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # limma-voom on identical 2x2 design
  dge <- calcNormFactors(DGEList(counts = mat))
  design <- model.matrix(~ diet + temperature + diet:temperature, data = cd)
  v <- voom(dge, design, plot = FALSE)
  fit <- eBayes(lmFit(v, design))

  norm_cts <- counts(dds, normalized = TRUE)

  # Evaluate the 3 direct coefficients of ~ diet + temperature + diet:temperature:
  # 1) temperature_CE_vs_RT (= Ctrl_CE vs Ctrl_RT)
  # 2) diet_MetR_vs_Ctrl (= MetR_RT vs Ctrl_RT)
  # 3) dietMetR.temperatureCE (= interaction)
  # Plus MetR_CE vs Ctrl_RT using 4-level group factor (identical fitted values & Cook's replacement!)
  coef_specs <- list(
    list(name = "Ctrl_CEvsCtrl_RT", coef = "temperature_CE_vs_RT", voom_col = "temperatureCE",
         g1 = which(cd$diet == "Ctrl" & cd$temperature == "CE"),
         g0 = which(cd$diet == "Ctrl" & cd$temperature == "RT")),
    list(name = "MetR_RTvsCtrl_RT", coef = "diet_MetR_vs_Ctrl", voom_col = "dietMetR",
         g1 = which(cd$diet == "MetR" & cd$temperature == "RT"),
         g0 = which(cd$diet == "Ctrl" & cd$temperature == "RT")),
    list(name = "interaction", coef = "dietMetR.temperatureCE", voom_col = "dietMetR:temperatureCE",
         g1 = NULL, g0 = NULL)
  )

  # Also fit 4-level group model (exact reparameterization of 2x2 interaction) for MetR_CEvsCtrl_RT
  cd$group <- factor(paste0(cd$diet, "_", cd$temperature), levels = c("Ctrl_RT", "Ctrl_CE", "MetR_RT", "MetR_CE"))
  dds_grp <- DESeq(DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ group), quiet = TRUE)
  dds_grp_rep <- dds_grp
  counts(dds_grp_rep) <- counts(dds_grp, replaced = TRUE)
  design_grp <- model.matrix(~ group, data = cd)
  fit_grp <- eBayes(lmFit(voom(dge, design_grp, plot = FALSE), design_grp))

  contrast_results <- list()

  eval_one <- function(cname, d_obj, d_rep, coef_nm, v_lfc_vec, g1, g0, pub_sheet) {
    ru <- results(d_obj, name = coef_nm, alpha = 0.05)
    rb <- lfcShrink(d_obj, coef = coef_nm, type = "apeglm", quiet = TRUE)
    rf <- lfcShrink(d_rep, coef = coef_nm, type = "apeglm", quiet = TRUE)
    ash_lfc <- fit_ashr(ru$log2FoldChange, ru$lfcSE)
    rep_fl <- mcols(d_obj)$replace
    if (is.null(rep_fl)) rep_fl <- rep(FALSE, nrow(d_obj))
    rep_fl[is.na(rep_fl)] <- FALSE

    df <- data.frame(
      ensembl = rownames(d_obj),
      ensembl_base = sub("\\..*", "", rownames(d_obj)),
      baseMean = rb$baseMean,
      unshrunk_lfc = ru$log2FoldChange,
      wald_stat = ru$stat,
      buggy_lfc = rb$log2FoldChange,
      fixed_lfc = rf$log2FoldChange,
      ashr_lfc = ash_lfc,
      pvalue = rb$pvalue,
      padj = rb$padj,
      replaced = rep_fl,
      voom_lfc = as.numeric(v_lfc_vec[rownames(d_obj)]),
      stringsAsFactors = FALSE
    )
    df$abs_delta <- abs(df$fixed_lfc - df$buggy_lfc)
    df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) * sign(df$fixed_lfc) < 0)
    df$sig05 <- !is.na(df$padj) & df$padj < 0.05

    if (!is.null(g1) && !is.null(g0)) {
      nc <- counts(d_obj, normalized = TRUE)
      n1 <- length(g1); n0 <- length(g0)
      df$wilcox_auc <- apply(nc, 1, function(x) {
        r <- rank(c(x[g1], x[g0]))
        (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
      })
    } else {
      # Interaction contrast: rank-based DID check
      df$wilcox_auc <- NA_real_
    }

    # Cross-check with published eLife Source Data 1 sheet!
    pub_df <- read_excel(pub_xlsx, sheet = pub_sheet)
    pub_df$ensembl_base <- sub("\\..*", "", as.character(pub_df$ensembl))
    m <- merge(df, pub_df[, c("ensembl_base", "gene_name", "baseMean", "log2FC", "padj")],
               by = "ensembl_base", suffixes = c("", "_pub"))
    r_b_pub <- if (nrow(m) >= 5) cor(m$buggy_lfc, as.numeric(m$log2FC), method = "spearman", use = "complete") else NA_real_
    r_f_pub <- if (nrow(m) >= 5) cor(m$fixed_lfc, as.numeric(m$log2FC), method = "spearman", use = "complete") else NA_real_
    r_a_pub <- if (nrow(m) >= 5) cor(m$ashr_lfc, as.numeric(m$log2FC), method = "spearman", use = "complete") else NA_real_
    med_b_pub <- if (nrow(m) >= 5) median(abs(m$buggy_lfc - as.numeric(m$log2FC)), na.rm = TRUE) else NA_real_
    med_f_pub <- if (nrow(m) >= 5) median(abs(m$fixed_lfc - as.numeric(m$log2FC)), na.rm = TRUE) else NA_real_
    med_a_pub <- if (nrow(m) >= 5) median(abs(m$ashr_lfc - as.numeric(m$log2FC)), na.rm = TRUE) else NA_real_

    sf <- df[df$sig05 & df$sign_flip, ]
    sf <- sf[order(-sf$abs_delta), ]
    if (nrow(sf) > 0) {
      sf <- merge(sf, pub_df[, c("ensembl_base", "gene_name", "log2FC", "padj")],
                  by = "ensembl_base", all.x = TRUE, suffixes = c("", "_pub"))
      sf <- sf[order(-sf$abs_delta), ]
    }

    voom_ag <- if (nrow(sf) > 0) sum(sign(sf$voom_lfc) == sign(sf$fixed_lfc), na.rm = TRUE) else 0L
    auc_ag <- if (nrow(sf) > 0 && !all(is.na(sf$wilcox_auc))) sum(sign(sf$wilcox_auc - 0.5) == sign(sf$fixed_lfc), na.rm = TRUE) else NA_integer_

    cat(sprintf("  [%s] tested=%d replaced=%d flips=%d sig05_flips=%d sig_d>=1=%d max|d|_sig=%.4f | voom=%d/%d auc=%s | pub(n=%d) r_b=%.5f r_f=%.5f med_b=%.4f med_f=%.4f\n",
                cname, nrow(df), sum(df$replaced), sum(df$sign_flip), nrow(sf),
                sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE),
                if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
                voom_ag, nrow(sf), ifelse(is.na(auc_ag), "NA", paste0(auc_ag, "/", nrow(sf))),
                nrow(m), r_b_pub, r_f_pub, med_b_pub, med_f_pub))
    if (nrow(sf) > 0) {
      print(head(sf[, c("ensembl_base", "gene_name", "padj", "wald_stat", "log2FC", "buggy_lfc", "fixed_lfc", "abs_delta", "voom_lfc", "wilcox_auc")], 10))
    }

    list(
      contrast = cname,
      n_genes_tested = nrow(df),
      n_replaced = as.integer(sum(df$replaced)),
      n_total_flips = as.integer(sum(df$sign_flip)),
      n_sig_flips = nrow(sf),
      n_sig_delta_ge_1 = as.integer(sum(df$sig05 & df$abs_delta >= 1, na.rm = TRUE)),
      max_abs_delta_sig = if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
      voom_agree = as.integer(voom_ag),
      auc_agree = auc_ag,
      pub_overlap = nrow(m),
      pub_spearman_buggy = r_b_pub,
      pub_spearman_fixed = r_f_pub,
      pub_spearman_ashr = r_a_pub,
      pub_med_diff_buggy = med_b_pub,
      pub_med_diff_fixed = med_f_pub,
      pub_med_diff_ashr = med_a_pub,
      sig_flip_genes = if (nrow(sf) > 0) head(sf, 20) else list()
    )
  }

  for (sp in coef_specs) {
    contrast_results[[sp$name]] <- eval_one(sp$name, dds, dds_rep, sp$coef, fit$coefficients[, sp$voom_col], sp$g1, sp$g0, sp$name)
  }
  contrast_results[["MetR_CEvsCtrl_RT"]] <- eval_one(
    "MetR_CEvsCtrl_RT", dds_grp, dds_grp_rep, "group_MetR_CE_vs_Ctrl_RT",
    fit_grp$coefficients[, "groupMetR_CE"],
    which(cd$group == "MetR_CE"), which(cd$group == "Ctrl_RT"), "MetR_CEvsCtrl_RT"
  )

  list(
    tissue = tissue_name,
    n_samples = ncol(mat),
    cell_sizes = as.list(as.integer(table(cd$group))),
    cell_names = names(table(cd$group)),
    contrasts = contrast_results
  )
}

res_all <- list(
  pmcid = "PMC12995289",
  accession = "GSE310044 + eLife Source Data 1 (elife-108825-data1-v1.zip)",
  design = "~ diet + temperature + diet:temperature (2x2 interaction; 4-level group for MetR_CE vs Ctrl_RT)",
  tissues = list(
    Liver = run_tissue("Liver", mat_liver, file.path(sd_dir, "allDEGs_Liver.xlsx")),
    iBAT  = run_tissue("iBAT",  mat_ibat_iwat, file.path(sd_dir, "allDEGs_iBAT.xlsx")),
    iWAT  = run_tissue("iWAT",  mat_ibat_iwat, file.path(sd_dir, "allDEGs_iWAT.xlsx")),
    eWAT  = run_tissue("eWAT",  mat_ewat, file.path(sd_dir, "allDEGs_eWAT.xlsx"))
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(res_all, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 10)
cat("\nDONE writing:", out_json, "\n")
