#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8614022)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8614022
# ---------------------------------------------------------------------------
# Standalone Replay Script: PMC8614022
# Paper: Little et al., Malaria Journal (2021), DOI: 10.1186/s12936-021-03979-6
# Title: Analysis of pir gene expression across the Plasmodium life cycle
# Data: Springer Additional file 1 (12936_2021_3979_MOESM1_ESM.xlsx; 5,245 P. berghei genes x 127 samples, 18 life-cycle stages)
# Benchmark: Springer Additional file 4 (12936_2021_3979_MOESM4_ESM.xlsx; DESeq2 v1.28.1 + apeglm v1.10.0)
# Design: ~ stage (8 stages have n >= 7: Liv.post48h=17, Asex.Mixed=13, Liv.24h=13, BldMl.Pre3h=12, Ook=9, Sporoz=9, Liv.pre4h=8, Gam=7)
# Audit: DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain bug (buggy default vs replaced-counts fix)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8614022")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8614022", "replay_PMC8614022.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | R %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            R.version.string))

# 1. Load raw integer count matrix (Additional file 1)
raw_df <- as.data.frame(read_excel(file.path(data_dir, "MOESM1.xlsx"), sheet = 1))
gene_ids <- as.character(raw_df[[1]])
mat <- as.matrix(raw_df[, -1, drop = FALSE])
storage.mode(mat) <- "numeric"
rownames(mat) <- gene_ids

is_int <- all(abs(mat - round(mat)) < 1e-6, na.rm = TRUE)
cat(sprintf("Loaded count matrix: %d genes x %d samples | integer=%s\n", nrow(mat), ncol(mat), is_int))
mat <- round(mat)
storage.mode(mat) <- "integer"

# Parse stage and experiment from colnames like E02_Asex-Mixed_1
samp_names <- colnames(mat)
exp_id <- sub("_.*$", "", samp_names)
stage_raw <- sub("^E[0-9]+_", "", sub("_[0-9]+$", "", samp_names))
stage_clean <- make.names(stage_raw)

coldata <- data.frame(
  sample = samp_names,
  experiment = factor(exp_id),
  stage = factor(stage_clean),
  row.names = samp_names,
  stringsAsFactors = FALSE
)

stage_counts <- sort(table(coldata$stage), decreasing = TRUE)
cat("Stage sample counts:\n")
print(stage_counts)

# Load published benchmark (Additional file 4)
pub_df <- as.data.frame(read_excel(file.path(data_dir, "MOESM4.xlsx"), sheet = 1))

# Helper to run buggy vs fixed apeglm + voom & Wilcoxon validation for a given ref & coefs
run_audit_for_ref <- function(ref_level, target_levels) {
  cd <- coldata
  cd$stage <- relevel(cd$stage, ref = ref_level)
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = ~ stage)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)

  # Normalized counts for Wilcoxon AUC
  norm_counts <- counts(dds, normalized = TRUE)

  # limma-voom on same count matrix & design
  dge <- DGEList(counts = mat)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ stage, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))

  out_list <- list()
  for (lvl in target_levels) {
    coef_name <- paste0("stage_", lvl, "_vs_", ref_level)
    if (!(coef_name %in% resultsNames(dds))) {
      warning(paste("Missing coef:", coef_name))
      next
    }
    res_un <- results(dds, name = coef_name)
    res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

    # limma-voom coefficient column name
    voom_col <- paste0("stage", lvl)
    voom_lfc <- fit_v$coefficients[, voom_col]

    # Sample indices for Wilcoxon AUC
    idx_trt <- which(cd$stage == lvl)
    idx_ref <- which(cd$stage == ref_level)

    padj_v <- res_un$padj
    lfc_bug <- res_bug$log2FoldChange
    lfc_fix <- res_fix$log2FoldChange
    lfc_un  <- res_un$log2FoldChange
    bmean   <- res_un$baseMean

    tested <- !is.na(padj_v) & !is.na(lfc_bug) & !is.na(lfc_fix)
    sig <- tested & (padj_v < 0.05)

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
      # Sort by |delta| descending
      ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
      for (gi in ord) {
        gname <- rownames(dds)[gi]
        vlfc <- unname(voom_lfc[gi])
        v_agree <- !is.na(vlfc) && vlfc != 0 && (sign(vlfc) == sign(lfc_fix[gi]))
        if (!is.na(vlfc) && vlfc != 0) {
          voom_total <- voom_total + 1L
          if (v_agree) voom_fixed <- voom_fixed + 1L
        }
        x_trt <- as.numeric(norm_counts[gi, idx_trt])
        x_ref <- as.numeric(norm_counts[gi, idx_ref])
        wt <- suppressWarnings(wilcox.test(x_trt, x_ref, exact = FALSE))
        # AUC = P(trt > ref) + 0.5*P(trt == ref)
        r_all <- rank(c(x_trt, x_ref))
        u_stat <- sum(r_all[seq_along(x_trt)]) - length(x_trt) * (length(x_trt) + 1) / 2
        auc_val <- u_stat / (length(x_trt) * length(x_ref))
        w_dir <- if (auc_val > 0.5) 1 else if (auc_val < 0.5) -1 else 0
        w_agree <- (w_dir != 0) && (w_dir == sign(lfc_fix[gi]))
        if (w_dir != 0) {
          wilcox_total <- wilcox_total + 1L
          if (w_agree) wilcox_fixed <- wilcox_fixed + 1L
        }
        if (length(top_flips) < 25) {
          top_flips[[length(top_flips) + 1]] <- list(
            gene = gname,
            baseMean = unname(bmean[gi]),
            unshrunk_lfc = unname(lfc_un[gi]),
            buggy_lfc = unname(lfc_bug[gi]),
            fixed_lfc = unname(lfc_fix[gi]),
            abs_delta = unname(abs_delta[gi]),
            padj = unname(padj_v[gi]),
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

    # Benchmark check against MOESM4
    pub_sub <- pub_df[pub_df$contrast == coef_name, , drop = FALSE]
    bench_rows <- list()
    if (nrow(pub_sub) > 0) {
      for (r in seq_len(nrow(pub_sub))) {
        g <- as.character(pub_sub$Geneid[r])
        gi <- match(g, rownames(dds))
        if (!is.na(gi)) {
          bench_rows[[length(bench_rows) + 1]] <- list(
            gene = g,
            pub_baseMean = pub_sub$baseMean[r],
            rep_baseMean = unname(bmean[gi]),
            pub_lfc = pub_sub$log2FoldChange[r],
            buggy_lfc = unname(lfc_bug[gi]),
            fixed_lfc = unname(lfc_fix[gi]),
            unshrunk_lfc = unname(lfc_un[gi]),
            pub_fdr = pub_sub$FDR[r],
            rep_padj = unname(padj_v[gi]),
            replaced = unname(replaced_flag[gi])
          )
        }
      }
    }

    cat(sprintf("Contrast %-32s (n=%2d vs %2d): tested=%d | replaced=%d | sig=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
                coef_name, length(idx_trt), length(idx_ref),
                sum(tested), n_replaced_total, sum(sig),
                sum(flip_all), sum(flip_sig), sum(sig_delta_ge_1), max_abs_delta_sig,
                voom_fixed, voom_total, wilcox_fixed, wilcox_total))

    out_list[[coef_name]] <- list(
      contrast = coef_name,
      n_trt = length(idx_trt),
      n_ref = length(idx_ref),
      n_genes_tested = as.integer(sum(tested)),
      n_replaced = as.integer(n_replaced_total),
      n_sig_genes = as.integer(sum(sig)),
      n_total_flips = as.integer(sum(flip_all)),
      n_sig_flips = as.integer(sum(flip_sig)),
      n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
      max_abs_delta_sig = max_abs_delta_sig,
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      top_sig_flips = top_flips,
      published_benchmark = bench_rows
    )
  }
  return(out_list)
}

# Run Asex.Mixed reference (n=13; covers MOESM4 contrasts + all other n>=7 stages)
res_asex <- run_audit_for_ref(
  ref_level = "Asex.Mixed",
  target_levels = c("Gam.Male", "Liv.Meroz", "Liv.post48h", "Liv.24h", "BldMl.Pre3h", "Ook", "Sporoz", "Liv.pre4h", "Gam")
)

# Run Gam.Male reference (n=6; covers MOESM4 stage_Liv.Meroz_vs_Gam.Male)
res_gam <- run_audit_for_ref(
  ref_level = "Gam.Male",
  target_levels = c("Liv.Meroz")
)

all_contrasts <- c(res_asex, res_gam)

out_obj <- list(
  pmcid = "PMC8614022",
  doi = "10.1186/s12936-021-03979-6",
  journal = "Malaria Journal",
  year = 2021,
  accession = "Springer MOESM1 (P. berghei 127 samples across 18 stages)",
  design = "~ stage",
  shrinkage = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_matrix = nrow(mat),
  n_samples = ncol(mat),
  stage_counts = as.list(as.integer(stage_counts)) |> setNames(names(stage_counts)),
  max_cell_n = as.integer(max(stage_counts)),
  contrasts = all_contrasts
)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON to:", out_json, "\n")
