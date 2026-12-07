#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11234256)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11234256
# ---------------------------------------------------------------------------
# Standalone replay script for PMC11234256 (Life Science Alliance, 2024; DOI: 10.26508/lsa.202402842)
# Title: ER procollagen storage defect without coupled unfolded protein response drives precocious arthritis
# Data: NCBI GEO GSE244375 (78 total iPSC-derived chondronoid samples; 73 with included == 1)
# Methods: DESeq2 Wald test + lfcShrink(..., type = "normal") across all 7 Table S2 contrasts:
#   - Early (day 34) Het vs WT & Hom vs WT (n = 12 vs 12 vs 12; ~ genotype_short)
#   - Late (day 44) Het vs WT & Hom vs WT (n = 12 / 10 vs 15; ~ genotype_short)
#   - Timepoint Late vs Early within WT (15 vs 12), Het (12 vs 12), and Hom (10 vs 12) (~ time_short)
#   - Sensitivity: Late blocked by differentiation batch (~ bio_rep + genotype_short; WT B1 n = 9 >= 7)

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11234256")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC11234256_out.json")

# 1. Parse GEO series matrix metadata
sm_path <- file.path(data_dir, "GSE244375_series_matrix.txt.gz")
lines <- readLines(gzfile(sm_path))
grab <- function(pat) {
  l <- lines[grep(pat, lines)]
  lapply(l, function(x) gsub("\"", "", strsplit(x, "\t")[[1]][-1]))
}
meta <- data.frame(
  gsm = grab("^!Sample_geo_accession")[[1]],
  title = grab("^!Sample_title")[[1]],
  stringsAsFactors = FALSE
)
for (ch in grab("^!Sample_characteristics_ch1")) {
  k <- make.names(sub(":.*", "", ch[1]))
  meta[[k]] <- trimws(sub("^[^:]+:", "", ch))
}
meta$genotype_short <- ifelse(grepl("Wild-type", meta$genotype), "WT",
                       ifelse(grepl("heterozygote", meta$genotype), "Het", "Hom"))
meta$time_short <- ifelse(grepl("EARLY", meta$time.point), "Early", "Late")
meta$bio_rep <- paste0("B", meta$biological.replicate)
meta$col_key <- gsub(" ", "_", meta$title)
# In GSE244375_Gene_expression_counts.txt.gz, GSM7814425 ("WT 1-4 l-2") is the 2nd column named "WT_1-4_l"
meta$col_key[meta$title == "WT 1-4 l-2"] <- "WT_1-4_l_dup2"

# 2. Load raw integer count matrix
cnt_path <- file.path(data_dir, "GSE244375_Gene_expression_counts.txt.gz")
raw_df <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
gene_annot <- raw_df[, 1:3]
colnames(gene_annot) <- c("ensembl_id", "biotype", "symbol")
cnames <- colnames(raw_df)[-(1:3)]
dup_idx <- which(cnames == "WT_1-4_l")
stopifnot(length(dup_idx) == 2)
cnames[dup_idx[2]] <- "WT_1-4_l_dup2"

count_mat <- as.matrix(raw_df[, -(1:3)])
storage.mode(count_mat) <- "integer"
colnames(count_mat) <- cnames
rownames(count_mat) <- gene_annot$ensembl_id

stopifnot(all(meta$col_key %in% colnames(count_mat)))
count_mat <- count_mat[, meta$col_key, drop = FALSE]
rownames(meta) <- meta$col_key

cat(sprintf("Loaded count matrix: %d genes x %d samples (all integer: %s)\n",
            nrow(count_mat), ncol(count_mat), all(count_mat == floor(count_mat))))

# Helper: Wilcoxon AUC on normalized counts (case vs ref)
compute_auc_vec <- function(norm_mat, idx_case, idx_ref) {
  n1 <- length(idx_case); n0 <- length(idx_ref)
  vapply(seq_len(nrow(norm_mat)), function(i) {
    x <- norm_mat[i, idx_case]
    y <- norm_mat[i, idx_ref]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
}

# Helper: run buggy vs fixed DESeq2 + lfcShrink(type="normal") + limma-voom + Wilcoxon AUC
run_model <- function(label, sub_meta, design_formula, contrasts_list) {
  cat(sprintf("\n================ %s (n=%d, design=%s) ================\n",
              label, nrow(sub_meta), deparse(design_formula)))
  sub_counts <- count_mat[, sub_meta$col_key, drop = FALSE]
  keep <- rowSums(sub_counts) > 0
  sub_counts <- sub_counts[keep, , drop = FALSE]
  sub_annot <- gene_annot[keep, , drop = FALSE]

  sub_meta$genotype_short <- droplevels(factor(sub_meta$genotype_short, levels = c("WT", "Het", "Hom")))
  sub_meta$time_short <- droplevels(factor(sub_meta$time_short, levels = c("Early", "Late")))
  sub_meta$bio_rep <- factor(sub_meta$bio_rep)

  dds <- DESeqDataSetFromMatrix(countData = sub_counts, colData = sub_meta, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  has_rep <- "replaceCounts" %in% assayNames(dds)
  is_rep <- if ("replace" %in% colnames(mcols(dds))) (!is.na(mcols(dds)$replace) & mcols(dds)$replace) else rep(FALSE, nrow(dds))
  n_replaced_model <- sum(is_rep)
  cat(sprintf("Genes expressed (rowSums>0): %d | replaceCounts present: %s | n_replaced (model): %d\n",
              nrow(dds), has_rep, n_replaced_model))

  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  norm_counts <- counts(dds, normalized = TRUE)

  # limma-voom comparator on same design & count matrix
  dge <- calcNormFactors(DGEList(counts = sub_counts))
  mm <- model.matrix(design_formula, data = sub_meta)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))

  out_contrasts <- list()
  for (cc in contrasts_list) {
    cname <- cc$name
    coef_name <- cc$coef
    case_mask <- cc$case_mask(sub_meta)
    ref_mask <- cc$ref_mask(sub_meta)

    res_unshrunk <- results(dds, name = coef_name)
    res_bug <- lfcShrink(dds, coef = coef_name, type = "normal", quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "normal", quiet = TRUE)

    # Align limma-voom coef
    limma_col <- match(coef_name, colnames(mm))
    if (is.na(limma_col)) {
      lvl <- sub("^.*_([^_]+)_vs_.*$", "\\1", coef_name)
      var_nm <- sub(paste0("_", lvl, "_vs_.*$"), "", coef_name)
      limma_col <- match(paste0(var_nm, lvl), colnames(mm))
    }
    limma_lfc <- if (!is.na(limma_col)) fit$coefficients[, limma_col] else rep(NA_real_, nrow(dds))

    padj <- res_unshrunk$padj
    lfc_bug <- res_bug$log2FoldChange
    lfc_fix <- res_fix$log2FoldChange
    lfc_unsh <- res_unshrunk$log2FoldChange
    delta <- lfc_fix - lfc_bug
    abs_delta <- abs(delta)

    valid <- !is.na(lfc_bug) & !is.na(lfc_fix) & !is.na(res_unshrunk$pvalue)
    n_tested <- sum(valid)
    flip_all <- valid & (lfc_bug * lfc_fix < 0)
    sig05 <- valid & !is.na(padj) & padj < 0.05
    n_sig_replaced <- sum(sig05 & is_rep)
    flip_sig05 <- sig05 & (lfc_bug * lfc_fix < 0)
    sig_delta_ge1 <- sig05 & (abs_delta >= 1.0)
    sig_delta_gt0 <- sig05 & (abs_delta > 1e-6)
    max_abs_delta_sig <- if (any(sig05)) max(abs_delta[sig05], na.rm = TRUE) else 0.0
    max_abs_delta_all <- if (any(valid)) max(abs_delta[valid], na.rm = TRUE) else 0.0

    # Comparator agreement on sig_flips (if any) and on total_flips (non-sig flips)
    idx_sig_flips <- which(flip_sig05)
    idx_all_flips <- which(flip_all)
    limma_fix_sig <- NA_integer_; limma_bug_sig <- NA_integer_
    auc_fix_sig <- NA_integer_; auc_bug_sig <- NA_integer_
    limma_fix_all <- NA_integer_; limma_bug_all <- NA_integer_
    auc_fix_all <- NA_integer_; auc_bug_all <- NA_integer_

    if (length(idx_sig_flips) > 0) {
      auc_sf <- compute_auc_vec(norm_counts[idx_sig_flips, , drop = FALSE], which(case_mask), which(ref_mask))
      lim_sf <- limma_lfc[idx_sig_flips]
      limma_fix_sig <- sum(sign(lim_sf) == sign(lfc_fix[idx_sig_flips]), na.rm = TRUE)
      limma_bug_sig <- sum(sign(lim_sf) == sign(lfc_bug[idx_sig_flips]), na.rm = TRUE)
      auc_fix_sig <- sum(sign(auc_sf - 0.5) == sign(lfc_fix[idx_sig_flips]), na.rm = TRUE)
      auc_bug_sig <- sum(sign(auc_sf - 0.5) == sign(lfc_bug[idx_sig_flips]), na.rm = TRUE)
    }
    if (length(idx_all_flips) > 0) {
      auc_af <- compute_auc_vec(norm_counts[idx_all_flips, , drop = FALSE], which(case_mask), which(ref_mask))
      lim_af <- limma_lfc[idx_all_flips]
      limma_fix_all <- sum(sign(lim_af) == sign(lfc_fix[idx_all_flips]), na.rm = TRUE)
      limma_bug_all <- sum(sign(lim_af) == sign(lfc_bug[idx_all_flips]), na.rm = TRUE)
      auc_fix_all <- sum(sign(auc_af - 0.5) == sign(lfc_fix[idx_all_flips]), na.rm = TRUE)
      auc_bug_all <- sum(sign(auc_af - 0.5) == sign(lfc_bug[idx_all_flips]), na.rm = TRUE)
    }

    # Record top sig shifts (or top total flips if no sig shifts)
    top_sig_shifts <- list()
    if (any(sig_delta_gt0)) {
      idx_sh <- which(sig_delta_gt0)
      idx_sh <- idx_sh[order(abs_delta[idx_sh], decreasing = TRUE)][seq_len(min(10, length(idx_sh)))]
      auc_sh <- compute_auc_vec(norm_counts[idx_sh, , drop = FALSE], which(case_mask), which(ref_mask))
      for (j in seq_along(idx_sh)) {
        gi <- idx_sh[j]
        top_sig_shifts[[j]] <- list(
          ensembl_id = rownames(dds)[gi],
          symbol = sub_annot$symbol[gi],
          biotype = sub_annot$biotype[gi],
          baseMean = unname(res_unshrunk$baseMean[gi]),
          padj = unname(padj[gi]),
          unshrunk_lfc = unname(lfc_unsh[gi]),
          buggy_normal_lfc = unname(lfc_bug[gi]),
          fixed_normal_lfc = unname(lfc_fix[gi]),
          abs_delta = unname(abs_delta[gi]),
          limma_voom_lfc = unname(limma_lfc[gi]),
          wilcox_auc = unname(auc_sh[j]),
          is_replaced = unname(is_rep[gi])
        )
      }
    }

    top_all_flips <- list()
    if (length(idx_all_flips) > 0) {
      ord <- order(abs_delta[idx_all_flips], decreasing = TRUE)
      pick <- idx_all_flips[head(ord, 5)]
      auc_pk <- compute_auc_vec(norm_counts[pick, , drop = FALSE], which(case_mask), which(ref_mask))
      for (j in seq_along(pick)) {
        gi <- pick[j]
        top_all_flips[[j]] <- list(
          ensembl_id = rownames(dds)[gi],
          symbol = sub_annot$symbol[gi],
          padj = unname(padj[gi]),
          unshrunk_lfc = unname(lfc_unsh[gi]),
          buggy_normal_lfc = unname(lfc_bug[gi]),
          fixed_normal_lfc = unname(lfc_fix[gi]),
          abs_delta = unname(abs_delta[gi]),
          limma_voom_lfc = unname(limma_lfc[gi]),
          wilcox_auc = unname(auc_pk[j])
        )
      }
    }

    # Published Fig 7 / UPR marker sanity check (HSPA5, DDIT3, XBP1, ATF4, COL2A1)
    fig7_genes <- c("COL2A1", "HSPA5", "DDIT3", "XBP1", "ATF4")
    fig7_idx <- match(fig7_genes, sub_annot$symbol)
    fig7_check <- list()
    for (k in seq_along(fig7_genes)) {
      gi <- fig7_idx[k]
      if (!is.na(gi)) {
        fig7_check[[fig7_genes[k]]] <- list(
          buggy_normal_lfc = unname(lfc_bug[gi]),
          fixed_normal_lfc = unname(lfc_fix[gi]),
          padj = unname(padj[gi])
        )
      }
    }

    cat(sprintf("  [%s] tested=%d | replaced=%d (sig_rep=%d) | sig05=%d | total_flips=%d [voom fix/bug=%s/%s, auc fix/bug=%s/%s] | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f\n",
                cname, n_tested, n_replaced_model, n_sig_replaced, sum(sig05), sum(flip_all),
                as.character(limma_fix_all), as.character(limma_bug_all),
                as.character(auc_fix_all), as.character(auc_bug_all),
                sum(flip_sig05), sum(sig_delta_ge1), max_abs_delta_sig, max_abs_delta_all))

    out_contrasts[[cname]] <- list(
      contrast = cname,
      coef = coef_name,
      n_case = sum(case_mask),
      n_ref = sum(ref_mask),
      n_genes_expressed = nrow(dds),
      n_genes_tested = n_tested,
      n_replaced = n_replaced_model,
      n_sig_replaced = n_sig_replaced,
      n_sig05 = sum(sig05),
      n_total_flips = sum(flip_all),
      n_sig_flips = sum(flip_sig05),
      n_sig_delta_gt_1e6 = sum(sig_delta_gt0),
      n_sig_delta_ge_1 = sum(sig_delta_ge1),
      max_abs_delta_sig = max_abs_delta_sig,
      max_abs_delta_all = max_abs_delta_all,
      limma_agree_fix_on_sig_flips = limma_fix_sig,
      limma_agree_bug_on_sig_flips = limma_bug_sig,
      wilcox_auc_agree_fix_on_sig_flips = auc_fix_sig,
      wilcox_auc_agree_bug_on_sig_flips = auc_bug_sig,
      limma_agree_fix_on_total_flips = limma_fix_all,
      limma_agree_bug_on_total_flips = limma_bug_all,
      wilcox_auc_agree_fix_on_total_flips = auc_fix_all,
      wilcox_auc_agree_bug_on_total_flips = auc_bug_all,
      top_sig_shifts = top_sig_shifts,
      top_all_flips = top_all_flips,
      fig7_marker_check = fig7_check
    )
  }
  return(out_contrasts)
}

results_all <- list()

# --- PRIMARY 1: Early (day 34), included == 1 (36 samples: 12 WT, 12 Het, 12 Hom), ~ genotype_short ---
m_early <- meta[meta$included == "1" & meta$time_short == "Early", ]
results_all$primary_early_3grp <- run_model(
  "PRIMARY_EARLY_3GRP", m_early, ~ genotype_short,
  list(
    list(name = "Early_Het_vs_WT", coef = "genotype_short_Het_vs_WT",
         case_mask = function(m) m$genotype_short == "Het",
         ref_mask = function(m) m$genotype_short == "WT"),
    list(name = "Early_Hom_vs_WT", coef = "genotype_short_Hom_vs_WT",
         case_mask = function(m) m$genotype_short == "Hom",
         ref_mask = function(m) m$genotype_short == "WT")
  )
)

# --- PRIMARY 2: Late (day 44), included == 1 (37 samples: 15 WT, 12 Het, 10 Hom), ~ genotype_short ---
m_late <- meta[meta$included == "1" & meta$time_short == "Late", ]
results_all$primary_late_3grp <- run_model(
  "PRIMARY_LATE_3GRP", m_late, ~ genotype_short,
  list(
    list(name = "Late_Het_vs_WT", coef = "genotype_short_Het_vs_WT",
         case_mask = function(m) m$genotype_short == "Het",
         ref_mask = function(m) m$genotype_short == "WT"),
    list(name = "Late_Hom_vs_WT", coef = "genotype_short_Hom_vs_WT",
         case_mask = function(m) m$genotype_short == "Hom",
         ref_mask = function(m) m$genotype_short == "WT")
  )
)

# --- PRIMARY 3: Table S2 Timepoint contrasts (Late vs Early within WT, Het, Hom), ~ time_short ---
for (g in c("WT", "Het", "Hom")) {
  mg <- meta[meta$included == "1" & meta$genotype_short == g, ]
  results_all[[paste0("primary_time_", tolower(g))]] <- run_model(
    paste0("PRIMARY_TIME_", toupper(g)), mg, ~ time_short,
    list(list(name = paste0(g, "_Late_vs_Early"), coef = "time_short_Late_vs_Early",
              case_mask = function(m) m$time_short == "Late",
              ref_mask = function(m) m$time_short == "Early"))
  )
}

# --- SENSITIVITY: Late blocked by differentiation batch (~ bio_rep + genotype_short, WT B1 n = 9 >= 7) ---
results_all$sens_late_biorep <- run_model(
  "SENS_LATE_BIOREP", m_late, ~ bio_rep + genotype_short,
  list(
    list(name = "Late_Het_vs_WT_biorep", coef = "genotype_short_Het_vs_WT",
         case_mask = function(m) m$genotype_short == "Het",
         ref_mask = function(m) m$genotype_short == "WT"),
    list(name = "Late_Hom_vs_WT_biorep", coef = "genotype_short_Hom_vs_WT",
         case_mask = function(m) m$genotype_short == "Hom",
         ref_mask = function(m) m$genotype_short == "WT")
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(results_all, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat(sprintf("\nSaved full replay JSON to: %s\n", out_json))
