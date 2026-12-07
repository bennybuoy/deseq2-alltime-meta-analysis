#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13356186)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13356186
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement replay for PMC13356186
# Paper: Shahzaib et al., GeroScience (May 2026), DOI: 10.1007/s11357-026-02297-6
# Author code: https://github.com/Mohd-Shahzaib/Senescence-Transcriptome-MetaAnalysis.
#              Data_of_DEG/DESeq2_SVA_pipeline/R Code RNA-seq Batch Correction (DESeq2 + VST + SVA)
# Data: Uniform NCBI GEO GRCh38.p13 raw integer count matrices for all 7 GEO series
#       (GSE63577, GSE64553, GSE262856, GSE222400, GSE235768, GSE130727, GSE73458)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13356186")
ncbi_dir <- file.path(data_dir, "ncbi_counts")
out_json <- file.path(data_dir, "replay_result.json")

# Load uniform NCBI GRCh38.p13 annotation and raw integer count matrices
annot <- read.delim(gzfile(file.path(ncbi_dir, "Human.GRCh38.p13.annot.tsv.gz")), stringsAsFactors = FALSE)
gses  <- c("GSE63577", "GSE64553", "GSE262856", "GSE222400", "GSE235768", "GSE130727", "GSE73458")

mats <- lapply(gses, function(g) {
  df <- read.delim(gzfile(file.path(ncbi_dir, paste0(g, "_raw_counts_GRCh38.p13_NCBI.tsv.gz"))),
                   check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(df[, -1, drop = FALSE])
  rownames(m) <- as.character(df$GeneID)
  storage.mode(m) <- "integer"
  m
})
all_mat <- do.call(cbind, mats)

sym_map  <- setNames(annot$Symbol, as.character(annot$GeneID))
desc_map <- setNames(annot$Description, as.character(annot$GeneID))
keep_sym <- !duplicated(sym_map[rownames(all_mat)])
all_mat_sym <- all_mat[keep_sym, , drop = FALSE]
rownames(all_mat_sym) <- sym_map[rownames(all_mat_sym)]
is_pseudo <- grepl("pseudogene", desc_map[rownames(all_mat)[keep_sym]], ignore.case = TRUE)
names(is_pseudo) <- rownames(all_mat_sym)

mk <- function(gsms, batch, cond) {
  data.frame(
    Batch = rep(batch, length(gsms)),
    Condition = rep(cond, length(gsms)),
    row.names = gsms,
    stringsAsFactors = FALSE
  )
}

calc_sil <- function(labels, D) {
  n <- length(labels); s <- numeric(n); u <- unique(labels)
  for (i in seq_len(n)) {
    same <- which(labels == labels[i] & seq_len(n) != i)
    a <- if (length(same) > 0) mean(D[i, same]) else 0
    b <- min(sapply(setdiff(u, labels[i]), function(lbl) mean(D[i, labels == lbl])))
    s[i] <- (b - a) / max(a, b)
  }
  s
}

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# Primary reconstructed cohort (N = 79) matching Fig. 2A/2B, filtered gene count (24,891 vs 24,871),
# pre-SVA PCA (27.1%/15.4% vs 27.4%/15.1%), and silhouette (0.0634 vs 0.0636)
build_meta <- function(variant = "primary_N79") {
  m_63577 <- rbind(
    mk(c("GSM1553088","GSM1553089","GSM1553090", "GSM1553094","GSM1553095","GSM1553096",
         "GSM1553100","GSM1553101","GSM1553102", "GSM1553106","GSM1553107","GSM1553108"), "GSE63577", "control"),
    mk(c("GSM1553091","GSM1553092","GSM1553093", "GSM1553097","GSM1553098","GSM1553099",
         "GSM1553103","GSM1553104","GSM1553105", "GSM1553109","GSM1553110","GSM1553111"), "GSE63577", "replicative_senescence")
  )
  m_64553 <- rbind(
    mk(c("GSM1574116","GSM1574117","GSM1574118"), "GSE64553", "control"),
    mk(c("GSM1574146","GSM1574147","GSM1574148"), "GSE64553", "replicative_senescence")
  )
  m_262856 <- rbind(
    mk(c("GSM8180577"), "GSE262856", "control"),
    mk(c("GSM8180585","GSM8180586"), "GSE262856", "replicative_senescence"),
    mk(c("GSM8180581","GSM8180583"), "GSE262856", "acute_senescence")
  )
  m_222400 <- rbind(
    mk(c("GSM6922822","GSM6922823"), "GSE222400", "control"),
    mk(c("GSM6922824","GSM6922825"), "GSE222400", "replicative_senescence"),
    mk(c("GSM6922872","GSM6922873"), "GSE222400", "acute_senescence")
  )
  m_235768 <- rbind(
    mk(c("GSM7509034","GSM7509035","GSM7509036","GSM7509040","GSM7509041","GSM7509042",
         "GSM7509046","GSM7509047","GSM7509048","GSM7509052","GSM7509053","GSM7509054"), "GSE235768", "control"),
    mk(c("GSM7509031","GSM7509032","GSM7509033","GSM7509037","GSM7509038","GSM7509039",
         "GSM7509043","GSM7509044","GSM7509045","GSM7509049","GSM7509050","GSM7509051"), "GSE235768", "acute_senescence")
  )
  m_73458 <- rbind(
    mk(c("GSM1894186","GSM1894188"), "GSE73458", "control"),
    mk(c("GSM1894187","GSM1894189"), "GSE73458", "replicative_senescence")
  )
  if (variant == "primary_N79") {
    m_130727 <- rbind(
      mk(c("GSM3752532","GSM3752538","GSM3752539"), "GSE130727", "control"),
      mk(c("GSM3752537","GSM3752554","GSM3752555"), "GSE130727", "replicative_senescence"),
      mk(c("GSM3752534","GSM3752535","GSM3752540","GSM3752541"), "GSE130727", "acute_senescence")
    )
  } else {
    # Sensitivity cohort (N = 78; 24,866 filtered genes vs 24,871 published)
    m_130727 <- rbind(
      mk(c("GSM3752532","GSM3752538","GSM3752539"), "GSE130727", "control"),
      mk(c("GSM3752537","GSM3752554","GSM3752555"), "GSE130727", "replicative_senescence"),
      mk(c("GSM3752534","GSM3752540","GSM3752541"), "GSE130727", "acute_senescence")
    )
  }
  meta <- rbind(m_63577, m_64553, m_262856, m_222400, m_235768, m_130727, m_73458)
  meta$Condition <- factor(meta$Condition, levels = c("control", "replicative_senescence", "acute_senescence"))
  meta$Batch     <- factor(meta$Batch)
  meta
}

run_variant <- function(variant_name) {
  cat("\n============================================================\n")
  cat("Variant:", variant_name, "\n")
  meta <- build_meta(variant_name)
  cts  <- all_mat_sym[, rownames(meta), drop = FALSE]
  keep <- rowSums(cts >= 10) >= 2
  cts  <- cts[keep, , drop = FALSE]

  # Pre-SVA PCA & silhouette verification
  dds <- DESeqDataSetFromMatrix(countData = cts, colData = meta, design = ~ Batch + Condition)
  dds <- DESeq(dds, quiet = TRUE)
  vsd <- vst(dds, blind = TRUE)
  pca <- prcomp(t(assay(vsd)), center = TRUE, scale. = FALSE)
  ve  <- 100 * (pca$sdev^2 / sum(pca$sdev^2))
  X   <- pca$x[, 1:10, drop = FALSE]
  D   <- as.matrix(dist(X))
  sil <- mean(calc_sil(as.integer(meta$Condition), D))
  w_m <- mean(D[outer(meta$Condition, meta$Condition, "==") & upper.tri(D)])
  b_m <- mean(D[outer(meta$Condition, meta$Condition, "!=") & upper.tri(D)])

  cat(sprintf("N=%d | kept_genes=%d | replaceable_samples=%d/%d | replaced_genes=%d | PC1=%.1f%% PC2=%.1f%% | sil=%.4f\n",
              ncol(cts), nrow(cts), sum(dds$replaceable), ncol(cts),
              sum(mcols(dds)$replace, na.rm = TRUE), ve[1], ve[2], sil))
  print(table(meta$Batch, meta$Condition))

  # Replacement-consistent DESeqDataSet
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  # limma-voom with exact same ~ Batch + Condition design
  dge <- calcNormFactors(DGEList(counts = cts))
  dm  <- model.matrix(~ Batch + Condition, data = meta)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))

  norm_cnt <- counts(dds, normalized = TRUE)
  norm_cnt_rep <- counts(dds_rep, normalized = TRUE)
  is_loc <- grepl("^LOC", rownames(cts), ignore.case = TRUE)
  is_ps  <- is_pseudo[rownames(cts)]

  contrast_specs <- list(
    list(
      coef = "Condition_replicative_senescence_vs_control",
      limma_col = "Conditionreplicative_senescence",
      pos_lvl = "replicative_senescence",
      neg_lvl = "control"
    ),
    list(
      coef = "Condition_acute_senescence_vs_control",
      limma_col = "Conditionacute_senescence",
      pos_lvl = "acute_senescence",
      neg_lvl = "control"
    )
  )

  contrast_results <- list()
  for (sp in contrast_specs) {
    cf <- sp$coef
    res_wald <- results(dds, name = cf, alpha = 0.05)
    res_bug  <- lfcShrink(dds, coef = cf, type = "apeglm", quiet = TRUE)
    res_fix  <- lfcShrink(dds_rep, coef = cf, type = "apeglm", quiet = TRUE)

    padj  <- res_wald$padj
    bm    <- res_wald$baseMean
    lfc_w <- res_wald$log2FoldChange
    lfc_b <- res_bug$log2FoldChange
    lfc_f <- res_fix$log2FoldChange
    delta <- abs(lfc_b - lfc_f)

    tested    <- !is.na(padj) & !is.na(lfc_b) & !is.na(lfc_f)
    sig       <- tested & (padj < 0.05)
    flips_all <- tested & (lfc_b * lfc_f < 0)
    flips_sig <- sig & (lfc_b * lfc_f < 0)
    d_ge1_sig <- sig & (delta >= 1)

    lm_lfc <- fit$coefficients[, sp$limma_col]
    idx_pos <- which(meta$Condition == sp$pos_lvl)
    idx_neg <- which(meta$Condition == sp$neg_lvl)

    # Also compute within-shared-batches Wilcoxon AUC (batches containing BOTH pos and neg)
    shared_batches <- intersect(unique(as.character(meta$Batch[idx_pos])),
                                unique(as.character(meta$Batch[idx_neg])))
    idx_pos_sh <- which(meta$Condition == sp$pos_lvl & as.character(meta$Batch) %in% shared_batches)
    idx_neg_sh <- which(meta$Condition == sp$neg_lvl & as.character(meta$Batch) %in% shared_batches)

    flip_list <- list()
    lm_ag_n <- 0L; wc_ag_n <- 0L; wc_sh_ag_n <- 0L
    if (sum(flips_sig) > 0) {
      fi <- which(flips_sig)
      fi <- fi[order(-delta[fi])]
      for (gi in fi) {
        auc_all <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
        auc_sh  <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos_sh, idx_neg_sh)
        lm_ag   <- sign(lm_lfc[gi]) == sign(lfc_f[gi])
        wc_ag   <- sign(auc_all - 0.5) == sign(lfc_f[gi])
        wc_sh_ag <- sign(auc_sh - 0.5) == sign(lfc_f[gi])
        if (isTRUE(lm_ag)) lm_ag_n <- lm_ag_n + 1L
        if (isTRUE(wc_ag)) wc_ag_n <- wc_ag_n + 1L
        if (isTRUE(wc_sh_ag)) wc_sh_ag_n <- wc_sh_ag_n + 1L
        flip_list[[length(flip_list) + 1]] <- list(
          gene = rownames(cts)[gi],
          padj = padj[gi],
          baseMean = bm[gi],
          lfc_wald = lfc_w[gi],
          lfc_bug = lfc_b[gi],
          lfc_fix = lfc_f[gi],
          direction_label = sprintf("bug=%.3f \u274c vs fix=%.3f \u2705", lfc_b[gi], lfc_f[gi]),
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = lm_ag,
          wilcox_auc_all = auc_all,
          wilcox_agrees_fix = wc_ag,
          wilcox_auc_shared_batches = auc_sh,
          wilcox_shared_batches_agrees_fix = wc_sh_ag
        )
      }
    }

    top_shift <- list()
    si <- which(sig)
    si <- si[order(-delta[si])]
    for (gi in head(si, 10)) {
      if (delta[gi] > 0.05) {
        auc_sh <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos_sh, idx_neg_sh)
        top_shift[[length(top_shift) + 1]] <- list(
          gene = rownames(cts)[gi],
          padj = padj[gi],
          baseMean = bm[gi],
          lfc_wald = lfc_w[gi],
          lfc_bug = lfc_b[gi],
          lfc_fix = lfc_f[gi],
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          wilcox_auc_shared_batches = auc_sh
        )
      }
    }

    rec <- list(
      contrast = cf,
      n_genes_tested = as.integer(sum(tested)),
      n_sig_padj_005 = as.integer(sum(sig)),
      n_replaced = as.integer(sum(mcols(dds)$replace, na.rm = TRUE)),
      n_total_flips = as.integer(sum(flips_all)),
      n_sig_flips = as.integer(sum(flips_sig)),
      n_sig_delta_ge_1 = as.integer(sum(d_ge1_sig)),
      max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
      max_abs_delta_all = max(delta[tested], na.rm = TRUE),
      limma_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(lm_ag_n, "/", sum(flips_sig)) else NA,
      wilcox_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(wc_ag_n, "/", sum(flips_sig)) else NA,
      wilcox_shared_batches_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(wc_sh_ag_n, "/", sum(flips_sig)) else NA,
      paper_like_deg_counts_wald_no_bm = list(
        up = as.integer(sum(sig & !is_loc & !is_ps & lfc_w >= 1)),
        down = as.integer(sum(sig & !is_loc & !is_ps & lfc_w <= -1))
      ),
      paper_like_deg_counts_shrunk_bug_no_bm = list(
        up = as.integer(sum(sig & !is_loc & !is_ps & lfc_b >= 1)),
        down = as.integer(sum(sig & !is_loc & !is_ps & lfc_b <= -1))
      ),
      paper_like_deg_counts_shrunk_fix_no_bm = list(
        up = as.integer(sum(sig & !is_loc & !is_ps & lfc_f >= 1)),
        down = as.integer(sum(sig & !is_loc & !is_ps & lfc_f <= -1))
      ),
      sig_flip_genes = flip_list,
      top_shifted_sig_genes = top_shift
    )
    cat(sprintf("  %-44s | tested=%5d | rep=%3d | tot_flip=%2d | sig_flip=%2d | sig_d>=1=%2d | max_d_sig=%.4f | max_d_all=%.4f\n",
                cf, rec$n_genes_tested, rec$n_replaced, rec$n_total_flips, rec$n_sig_flips,
                rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$max_abs_delta_all))
    if (length(flip_list) > 0) {
      for (fl in flip_list) {
        cat(sprintf("    FLIP %-10s | padj=%.3e | wald=%.3f | %s | delta=%.3f | limma=%.3f (agree=%s) | auc_all=%.3f (agree=%s) | auc_sh=%.3f (agree=%s)\n",
                    fl$gene, fl$padj, fl$lfc_wald, fl$direction_label, fl$abs_delta,
                    fl$limma_lfc, fl$limma_agrees_fix, fl$wilcox_auc_all, fl$wilcox_agrees_fix,
                    fl$wilcox_auc_shared_batches, fl$wilcox_shared_batches_agrees_fix))
      }
    }
    contrast_results[[length(contrast_results) + 1]] <- rec
  }

  cell_tbl <- as.data.frame.matrix(table(meta$Batch, meta$Condition))
  list(
    variant = variant_name,
    n_samples = as.integer(ncol(cts)),
    n_filtered_genes = as.integer(nrow(cts)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_replaced_genes = as.integer(sum(mcols(dds)$replace, na.rm = TRUE)),
    pca_before_pc1_pct = round(ve[1], 2),
    pca_before_pc2_pct = round(ve[2], 2),
    sil_before = round(sil, 4),
    within_before = round(w_m, 2),
    between_before = round(b_m, 2),
    ratio_before = round(w_m / b_m, 4),
    cell_table = cell_tbl,
    contrasts = contrast_results
  )
}

primary <- run_variant("primary_N79")
sens    <- run_variant("sensitivity_N78")

tot_sig_flips <- sum(sapply(primary$contrasts, function(x) x$n_sig_flips))
max_d_sig_any <- max(sapply(primary$contrasts, function(x) x$max_abs_delta_sig))
max_d_all_any <- max(sapply(primary$contrasts, function(x) x$max_abs_delta_all))
tot_rep       <- primary$n_replaced_genes

classification <- if (tot_rep == 0) {
  "REPLAYED_ZERO_REPLACED"
} else if (tot_sig_flips > 0) {
  "REPLAYED_SIG_FLIP"
} else if (max_d_sig_any >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

summary_out <- list(
  pmcid = "PMC13356186",
  classification = classification,
  design = "~ Batch + Condition (7 GEO batches; Condition = control, replicative_senescence, acute_senescence; SVA used for PCA visualization only, do_sensitivity_with_SVs = FALSE)",
  shrinkage_type = "apeglm",
  total_sig_flips_primary = as.integer(tot_sig_flips),
  max_abs_delta_sig_primary = max_d_sig_any,
  max_abs_delta_all_primary = max_d_all_any,
  primary = primary,
  sensitivity = sens
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nDONE PMC13356186 ->", classification, "\n")
