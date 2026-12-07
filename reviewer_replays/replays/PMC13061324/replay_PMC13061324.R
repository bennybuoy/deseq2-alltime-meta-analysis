# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13061324)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13061324
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

# PMC13061324: Davydzenka et al., PLOS Computational Biology (2026)
# "Extending differential gene expression testing to handle genome aneuploidy in cancer"
#
# Paper ran Python PyDESeq2 (CN-naive baseline, res_CNnaive.csv) and DeConveil (PyDESeq2 fork,
# res_CNaware.csv) on 5 matched tumor-normal TCGA cohorts (LUAD, BRCA, LIHC, LUSC, KIRC),
# using design ~ condition (normal vs tumor), refit_cooks=True (min_replicates=7), and apeglm
# LFC shrinkage (lfc_shrink). Both PyDESeq2 (ds.py:L427) and DeConveil (ds.py:L398) harbor the
# identical Cook's-replacement split-brain bug as R DESeq2::lfcShrink(type="apeglm").
#
# Here we replay all 5 matched TCGA tumor-normal cohorts in R DESeq2 (v1.46.0) + apeglm (v1.28.0)
# using open GDC STAR unstranded counts (tcga_clean_rds) and exact paper preprocessing
# (matched Primary Tumor 01 vs Solid Tissue Normal 11 pairs, deduplicated gene_name,
# mean normal read count >= 10), and cross-check directly against the paper's published
# PyDESeq2 res_CNnaive.csv tables from github.com/kdavydzenka/deconveilCaseStudies.

tcga_dir <- Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")
data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13061324")
out_json <- file.path(data_dir, "replay_PMC13061324_out.json")

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

cancers <- c("LUAD", "BRCA", "LIHC", "LUSC", "KIRC")
per_cancer <- list()

for (cc in cancers) {
  cat(sprintf("\n========== %s ==========\n", cc))
  obj <- readRDS(file.path(tcga_dir, paste0(cc, "_clean.rds")))
  cnt_raw <- obj$counts
  meta <- obj$sample_meta
  ginfo <- obj$gene_info

  # Match TCGA_data_download.R: deduplicate gene_name keeping first non-NA occurrence
  valid_g <- !is.na(ginfo$gene_name) & ginfo$gene_name != "" & !duplicated(ginfo$gene_name)
  cnt_g <- cnt_raw[valid_g, , drop = FALSE]
  rownames(cnt_g) <- ginfo$gene_name[valid_g]

  # Matched Primary Tumor (01) and Solid Tissue Normal (11) per patient_id (1st aliquot each)
  tum_meta <- meta[meta$sample_type_code == "01", ]
  tum_meta <- tum_meta[!duplicated(tum_meta$patient_id), ]
  norm_meta <- meta[meta$sample_type_code == "11", ]
  norm_meta <- norm_meta[!duplicated(norm_meta$patient_id), ]

  common_pts <- intersect(tum_meta$patient_id, norm_meta$patient_id)
  tum_idx <- match(common_pts, tum_meta$patient_id)
  norm_idx <- match(common_pts, norm_meta$patient_id)

  # Map to count matrix columns (colnames of cnt_raw correspond to rows of meta)
  tum_cols <- match(tum_meta$barcode_16[tum_idx], meta$barcode_16)
  norm_cols <- match(norm_meta$barcode_16[norm_idx], meta$barcode_16)

  n_pairs <- length(common_pts)
  cnt_norm <- cnt_g[, norm_cols, drop = FALSE]
  cnt_tum <- cnt_g[, tum_cols, drop = FALSE]
  colnames(cnt_norm) <- paste0(common_pts, "_11")
  colnames(cnt_tum) <- paste0(common_pts, "_01")

  # Exact paper pre-filter: exclude genes with mean expression in normal tissue < 10 reads
  keep <- rowMeans(cnt_norm) >= 10
  sub_cnt <- cbind(cnt_norm[keep, , drop = FALSE], cnt_tum[keep, , drop = FALSE])
  storage.mode(sub_cnt) <- "integer"

  cond <- factor(c(rep("normal", n_pairs), rep("tumor", n_pairs)), levels = c("normal", "tumor"))
  coldata <- data.frame(condition = cond, row.names = colnames(sub_cnt))

  cat(sprintf("%s: %d matched pairs (%d samples), %d genes after mean_normal>=10 filter\n",
              cc, n_pairs, ncol(sub_cnt), nrow(sub_cnt)))

  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "condition_tumor_vs_normal"
  res_wald <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Fixed run: propagate Cook's-replaced counts into assay(dds_rep, "counts")
  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  n_rep <- if (has_rep) sum(rowSums(counts(dds, replaced = TRUE) != counts(dds)) > 0) else 0L
  n_rep_mcol <- sum(mcols(dds)$replace, na.rm = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_bug$baseMean,
    wald_lfc = res_wald$log2FoldChange,
    wald_stat = res_wald$stat,
    bug_lfc = res_bug$log2FoldChange,
    fix_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    replaced = if (has_rep) (rowSums(counts(dds, replaced = TRUE) != counts(dds)) > 0) else FALSE,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fix_lfc - df$bug_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) &
             (sign(df$bug_lfc) != sign(df$fix_lfc)) &
             (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$sig_paper_deg <- df$sig & (!is.na(df$bug_lfc) & abs(df$bug_lfc) >= 1)

  # Load published PyDESeq2 res_CNnaive.csv for direct cross-check
  pub <- fread(file.path(data_dir, paste0(cc, "_res_CNnaive.csv")))
  setnames(pub, 1, "gene")
  pub[, pub_flip := !is.na(log2FoldChange) & !is.na(stat) & (log2FoldChange * stat < 0)]
  pub[, pub_sig_flip := pub_flip & !is.na(padj) & padj < 0.05]
  pub[, pub_deg_flip := pub_sig_flip & abs(log2FoldChange) >= 1]

  m <- merge(df, pub[, .(gene, pub_lfc = log2FoldChange, pub_stat = stat, pub_padj = padj,
                         pub_sig_flip, pub_deg_flip)], by = "gene", all.x = TRUE)
  valid_pub <- m[!is.na(m$pub_lfc) & !is.na(m$bug_lfc), ]
  cor_bug_pub_spearman <- cor(valid_pub$bug_lfc, valid_pub$pub_lfc, method = "spearman")
  cor_fix_pub_spearman <- cor(valid_pub$fix_lfc, valid_pub$pub_lfc, method = "spearman")
  valid_stat <- m[!is.na(m$pub_stat) & !is.na(m$wald_stat), ]
  cor_stat_spearman <- cor(valid_stat$wald_stat, valid_stat$pub_stat, method = "spearman")

  # Comparators: limma-voom + Wilcoxon AUC on counts(dds, normalized=TRUE)
  sig_flips <- m[m$sig & m$flip, ]
  voom_agree <- 0L
  wilcox_agree <- 0L
  top_flips <- list()

  if (nrow(sig_flips) > 0) {
    dge <- DGEList(counts = sub_cnt)
    dge <- calcNormFactors(dge)
    design_mat <- model.matrix(~ cond)
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    voom_lfc <- fit$coefficients[, 2]
    norm_cnt <- counts(dds, normalized = TRUE)

    tum_names <- colnames(cnt_tum)
    norm_names <- colnames(cnt_norm)

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, tum_names], norm_cnt[g, norm_names])
      fix_sign <- sign(sig_flips$fix_lfc[i])
      if (!is.na(vl) && sign(vl) == fix_sign) voom_agree <- voom_agree + 1L
      if (!is.na(auc) && sign(auc - 0.5) == fix_sign) wilcox_agree <- wilcox_agree + 1L
      if (i <= 15) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          bug_lfc = round(sig_flips$bug_lfc[i], 4),
          fix_lfc = round(sig_flips$fix_lfc[i], 4),
          abs_delta = round(sig_flips$abs_delta[i], 4),
          wald_lfc = round(sig_flips$wald_lfc[i], 4),
          padj = sig_flips$padj[i],
          voom_lfc = round(vl, 4),
          wilcox_auc = round(auc, 4),
          pub_lfc = if (is.na(sig_flips$pub_lfc[i])) NULL else round(sig_flips$pub_lfc[i], 4),
          pub_stat = if (is.na(sig_flips$pub_stat[i])) NULL else round(sig_flips$pub_stat[i], 4),
          pub_padj = if (is.na(sig_flips$pub_padj[i])) NULL else sig_flips$pub_padj[i],
          pub_sig_flip = isTRUE(sig_flips$pub_sig_flip[i])
        )
      }
    }
  }

  sig_df <- df[df$sig, ]
  n_sig_flips <- nrow(sig_flips)
  n_sig_d1 <- sum(sig_df$abs_delta >= 1, na.rm = TRUE)
  max_d_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0
  max_d_all <- max(df$abs_delta, na.rm = TRUE)
  overlap_pub_sig_flips <- sum(sig_flips$pub_sig_flip, na.rm = TRUE)

  cat(sprintf("  tested=%d, replaced=%d (mcol=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f\n",
              nrow(df), n_rep, n_rep_mcol, sum(df$flip), n_sig_flips, n_sig_d1, max_d_sig))
  cat(sprintf("  voom_agree=%d/%d, wilcox_agree=%d/%d | pub_cor(bug)=%.4f, pub_stat_cor=%.4f | pub_sig_flips=%d (overlap=%d, pub_deg_flips=%d)\n",
              voom_agree, n_sig_flips, wilcox_agree, n_sig_flips,
              cor_bug_pub_spearman, cor_stat_spearman,
              sum(pub$pub_sig_flip, na.rm = TRUE), overlap_pub_sig_flips,
              sum(pub$pub_deg_flip, na.rm = TRUE)))

  per_cancer[[cc]] <- list(
    cancer = cc,
    n_pairs = n_pairs,
    n_samples = ncol(sub_cnt),
    n_genes_tested = nrow(df),
    n_replaced = n_rep,
    n_replaced_mcol = n_rep_mcol,
    n_total_flips = sum(df$flip),
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_d1,
    max_abs_delta_sig = round(max_d_sig, 4),
    max_abs_delta_all = round(max_d_all, 4),
    voom_agree = voom_agree,
    voom_agree_str = paste0(voom_agree, "/", n_sig_flips),
    wilcox_agree = wilcox_agree,
    wilcox_agree_str = paste0(wilcox_agree, "/", n_sig_flips),
    pub_n_genes = nrow(pub),
    pub_overlap_genes = nrow(valid_pub),
    pub_cor_bug_lfc_spearman = round(cor_bug_pub_spearman, 4),
    pub_cor_fix_lfc_spearman = round(cor_fix_pub_spearman, 4),
    pub_cor_stat_spearman = round(cor_stat_spearman, 4),
    pub_stat_vs_lfc_sig_flips = sum(pub$pub_sig_flip, na.rm = TRUE),
    pub_stat_vs_lfc_deg_flips_lfc1 = sum(pub$pub_deg_flip, na.rm = TRUE),
    r_replay_overlap_with_pub_sig_flips = overlap_pub_sig_flips,
    top_sig_flips = top_flips
  )
}

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(per_cancer, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_json, "\n")
