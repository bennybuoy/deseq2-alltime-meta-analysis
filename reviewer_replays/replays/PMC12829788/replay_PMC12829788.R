# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12829788)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12829788
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12829788")

# Load SDRF metadata
sdrf <- fread(file.path(data_dir, "E-MTAB-14394.sdrf.txt"), sep = "\t")
sdrf[, sample_id := sub("_quant\\.tar\\.gz$", "", `Derived Array Data File`)]
sdrf[, tissue := ifelse(`Characteristics[organism part]` == "dorsal soft palate", "DSP", "DNP")]
sdrf[, status := `Factor Value[disease staging]`]
sdrf[, individual := factor(`Characteristics[individual]`)]
sdrf[, group := paste0(tissue, "_", status)]
cat("Samples by tissue x status:\n")
print(table(sdrf$tissue, sdrf$status))

# Load tx2gene (100% exact match to ARS-UCD1.2 GCF_002263795.1)
tx2g <- fread(file.path(data_dir, "tx2gene.tsv"))
setkey(tx2g, TXNAME)

sample_ids <- sdrf$sample_id
q1 <- fread(file.path(data_dir, "salmon", sample_ids[1], "quant.sf"))
tx_names <- q1$Name
n_tx <- length(tx_names); n_samp <- length(sample_ids)

tpm_mat <- cnt_tx <- len_tx <- matrix(0, nrow = n_tx, ncol = n_samp, dimnames = list(tx_names, sample_ids))
for (i in seq_along(sample_ids)) {
  q <- fread(file.path(data_dir, "salmon", sample_ids[i], "quant.sf"))
  tpm_mat[, i] <- q$TPM; cnt_tx[, i] <- q$NumReads; len_tx[, i] <- q$EffectiveLength
}

m_idx <- match(tx_names, tx2g$TXNAME)
valid_tx <- !is.na(m_idx)
gene_vec <- tx2g$GENEID[m_idx[valid_tx]]

cnt_sub <- cnt_tx[valid_tx, , drop = FALSE]
tpm_sub <- tpm_mat[valid_tx, , drop = FALSE]
len_sub <- len_tx[valid_tx, , drop = FALSE]

gene_cnt <- rowsum(cnt_sub, gene_vec, reorder = TRUE)
gene_tpm <- rowsum(tpm_sub, gene_vec, reorder = TRUE)
gene_wlen <- rowsum(tpm_sub * len_sub, gene_vec, reorder = TRUE)
gene_len <- gene_wlen / gene_tpm
tx_per_gene <- as.vector(table(gene_vec)[rownames(gene_len)])
mean_len <- rowsum(len_sub, gene_vec, reorder = TRUE) / tx_per_gene
gene_len[gene_tpm == 0] <- mean_len[gene_tpm == 0]
gene_len[gene_len < 1] <- 1

# Exact filter verified against s004.xlsx (ACOD1/AGBL1 have max TPM < 2.1 but >= 10 counts in >= 2 samples)
keep <- rowSums(gene_cnt >= 10) >= 2
cat(sprintf("Total genes: %d | Kept (counts >= 10 in >= 2 samples): %d\n", nrow(gene_cnt), sum(keep)))
gc <- round(gene_cnt[keep, , drop = FALSE])
storage.mode(gc) <- "integer"
gl <- gene_len[keep, , drop = FALSE]

read_pub <- function(fname) {
  lines <- readLines(file.path(data_dir, fname))
  # Skip banner line 1 and header line 2; take first 4 tab-separated columns cleanly
  sp <- strsplit(lines[-c(1, 2)], "\t", fixed = TRUE)
  dt <- data.table(
    Gene = sapply(sp, function(x) if (length(x) >= 1) x[1] else NA_character_),
    pub_baseMean = suppressWarnings(as.numeric(sapply(sp, function(x) if (length(x) >= 2) x[2] else NA_character_))),
    pub_padj = suppressWarnings(as.numeric(sapply(sp, function(x) if (length(x) >= 3) x[3] else NA_character_))),
    pub_lfc = suppressWarnings(as.numeric(sapply(sp, function(x) if (length(x) >= 4) x[4] else NA_character_)))
  )
  dt[!is.na(Gene) & nzchar(Gene) & !is.na(pub_lfc)]
}

calc_auc <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_full52_contrast <- function(label, col_name, ref_level, alt_level, pub_file, grp1_idx, grp0_idx) {
  cd <- as.data.frame(sdrf)
  rownames(cd) <- cd$sample_id
  cd[[col_name]] <- relevel(factor(cd[[col_name]]), ref = ref_level)
  form <- as.formula(paste0("~ ", col_name))

  dds <- DESeqDataSetFromMatrix(countData = gc, colData = cd, design = form)
  assays(dds)[["avgTxLength"]] <- gl
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- paste0(col_name, "_", alt_level, "_vs_", ref_level)
  res_wald <- results(dds, name = coef_name)
  res_lfc1 <- results(dds, name = coef_name, lfcThreshold = 1)
  res_bug  <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  n_rep <- if (has_rep) sum(rowSums(counts(dds, replaced = TRUE) != counts(dds)) > 0) else 0L

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_bug$baseMean,
    wald_lfc = res_wald$log2FoldChange,
    bug_lfc = res_bug$log2FoldChange,
    fix_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    padj_lfc1 = res_lfc1$padj,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fix_lfc - df$bug_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) & (sign(df$bug_lfc) != sign(df$fix_lfc)) & (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$sig_lfc1 <- !is.na(df$padj_lfc1) & df$padj_lfc1 < 0.05

  pub <- read_pub(pub_file)
  m_pub <- merge(df, pub, by.x = "gene", by.y = "Gene", all.x = TRUE)
  vp <- m_pub[!is.na(m_pub$pub_lfc) & !is.na(m_pub$bug_lfc), ]
  pub_r <- if (nrow(vp) > 3) cor(vp$bug_lfc, vp$pub_lfc) else NA
  pub_med_diff <- if (nrow(vp) > 3) median(abs(vp$bug_lfc - vp$pub_lfc)) else NA
  pub_bm_r <- if (nrow(vp) > 3) cor(vp$baseMean, vp$pub_baseMean) else NA

  sig_flips <- m_pub[m_pub$sig & m_pub$flip, ]
  voom_agree <- 0L; wilcox_agree <- 0L; top_flips <- list()
  if (nrow(sig_flips) > 0) {
    dge <- DGEList(counts = gc)
    dge <- calcNormFactors(dge)
    dmat <- model.matrix(form, data = cd)
    v <- voom(dge, dmat, plot = FALSE)
    fit <- eBayes(lmFit(v, dmat))
    vcol <- paste0(col_name, alt_level)
    voom_lfc <- fit$coefficients[, vcol]
    norm_cnt <- counts(dds, normalized = TRUE)

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, grp1_idx], norm_cnt[g, grp0_idx])
      fs <- sign(sig_flips$fix_lfc[i])
      if (!is.na(vl) && sign(vl) == fs) voom_agree <- voom_agree + 1L
      if (!is.na(auc) && sign(auc - 0.5) == fs) wilcox_agree <- wilcox_agree + 1L
      if (i <= 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g, bug_lfc = sig_flips$bug_lfc[i], fix_lfc = sig_flips$fix_lfc[i],
          wald_lfc = sig_flips$wald_lfc[i], padj = sig_flips$padj[i],
          padj_lfc1 = sig_flips$padj_lfc1[i], voom_lfc = vl, auc = auc,
          pub_lfc = sig_flips$pub_lfc[i], pub_padj = sig_flips$pub_padj[i]
        )
      }
    }
  }

  # Also check published DEGs that had large LFC shifts (even if not sign-flipped)
  pub_shifted <- vp[abs(vp$delta) >= 0.5, ]
  pub_shifted <- pub_shifted[order(-pub_shifted$abs_delta), ]
  pub_flips_n <- sum(vp$flip, na.rm = TRUE)

  n_sig_flips <- nrow(sig_flips)
  n_total_flips <- sum(df$flip, na.rm = TRUE)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("\n[%s] n=52 (%d vs %d) | tested=%d replaced=%d | flips: total=%d sig(padj<.05)=%d sig_lfc1=%d pub_flips=%d | sig|d|>=1: %d | max|d|_sig=%.3f max|d|_all=%.3f | voom=%d/%d wilcox=%d/%d | pub_n=%d/%d r=%.5f med_diff=%.4f bm_r=%.6f\n",
              label, length(grp1_idx), length(grp0_idx), nrow(df), n_rep,
              n_total_flips, n_sig_flips, sum(df$sig_lfc1 & df$flip, na.rm = TRUE), pub_flips_n,
              n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all,
              voom_agree, n_sig_flips, wilcox_agree, n_sig_flips,
              nrow(vp), nrow(pub), ifelse(is.na(pub_r), -9, pub_r),
              ifelse(is.na(pub_med_diff), -1, pub_med_diff),
              ifelse(is.na(pub_bm_r), -9, pub_bm_r)))
  for (tf in top_flips) {
    cat(sprintf("   FLIP %s: bug=%.3f ❌ -> fix=%.3f ✅ (wald=%.3f, padj=%.3g, padj_lfc1=%s, voom=%.3f, auc=%.3f, pub_lfc=%s)\n",
                tf$gene, tf$bug_lfc, tf$fix_lfc, tf$wald_lfc, tf$padj,
                ifelse(is.na(tf$padj_lfc1), "NA", sprintf("%.3g", tf$padj_lfc1)),
                tf$voom_lfc, tf$auc, ifelse(is.na(tf$pub_lfc), "NA", sprintf("%.3f", tf$pub_lfc))))
  }
  if (nrow(pub_shifted) > 0) {
    cat(sprintf("   Published DEGs with |delta| >= 0.5: %d (top 5):\n", nrow(pub_shifted)))
    for (j in seq_len(min(5, nrow(pub_shifted)))) {
      cat(sprintf("     PUB_SHIFT %s: pub=%.3f bug=%.3f -> fix=%.3f (delta=%.3f, padj=%.3g)\n",
                  pub_shifted$gene[j], pub_shifted$pub_lfc[j], pub_shifted$bug_lfc[j], pub_shifted$fix_lfc[j],
                  pub_shifted$delta[j], pub_shifted$padj[j]))
    }
  }

  list(
    contrast = label, design = paste0("~ ", col_name),
    n_alt = length(grp1_idx), n_ref = length(grp0_idx),
    n_genes_tested = nrow(df), n_replaced = n_rep,
    n_total_flips = n_total_flips, n_sig_flips = n_sig_flips,
    n_sig_lfc1_flips = sum(df$sig_lfc1 & df$flip, na.rm = TRUE),
    n_pub_flips = pub_flips_n,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig, max_abs_delta_all = max_abs_delta_all,
    voom_agree = voom_agree, wilcox_agree = wilcox_agree,
    pub_matched = nrow(vp), pub_total = nrow(pub),
    pub_pearson = pub_r, pub_med_diff = pub_med_diff, pub_bm_r = pub_bm_r,
    top_flips = top_flips
  )
}

res_all <- list()
# 1. DSP vs DNP (25 vs 27, design = ~ tissue across all 52 samples)
res_all[["DSP_vs_DNP"]] <- run_full52_contrast(
  "DSP_vs_DNP", "tissue", "DNP", "DSP", "pub_DSP_vs_DNP.tsv",
  which(sdrf$tissue == "DSP"), which(sdrf$tissue == "DNP")
)
# 2. DSP+FMDVhighpos vs DSP+FMDVneg (8 vs 7, design = ~ group across all 52 samples)
res_all[["DSP_highpos_vs_DSP_neg"]] <- run_full52_contrast(
  "DSP_highpos_vs_DSP_neg", "group", "DSP_negativ", "DSP_positiv", "pub_DSP_highpos_vs_DSP_neg.tsv",
  which(sdrf$group == "DSP_positiv"), which(sdrf$group == "DSP_negativ")
)
# 3. DSP+FMDVneg vs DNP+FMDVneg (7 vs 11, design = ~ group across all 52 samples)
res_all[["DSP_neg_vs_DNP_neg"]] <- run_full52_contrast(
  "DSP_neg_vs_DNP_neg", "group", "DNP_negativ", "DSP_negativ", "pub_DSP_neg_vs_DNP_neg.tsv",
  which(sdrf$group == "DSP_negativ"), which(sdrf$group == "DNP_negativ")
)

write_json(res_all, file.path(data_dir, "replay_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved PMC12829788 replay_results.json\n")
