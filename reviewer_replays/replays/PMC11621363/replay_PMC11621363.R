# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11621363)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11621363
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11621363")

# Load recount3 SRP187189 metadata and gene_sums
sra <- fread(file.path(data_dir, "sra.sra.SRP187189.MD.gz"))
qc  <- fread(file.path(data_dir, "sra.recount_qc.SRP187189.MD.gz"))
md  <- merge(sra[, .(external_id, sample_title, experiment_title)],
             qc[, .(external_id, avg_len = star.average_mapped_length)],
             by = "external_id")

# Exact female E12.5 placenta samples from MOESM4 Sheet A (GSE127554)
wt_fwd <- c("Pl_FixC_++_1","Pl_FixC_++_2","Pl_FixC_++_3",
            "Pl_DxC_++_1","Pl_DxC_++_2",
            "Pl_DFxC_++_1","Pl_DFxC_++_2","Pl_DFxC_++_3")
wt_rev <- c("Pl_CxFi_++_1","Pl_CxFi_++_2","Pl_CxFi_++_3",
            "Pl_CxD_++_1","Pl_CxD_++_2","Pl_CxD_++_3",
            "Pl_CxDF_++_1","Pl_CxDF_++_2","Pl_CxDF_++_3")

mut_sets <- list(
  CASTxFi = list(wt = wt_rev, mut = c("Pl_CxFi_+-_1","Pl_CxFi_+-_2","Pl_CxFi_+-_3"),
                 pub_lfc = "CASTxFi_log2FC_shrunk (∆Xi)", pub_padj = "CASTxFi_padj (∆Xi)"),
  CASTxD  = list(wt = wt_rev, mut = c("Pl_CxD_+-_1","Pl_CxD_+-_2","Pl_CxD_+-_3"),
                 pub_lfc = "CASTxD_log2FC_shrunk (∆Xi)", pub_padj = "CASTxD_padj (∆Xi)"),
  CASTxFD = list(wt = wt_rev, mut = c("Pl_CxDF_+-_1","Pl_CxDF_+-_2","Pl_CxDF_+-_3"),
                 pub_lfc = "CASTxFD_log2FC_shrunk (∆Xi)", pub_padj = "CASTxFD_padj (∆Xi)"),
  FixCAST = list(wt = wt_fwd, mut = c("Pl_FixC_-+_1","Pl_FixC_-+_2","Pl_FixC_-+_3"),
                 pub_lfc = "FixCAST_log2FC_shrunk (∆Xa)", pub_padj = "FixCAST_padj (∆Xa)"),
  DxCAST  = list(wt = wt_fwd, mut = c("Pl_DxC_-+_1","Pl_DxC_-+_2","Pl_DxC_-+_3"),
                 pub_lfc = "DxCAST_log2FC_shrunk (∆Xa)", pub_padj = "DxCAST_padj (∆Xa)"),
  FDxCAST = list(wt = wt_fwd, mut = c("Pl_DFxC_-+_1","Pl_DFxC_-+_2","Pl_DFxC_-+_3"),
                 pub_lfc = "FDxCAST_log2FC_shrunk (∆Xa)", pub_padj = "FDxCAST_padj (∆Xa)")
)

all_samples <- unique(c(wt_fwd, wt_rev, unlist(lapply(mut_sets, `[[`, "mut"))))
md_sub <- md[sample_title %in% all_samples]
cat("Matched SRR runs:", nrow(md_sub), "for", length(unique(md_sub$sample_title)), "unique samples\n")

# Load gene_sums (skip comment lines starting with ##)
gs <- fread(file.path(data_dir, "sra.gene_sums.SRP187189.M023.gz"), skip = 2)
gene_ids <- sub("\\..*$", "", gs[[1]])
srr_cols <- intersect(md_sub$external_id, colnames(gs))

# Convert bp sums to integer fragment counts per SRR and sum technical runs per sample_title
mat_srr <- as.matrix(gs[, ..srr_cols])
avg_lens <- md_sub$avg_len[match(srr_cols, md_sub$external_id)]
mat_cnt_srr <- sweep(mat_srr, 2, avg_lens, "/")

sample_titles <- unique(md_sub$sample_title)
cnt_mat <- matrix(0, nrow = nrow(mat_cnt_srr), ncol = length(sample_titles),
                  dimnames = list(gene_ids, sample_titles))
for (st in sample_titles) {
  srrs <- intersect(md_sub[sample_title == st, external_id], srr_cols)
  if (length(srrs) == 1) {
    cnt_mat[, st] <- round(mat_cnt_srr[, srrs])
  } else {
    cnt_mat[, st] <- round(rowSums(mat_cnt_srr[, srrs, drop = FALSE]))
  }
}
storage.mode(cnt_mat) <- "integer"

# Load published MOESM4 Sheet E
pub <- fread(file.path(data_dir, "published_E_DESeq2_placenta.tsv"), na.strings = c("NA", ""))
pub[, ens := sub("\\..*$", "", Ensembl_gene_id)]

calc_auc <- function(x_mut, x_wt) {
  r <- rank(c(x_mut, x_wt))
  n1 <- length(x_mut); n0 <- length(x_wt)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

results_list <- list()

for (cname in names(mut_sets)) {
  spec <- mut_sets[[cname]]
  samps <- c(spec$wt, spec$mut)
  cond <- factor(c(rep("WT", length(spec$wt)), rep(cname, length(spec$mut))),
                 levels = c("WT", cname))
  sub_cnt <- cnt_mat[, samps, drop = FALSE]
  # Exact paper pre-filter: rowSums(counts) >= 1 (02_DESeq2_pipeline.R line 53)
  keep <- rowSums(sub_cnt) >= 1
  sub_cnt <- sub_cnt[keep, , drop = FALSE]

  coldata <- data.frame(condition = cond, row.names = samps)
  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- paste0("condition_", cname, "_vs_WT")
  res_wald <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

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
    bug_lfc = res_bug$log2FoldChange,
    fix_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fix_lfc - df$bug_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) & (sign(df$bug_lfc) != sign(df$fix_lfc)) & (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$sig_paper <- !is.na(df$padj) & df$padj <= 0.01

  # Correlation with published table
  m_pub <- merge(df, pub[, .(ens, Mgi_symbol, pub_lfc = get(spec$pub_lfc), pub_padj = get(spec$pub_padj))],
                 by.x = "gene", by.y = "ens", all.x = TRUE)
  valid_pub <- m_pub[!is.na(m_pub$pub_lfc) & !is.na(m_pub$bug_lfc), ]
  cor_bug_pub <- if (nrow(valid_pub) > 10) cor(valid_pub$bug_lfc, valid_pub$pub_lfc, method = "spearman") else NA
  sig_pub <- valid_pub[!is.na(valid_pub$pub_padj) & valid_pub$pub_padj < 0.05, ]
  cor_sig_pub <- if (nrow(sig_pub) > 5) cor(sig_pub$bug_lfc, sig_pub$pub_lfc, method = "pearson") else NA

  # Comparators: limma-voom + Wilcoxon AUC on normalized counts
  sig_flips <- m_pub[m_pub$sig & m_pub$flip, ]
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

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, spec$mut], norm_cnt[g, spec$wt])
      fix_sign <- sign(sig_flips$fix_lfc[i])
      if (!is.na(vl) && sign(vl) == fix_sign) voom_agree <- voom_agree + 1L
      if (!is.na(auc) && sign(auc - 0.5) == fix_sign) wilcox_agree <- wilcox_agree + 1L
      if (i <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          symbol = if (is.na(sig_flips$Mgi_symbol[i])) g else sig_flips$Mgi_symbol[i],
          bug_lfc = sig_flips$bug_lfc[i],
          fix_lfc = sig_flips$fix_lfc[i],
          wald_lfc = sig_flips$wald_lfc[i],
          padj = sig_flips$padj[i],
          voom_lfc = vl,
          auc = auc,
          pub_lfc = sig_flips$pub_lfc[i],
          pub_padj = sig_flips$pub_padj[i]
        )
      }
    }
  }

  n_sig_flips <- nrow(sig_flips)
  n_sig_paper_flips <- sum(df$sig_paper & df$flip, na.rm = TRUE)
  n_total_flips <- sum(df$flip, na.rm = TRUE)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("\n[%s] n_wt=%d n_mut=%d | tested=%d replaced=%d (mcol=%d) | flips: total=%d sig(0.05)=%d sig(0.01)=%d | sig|d|>=1: %d | max|d|_sig=%.3f max|d|_all=%.3f | voom=%d/%d wilcox=%d/%d | pub_spearman=%.3f pub_sig_pearson=%.3f (n=%d)\n",
              cname, length(spec$wt), length(spec$mut), nrow(df), n_rep, n_rep_mcol,
              n_total_flips, n_sig_flips, n_sig_paper_flips, n_sig_delta_ge_1,
              max_abs_delta_sig, max_abs_delta_all, voom_agree, n_sig_flips, wilcox_agree, n_sig_flips,
              ifelse(is.na(cor_bug_pub), -9, cor_bug_pub), ifelse(is.na(cor_sig_pub), -9, cor_sig_pub), nrow(sig_pub)))
  if (length(top_flips) > 0) {
    for (tf in top_flips) {
      cat(sprintf("   FLIP %s (%s): bug=%.3f ❌ -> fix=%.3f ✅ (wald=%.3f, padj=%.3g, voom=%.3f, auc=%.3f, pub_lfc=%s, pub_padj=%s)\n",
                  tf$symbol, tf$gene, tf$bug_lfc, tf$fix_lfc, tf$wald_lfc, tf$padj, tf$voom_lfc, tf$auc,
                  ifelse(is.na(tf$pub_lfc), "NA", sprintf("%.3f", tf$pub_lfc)),
                  ifelse(is.na(tf$pub_padj), "NA", sprintf("%.3g", tf$pub_padj))))
    }
  }

  results_list[[cname]] <- list(
    contrast = cname,
    n_wt = length(spec$wt),
    n_mut = length(spec$mut),
    n_genes_tested = nrow(df),
    n_replaced = n_rep,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_paper_flips = n_sig_paper_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree = voom_agree,
    wilcox_agree = wilcox_agree,
    pub_spearman = cor_bug_pub,
    pub_sig_pearson = cor_sig_pub,
    top_flips = top_flips
  )
}

write_json(results_list, file.path(data_dir, "replay_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved results to", file.path(data_dir, "replay_results.json"), "\n")
