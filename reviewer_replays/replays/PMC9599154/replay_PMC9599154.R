#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9599154)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9599154
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9599154
# Citation : Schwaiger S et al., Biomedicines (2022) 10(10):2440
# DOI      : 10.3390/biomedicines10102440
# Title    : Progeria and Aging - Omics Based Comparative Analysis
# Accession: GEO GSE113957 (NCBI GEO RNA-seq raw integer counts generated from
#            SRA: GSE113957_raw_counts_GRCh38.p13_NCBI.tsv.gz + NCBI FTP
#            Homo_sapiens.gene_info.gz for Entrez GeneID -> Symbol mapping)
#            Exact published cohorts per Sec. 2.2:
#              - Nonagenarians (aged 90+, n = 7 >= 7):
#                GSM3124621 (90), GSM3124622 (91), GSM3124623 (92),
#                GSM3124624 (96), GSM3124670 (94), GSM3124673 (90),
#                GSM3124676 (92)
#              - Healthy children (aged 6-9, n = 6):
#                GSM3124630 (6), GSM3124631 (7), GSM3124632 (7),
#                GSM3124633 (8), GSM3124634 (8), GSM3124635 (9)
#              - HGPS patients (aged 6-8, n = 5, sensitivity 3-group model):
#                GSM3124693, GSM3124694, GSM3124698, GSM3124699, GSM3124701
# Design   : ~ group (primary: 7 Nonagenarians vs 6 Healthy children;
#            sensitivity: 3-group model including 5 HGPS)
# Shrinkage: lfcShrink(dds, coef = "group_Nonagenarian_vs_Child",
#            type = "apeglm") [explicit in Methods Sec. 2.4: DESeq2 v1.36.0 +
#            apeglm v1.18.0]
# Fix      : dds_rep <- dds
#            if ("replaceCounts" %in% assayNames(dds_rep))
#              counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("Versions: DESeq2=%s, apeglm=%s, limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("PMC9599154_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9599154"))
out_json <- Sys.getenv("PMC9599154_OUT_JSON",
                       unset = file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9599154", "replay_PMC9599154_out.json"))
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

df <- read.delim(file.path(data_dir, "GSE113957_raw_counts_GRCh38.p13_NCBI.tsv.gz"),
                 check.names = FALSE, stringsAsFactors = FALSE)
annot <- read.delim(file.path(data_dir, "Homo_sapiens.gene_info.gz"),
                    check.names = FALSE, stringsAsFactors = FALSE, quote = "", comment.char = "")
sym_map <- setNames(as.character(annot$Symbol), as.character(annot$GeneID))

cnt_all <- as.matrix(df[, -1, drop = FALSE])
rownames(cnt_all) <- as.character(df$GeneID)
storage.mode(cnt_all) <- "integer"

nonag_gsms <- c("GSM3124621", "GSM3124622", "GSM3124623", "GSM3124624",
                "GSM3124670", "GSM3124673", "GSM3124676")
child_gsms <- c("GSM3124630", "GSM3124631", "GSM3124632", "GSM3124633",
                "GSM3124634", "GSM3124635")
hgps_gsms  <- c("GSM3124693", "GSM3124694", "GSM3124698", "GSM3124699",
                "GSM3124701")

pub_genes <- c("KRT8", "KRT18", "ACKR4", "CCL2", "UCP2", "ADAMTS15", "ACTN4P1", "WNT16", "IGFBP2")

calc_wilcox_auc <- function(x_num, x_den) {
  n1 <- length(x_num); n0 <- length(x_den)
  r <- rank(c(x_num, x_den))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_model <- function(gsms, groups, ref_lvl, num_lvl, min_sum, label) {
  m <- data.frame(sample = gsms, group = relevel(factor(groups), ref = ref_lvl),
                  row.names = gsms, stringsAsFactors = FALSE)
  cmat <- cnt_all[, gsms, drop = FALSE]
  cmat <- cmat[rowSums(cmat) >= min_sum, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = cmat, colData = m, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- paste0("group_", num_lvl, "_vs_", ref_lvl)
  res <- results(dds, name = coef_name)
  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  b <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  f <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  des_mat <- model.matrix(~ group, data = m)
  v <- voom(cmat, design = des_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, des_mat))
  voom_col <- paste0("group", num_lvl)
  voom_lfc <- fit$coefficients[, voom_col]
  norm_cts <- counts(dds, normalized = TRUE)
  idx_num <- which(m$group == num_lvl)
  idx_den <- which(m$group == ref_lvl)

  sig05 <- !is.na(b$padj) & b$padj < 0.05
  delta_all <- abs(b$log2FoldChange - f$log2FoldChange)
  flips_all <- which(!is.na(b$log2FoldChange) & !is.na(f$log2FoldChange) &
                       sign(b$log2FoldChange) != sign(f$log2FoldChange) &
                       b$log2FoldChange != 0 & f$log2FoldChange != 0)
  flips_sig <- intersect(flips_all, which(sig05))
  d1_sig <- sum(sig05 & delta_all >= 1, na.rm = TRUE)
  maxd_sig <- if (any(sig05)) max(delta_all[sig05], na.rm = TRUE) else 0
  maxd_all <- max(delta_all, na.rm = TRUE)

  voom_agree <- 0L; wilcox_agree <- 0L
  flip_rows <- list()
  if (length(flips_sig) > 0) {
    ord <- flips_sig[order(-delta_all[flips_sig])]
    for (g in ord) {
      gid <- rownames(b)[g]
      vlfc <- unname(voom_lfc[gid])
      auc <- calc_wilcox_auc(norm_cts[gid, idx_num], norm_cts[gid, idx_den])
      fix_s <- sign(f$log2FoldChange[g])
      v_ok <- !is.na(vlfc) && sign(vlfc) == fix_s
      w_ok <- !is.na(auc) && ((fix_s > 0 && auc > 0.5) || (fix_s < 0 && auc < 0.5))
      if (v_ok) voom_agree <- voom_agree + 1L
      if (w_ok) wilcox_agree <- wilcox_agree + 1L
      flip_rows[[length(flip_rows) + 1L]] <- list(
        gene_id = gid,
        symbol = unname(sym_map[gid]),
        replaced = isTRUE(mcols(dds)$replace[g]),
        baseMean = round(b$baseMean[g], 2),
        unshrunk_lfc = signif(res$log2FoldChange[g], 6),
        buggy_lfc = signif(b$log2FoldChange[g], 6),
        fixed_lfc = signif(f$log2FoldChange[g], 6),
        abs_delta = signif(delta_all[g], 6),
        padj = signif(b$padj[g], 6),
        voom_lfc = signif(vlfc, 6),
        wilcox_auc = round(auc, 4),
        voom_agrees_fixed = v_ok,
        wilcox_agrees_fixed = w_ok
      )
    }
  }

  # Published headline genes check
  pub_check <- list()
  for (pg in pub_genes) {
    w <- which(sym_map == pg)
    if (length(w) > 0 && names(sym_map)[w[1]] %in% rownames(b)) {
      gid <- names(sym_map)[w[1]]
      pub_check[[pg]] <- list(
        gene_id = gid,
        padj = signif(b[gid, "padj"], 6),
        unshrunk_lfc = signif(res[gid, "log2FoldChange"], 6),
        buggy_lfc = signif(b[gid, "log2FoldChange"], 6),
        fixed_lfc = signif(f[gid, "log2FoldChange"], 6),
        replaced = isTRUE(mcols(dds)[gid, "replace"])
      )
    }
  }

  cat(sprintf("[%s] n=%d (%dv%d) tested=%d rep=%d padj<.05=%d | flips_all=%d sig05=%d d>=1_sig=%d max|d|_sig=%.4f max|d|_all=%.4f | voom=%d/%d wilcox=%d/%d\n",
              label, ncol(cmat), length(idx_num), length(idx_den),
              sum(!is.na(res$padj)), n_rep, sum(sig05),
              length(flips_all), length(flips_sig), d1_sig, maxd_sig, maxd_all,
              voom_agree, length(flips_sig), wilcox_agree, length(flips_sig)))
  for (fr in flip_rows) {
    cat(sprintf("   SIG_FLIP %s (%s): unshr=%.4f bug=%.4f fix=%.4f |d|=%.4f padj=%.3g voom=%.4f auc=%.4f\n",
                fr$gene_id, fr$symbol, fr$unshrunk_lfc, fr$buggy_lfc, fr$fixed_lfc,
                fr$abs_delta, fr$padj, fr$voom_lfc, fr$wilcox_auc))
  }

  list(
    label = label,
    coef = coef_name,
    n_samples = ncol(cmat),
    n_numerator = length(idx_num),
    n_denominator = length(idx_den),
    n_genes_tested = sum(!is.na(res$padj)),
    n_padj_lt_05 = sum(sig05),
    n_deg_lfc1_buggy = sum(sig05 & abs(b$log2FoldChange) > 1, na.rm = TRUE),
    n_deg_lfc1_fixed = sum(sig05 & abs(f$log2FoldChange) > 1, na.rm = TRUE),
    n_replaced = n_rep,
    n_total_flips = length(flips_all),
    n_sig_flips = length(flips_sig),
    n_sig_delta_ge_1 = d1_sig,
    max_abs_delta_sig = round(maxd_sig, 4),
    max_abs_delta_all = round(maxd_all, 4),
    voom_fixed = voom_agree,
    voom_total = length(flips_sig),
    wilcox_fixed = wilcox_agree,
    wilcox_total = length(flips_sig),
    sig_flips = flip_rows,
    published_gene_check = pub_check
  )
}

results <- list(
  pmcid = "PMC9599154",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  pairwise_Nonag_vs_Child_rowSums10 = run_model(
    c(child_gsms, nonag_gsms),
    c(rep("Child", length(child_gsms)), rep("Nonagenarian", length(nonag_gsms))),
    "Child", "Nonagenarian", 10, "pairwise_Nonag_vs_Child_rowSums10"
  ),
  pairwise_Nonag_vs_Child_gt0 = run_model(
    c(child_gsms, nonag_gsms),
    c(rep("Child", length(child_gsms)), rep("Nonagenarian", length(nonag_gsms))),
    "Child", "Nonagenarian", 1, "pairwise_Nonag_vs_Child_gt0"
  ),
  threegroup_Nonag_vs_Child_rowSums10 = run_model(
    c(child_gsms, nonag_gsms, hgps_gsms),
    c(rep("Child", length(child_gsms)), rep("Nonagenarian", length(nonag_gsms)), rep("HGPS", length(hgps_gsms))),
    "Child", "Nonagenarian", 10, "threegroup_Nonag_vs_Child_rowSums10"
  )
)

write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
