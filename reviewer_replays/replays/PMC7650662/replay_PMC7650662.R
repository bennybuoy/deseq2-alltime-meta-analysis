#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7650662)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7650662
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay
# PMCID:      PMC7650662
# DOI:        10.3390/cancers12102769
# Journal:    Cancers (2020)
# Accession:  TCGA-LAML (GDC raw RNA-seq counts via LAML_clean.rds; n=151)
#             Clinical risk metadata: TCGA Research Network 2013 (laml_tcga_pub)
# Design:     Pairwise risk-group comparisons (~ risk_group), excluding FAB M3
#             and BCR-ABL1, requiring matched RISK_CYTO == RISK_MOLECULAR:
#             - Poor vs Good (n=32 vs n=17)
#             - Intermediate vs Good (n=76 vs n=17; paper reports 75 vs 17)
# Filter:     rowSums(counts) >= 10 (Methods 4.2.3)
# Shrinkage:  lfcShrink(..., type = "normal") [DESeq2 v1.22 default in R 3.5.2,
#             consistent with contrast= usage & Love 2014 citation]; plus
#             apeglm sensitivity check.
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

se <- readRDS(file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "LAML_clean.rds"))
clin <- read.delim(file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7650662", "laml_tcga_pub_clinical.tsv"),
                   stringsAsFactors = FALSE)

counts_all <- se$counts
gene_info <- se$gene_info
sym_map <- setNames(gene_info$gene_name, gene_info$gene_id)

pids <- substr(colnames(counts_all), 1, 12)
m <- clin[match(pids, clin$patientId), ]
has_bcr <- grepl("BCR|9;22|t\\(9;22", paste(m$CYTOGENETICS, m$CYTOGENETIC_CODE_OTHER), ignore.case = TRUE)
keep_pt <- (is.na(m$FAB) | m$FAB != "M3") & !has_bcr &
  (is.na(m$AGE) | as.numeric(m$AGE) > 18) &
  m$RISK_CYTO == m$RISK_MOLECULAR &
  m$RISK_CYTO %in% c("Good", "Intermediate", "Poor")

cat("Matched eligible patients by risk group:\n")
print(table(m$RISK_CYTO[keep_pt]))

# Table 1 published values for TCGA-LAML cross-check
pub_poor <- c(CCDC186 = 0.51, CEACAM1 = 1.67, CEACAM3 = 1.59, CEACAM6 = 1.96,
              CEACAM8 = 2.33, MORC4 = 1.98, MYH11 = -1.05, SAGE1 = 0.11,
              SLC34A2 = 2.89, STEAP1 = 2.38, DNMT3B = 2.62, HOXA10 = 3.42)
pub_inter <- c(BMX = 2.57, CCDC186 = 0.46, CEACAM3 = 1.71, DDX43 = -0.95,
               FOLH1 = -1.94, MORC4 = 1.45, MYH11 = -1.15, SAGE1 = 0.89,
               SLC34A2 = 2.12, SSX2IP = 0.77, STEAP1 = 2.51, DNMT3B = 1.95,
               HOXA3 = 5.30, HOXA10 = 3.55)

run_pair <- function(g_num, g_den, pub_vec) {
  label <- paste0(g_num, "_vs_", g_den)
  idx <- which(keep_pt & m$RISK_CYTO %in% c(g_num, g_den))
  mat <- counts_all[, idx, drop = FALSE]
  storage.mode(mat) <- "integer"
  # Pre-filter: total counts >= 10 across samples (Methods 4.2.3)
  mat <- mat[rowSums(mat) >= 10, , drop = FALSE]

  grp <- factor(m$RISK_CYTO[idx], levels = c(g_den, g_num))
  colData <- data.frame(risk_group = grp, row.names = colnames(mat))
  cat("\n============================================================\n")
  cat("Contrast:", label, "| genes >=10:", nrow(mat), "| n:", paste(table(grp), collapse = " vs "), "\n")

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = colData, design = ~ risk_group)
  dds <- DESeq(dds)
  n_rep <- sum(mcols(dds)$replace, na.rm = TRUE)
  cat("Cook's-replaced genes:", n_rep, "\n")

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  coef_name <- paste0("risk_group_", g_num, "_vs_", g_den)
  res_unsh <- results(dds, contrast = c("risk_group", g_num, g_den), alpha = 0.01)

  # Primary shrinkage: type = "normal" (DESeq2 v1.22 default in R 3.5.2)
  res_bug_norm <- lfcShrink(dds, contrast = c("risk_group", g_num, g_den),
                            res = res_unsh, type = "normal", quiet = TRUE)
  res_fix_norm <- lfcShrink(dds_rep, contrast = c("risk_group", g_num, g_den),
                            res = res_unsh, type = "normal", quiet = TRUE)

  # Sensitivity shrinkage: type = "apeglm"
  res_bug_ape <- lfcShrink(dds, coef = coef_name, res = res_unsh, type = "apeglm", quiet = TRUE)
  res_fix_ape <- lfcShrink(dds_rep, coef = coef_name, res = res_unsh, type = "apeglm", quiet = TRUE)

  # Comparators
  dm <- model.matrix(~ 0 + risk_group, data = colData)
  colnames(dm) <- levels(grp)
  v <- voom(mat, dm, plot = FALSE)
  fit <- eBayes(contrasts.fit(lmFit(v, dm), makeContrasts(contrasts = paste0(g_num, " - ", g_den), levels = dm)))
  voom_lfc <- fit$coefficients[, 1]

  norm_cts <- counts(dds, normalized = TRUE)
  idx1 <- which(grp == g_num)
  idx0 <- which(grp == g_den)
  wilcox_auc <- function(g) {
    x <- norm_cts[g, idx1]
    y <- norm_cts[g, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
  }

  summarize_shrink <- function(stype, rb, rf) {
    lfc_b <- rb$log2FoldChange
    lfc_f <- rf$log2FoldChange
    padj <- res_unsh$padj
    delta <- lfc_f - lfc_b
    valid <- !is.na(lfc_b) & !is.na(lfc_f)
    is_flip <- valid & (sign(lfc_b) != sign(lfc_f)) & (lfc_b != 0) & (lfc_f != 0)
    is_sig05 <- !is.na(padj) & padj < 0.05
    is_sig01 <- !is.na(padj) & padj < 0.01
    is_sig_flip <- is_flip & is_sig05
    is_sig01_flip <- is_flip & is_sig01
    is_sig_d1 <- is_sig05 & valid & (abs(delta) >= 1)

    sf_idx <- which(is_sig_flip)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
    top_flips <- list()
    if (length(sf_idx) > 0) {
      ord <- sf_idx[order(-abs(delta[sf_idx]))]
      for (i in ord) {
        g <- rownames(mat)[i]
        vl <- unname(voom_lfc[g])
        auc <- wilcox_auc(g)
        if (!is.na(vl) && vl != 0) {
          voom_total <- voom_total + 1L
          if (sign(vl) == sign(lfc_f[i])) voom_fixed <- voom_fixed + 1L
        }
        if (!is.na(auc) && auc != 0.5) {
          wilcox_total <- wilcox_total + 1L
          if (sign(auc - 0.5) == sign(lfc_f[i])) wilcox_fixed <- wilcox_fixed + 1L
        }
        if (length(top_flips) < 15) {
          top_flips[[length(top_flips) + 1]] <- list(
            gene_id = g,
            symbol = unname(sym_map[g]),
            padj = padj[i],
            lfc_unshrunk = res_unsh$log2FoldChange[i],
            lfc_buggy = lfc_b[i],
            lfc_fixed = lfc_f[i],
            delta = delta[i],
            voom_lfc = vl,
            wilcox_auc = auc
          )
        }
      }
    }

    sig_valid <- which(is_sig05 & valid)
    max_d_sig <- if (length(sig_valid) > 0) max(abs(delta[sig_valid])) else 0

    # Cross-check Table 1 genes
    t1_rows <- list()
    pub_vals <- c(); bug_vals <- c(); fix_vals <- c()
    for (sym in names(pub_vec)) {
      hits <- which(unname(sym_map[rownames(mat)]) == sym)
      if (length(hits) >= 1) {
        h <- hits[which.max(res_unsh$baseMean[hits])]
        pub_vals <- c(pub_vals, pub_vec[[sym]])
        bug_vals <- c(bug_vals, lfc_b[h])
        fix_vals <- c(fix_vals, lfc_f[h])
        t1_rows[[sym]] <- list(pub = pub_vec[[sym]], unsh = res_unsh$log2FoldChange[h],
                               bug = lfc_b[h], fix = lfc_f[h], padj = padj[h],
                               replaced = isTRUE(mcols(dds)$replace[h]))
      }
    }
    t1_cor <- if (length(pub_vals) >= 3) cor(pub_vals, bug_vals, use = "complete.obs") else NA

    cat(sprintf("  [%s | %s] tested=%d | rep=%d | tot_flips=%d | sig05_flips=%d (sig01=%d) | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d | T1_cor=%.4f\n",
                label, stype, sum(!is.na(padj)), n_rep, sum(is_flip), sum(is_sig_flip), sum(is_sig01_flip),
                sum(is_sig_d1), max_d_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total, t1_cor))
    for (tf in head(top_flips, 6)) {
      cat(sprintf("    %s (%s): padj=%.3e | unsh=%.3f | bug=%.3f -> fix=%.3f (d=%.3f) | voom=%.3f | auc=%.3f\n",
                  tf$gene_id, tf$symbol, tf$padj, tf$lfc_unshrunk, tf$lfc_buggy, tf$lfc_fixed, tf$delta, tf$voom_lfc, tf$wilcox_auc))
    }

    list(
      shrinkage = stype,
      contrast = label,
      n_genes_tested = as.integer(sum(!is.na(padj))),
      n_replaced = as.integer(n_rep),
      n_total_flips = as.integer(sum(is_flip)),
      n_sig_flips = as.integer(sum(is_sig_flip)),
      n_sig01_flips = as.integer(sum(is_sig01_flip)),
      n_sig_delta_ge_1 = as.integer(sum(is_sig_d1)),
      max_abs_delta_sig = max_d_sig,
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      table1_cor_buggy = t1_cor,
      table1_check = t1_rows,
      top_sig_flips = top_flips
    )
  }

  list(
    n_num = sum(grp == g_num),
    n_den = sum(grp == g_den),
    normal = summarize_shrink("normal", res_bug_norm, res_fix_norm),
    apeglm = summarize_shrink("apeglm", res_bug_ape, res_fix_ape)
  )
}

out <- list(
  pmcid = "PMC7650662",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  Poor_vs_Good = run_pair("Poor", "Good", pub_poor),
  Intermediate_vs_Good = run_pair("Intermediate", "Good", pub_inter)
)

write_json(out, file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC7650662", "out_PMC7650662.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nSaved ./results/PMC7650662/out_PMC7650662.json\n")
