#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12407147)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12407147
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay for PMC12407147
# Paper: Frontiers in Anesthesiology (2024-12-05), DOI 10.3389/fanes.2024.1464004
# "Towards a precision approach to anesthetic/analgesic immunomodulation in cancer"
# Data: Local TCGA clean raw integer counts (<DATA_DIR>*.rds)
#       + cBioPortal TCGA PanCanAtlas 2018 TMB_NONSYNONYMOUS & FRACTION_GENOME_ALTERED
# Methods (Section "Bulk RNA sequencing gene expression data and analysis" & Results):
#   - 18 TCGA solid tumor cohorts (Fig 4): BLCA, BRCA, CESC, CHOL, COAD, GBM, KICH, KIRC, KIRP,
#     LIHC, LUAD, LUSC, PAAD, PRAD, READ, STAD, THCA, UCEC
#   - Prefilter: retain genes where >= 50% of samples had non-zero count data
#   - Design: ~ group (High vs Low TMB; High vs Low FGA), standard DESeq2 + lfcShrink(type="apeglm")
#   - Exact published breakpoints (Results text):
#       TCGA-LUAD: TMB breakpoint = 23.57 muts/Mb; FGA breakpoints = 0.318 (low/mid) & 0.494 (mid/high)
#       TCGA-COAD: TMB breakpoint = 5.9 muts/Mb; FGA breakpoints = 0.004 (low/mid) & 0.465 (mid/high)
#   - Also check all 79 anesthetic/analgesic target receptor genes highlighted in Fig 4!

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12407147")
tcga_dir <- Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")

cbio <- read.delim(file.path(data_dir, "cbioportal_18cohorts_tmb_fga.tsv"), stringsAsFactors = FALSE)
cbio$tmb <- suppressWarnings(as.numeric(cbio$tmb))
cbio$fga <- suppressWarnings(as.numeric(cbio$fga))

# 79 anesthetic/analgesic target receptor genes read from Figure 4 y-axis
receptor_genes <- c(
  "ADRA2A","ADRA2B","ADRA2C",
  "CHRNA1","CHRNA2","CHRNA3","CHRNA4","CHRNA5","CHRNA6","CHRNA7","CHRNA9","CHRNA10",
  "CHRNB1","CHRNB2","CHRNB3","CHRNB4","CHRND","CHRNE","CHRNG",
  "CNR1","CNR2","CNRIP1",
  "GABRA1","GABRA2","GABRA3","GABRA4","GABRA5","GABRA6",
  "GABRB1","GABRB2","GABRB3","GABRD","GABRE","GABRG1","GABRG2","GABRG3","GABRP","GABRQ",
  "GABRR1","GABRR2","GABRR3",
  "GLRA1","GLRA2","GLRA3","GLRA4","GLRB",
  "GRIN1","GRIN2A","GRIN2B","GRIN2C","GRIN2D","GRIN3A","GRIN3B",
  "HTR1A","HTR1B","HTR1D","HTR1E","HTR1F","HTR2A","HTR2B","HTR2C","HTR3A","HTR3B","HTR3C","HTR3D","HTR3E",
  "HTR4","HTR5A","HTR5BP","HTR6","HTR7",
  "OGFR","TLR4","OPRD1","OPRK1","OPRL1","OPRM1","PTGS1","PTGS2"
)

calc_wilcox_auc <- function(norm_mat, is_case) {
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

run_tcga_contrast <- function(cohort, metric, low_cut, high_cut) {
  label <- paste0("TCGA-", cohort, "_", metric)
  cat("\n========================================\n")
  cat(sprintf("Running %s (low <= %.4f vs high >= %.4f)\n", label, low_cut, high_cut))

  rds <- readRDS(file.path(tcga_dir, paste0(cohort, "_clean.rds")))
  cts <- rds$counts
  sm <- rds$sample_meta
  gi <- rds$gene_info

  # Restrict to primary solid tumors (sample_type_code == "01")
  is_prim <- sm$sample_type_code == "01"
  sm <- sm[is_prim, , drop = FALSE]
  cts <- cts[, is_prim, drop = FALSE]
  # Deduplicate by patient_id (take first primary tumor)
  keep_dedup <- !duplicated(sm$patient_id)
  sm <- sm[keep_dedup, , drop = FALSE]
  cts <- cts[, keep_dedup, drop = FALSE]
  colnames(cts) <- sm$patient_id

  # Match cBioPortal TMB/FGA
  sub_cbio <- cbio[cbio$cohort == cohort, , drop = FALSE]
  sub_cbio <- sub_cbio[!duplicated(sub_cbio$patient_id), , drop = FALSE]
  common_pts <- intersect(sm$patient_id, sub_cbio$patient_id)
  sub_cbio <- sub_cbio[match(common_pts, sub_cbio$patient_id), , drop = FALSE]
  vals <- if (metric == "TMB") sub_cbio$tmb else sub_cbio$fga

  if (metric == "TMB") {
    grp <- ifelse(is.na(vals), NA, ifelse(vals >= high_cut, "High", "Low"))
  } else {
    grp <- ifelse(is.na(vals), NA, ifelse(vals >= high_cut, "High", ifelse(vals <= low_cut, "Low", NA)))
  }

  keep_pts <- !is.na(grp)
  meta <- data.frame(
    patient_id = common_pts[keep_pts],
    group = factor(grp[keep_pts], levels = c("Low", "High")),
    stringsAsFactors = FALSE
  )
  rownames(meta) <- meta$patient_id
  cts_sub <- cts[, meta$patient_id, drop = FALSE]
  stopifnot(all(cts_sub == floor(cts_sub)), all(cts_sub >= 0))
  storage.mode(cts_sub) <- "integer"

  # Paper prefilter: genes where >= 50% of samples had non-zero count data
  keep_genes <- rowMeans(cts_sub > 0) >= 0.50
  cts_sub <- cts_sub[keep_genes, , drop = FALSE]
  gi_sub <- gi[keep_genes, , drop = FALSE]

  cat(sprintf("Samples: Low=%d, High=%d (total=%d) | Genes (>=50%% nonzero)=%d\n",
              sum(meta$group == "Low"), sum(meta$group == "High"), nrow(meta), nrow(cts_sub)))
  flush.console()

  dds <- DESeqDataSetFromMatrix(countData = cts_sub, colData = meta, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "group_High_vs_Low"
  stopifnot(coef_name %in% resultsNames(dds))

  res_wald <- results(dds, name = coef_name)
  n_replaced <- sum(mcols(dds)$replace, na.rm = TRUE)
  replaced_genes <- rownames(dds)[which(mcols(dds)$replace)]

  # BUGGY default lfcShrink
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # FIXED lfcShrink with Cook's-replaced counts
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  stopifnot(all.equal(res_buggy$padj, res_fixed$padj))

  df <- data.frame(
    gene_id = rownames(res_buggy),
    gene_name = gi_sub$gene_name,
    baseMean = res_buggy$baseMean,
    lfc_wald = res_wald$log2FoldChange,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    padj = res_buggy$padj,
    replaced = rownames(res_buggy) %in% replaced_genes,
    is_receptor = gi_sub$gene_name %in% receptor_genes,
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_buggy - df$lfc_fixed
  df$abs_delta <- abs(df$delta)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05

  # limma-voom comparator
  dge <- DGEList(counts = cts_sub)
  dge <- calcNormFactors(dge)
  des <- model.matrix(~ group, data = meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "groupHigh", number = Inf, sort.by = "none")
  df$voom_lfc <- tt[df$gene_id, "logFC"]
  df$voom_padj <- tt[df$gene_id, "adj.P.Val"]

  # Wilcoxon AUC on normalized counts (compute on all sig flips + receptor genes + replaced sig genes for speed, or all)
  norm_cts <- counts(dds, normalized = TRUE)
  df$wilcox_auc <- calc_wilcox_auc(norm_cts, meta$group == "High")
  df$wilcox_dir <- sign(df$wilcox_auc - 0.5)

  n_genes_tested <- sum(!is.na(df$padj))
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0

  sig_flips_df <- df[df$sign_flip & df$sig, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]
  agree_fixed_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sign(sig_flips_df$voom_lfc)) else 0
  agree_buggy_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sign(sig_flips_df$voom_lfc)) else 0
  agree_fixed_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sig_flips_df$wilcox_dir) else 0
  agree_buggy_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sig_flips_df$wilcox_dir) else 0

  # Receptor gene stats (direct tie to paper's primary biological focus!)
  rec_df <- df[df$is_receptor, ]
  rec_sig <- rec_df[rec_df$sig, ]
  rec_flips <- rec_df[rec_df$sign_flip & rec_df$sig, ]
  rec_rep_sig <- rec_df[rec_df$replaced & rec_df$sig, ]
  rec_rep_sig <- rec_rep_sig[order(-rec_rep_sig$abs_delta), ]

  cat(sprintf("n_genes_tested=%d n_replaced=%d n_sig=%d (receptors tested=%d, sig=%d)\n",
              n_genes_tested, n_replaced, sum(df$sig), nrow(rec_df), nrow(rec_sig)))
  cat(sprintf("n_total_flips=%d n_sig_flips=%d n_sig_delta_ge_1=%d max_abs_delta_sig=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("Receptors: n_sig_flips=%d, n_replaced_sig=%d\n", nrow(rec_flips), nrow(rec_rep_sig)))
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("Sig-flip agreement: fixed_vs_voom=%d/%d, buggy_vs_voom=%d/%d, fixed_vs_wilcox=%d/%d, buggy_vs_wilcox=%d/%d\n",
                agree_fixed_voom, nrow(sig_flips_df), agree_buggy_voom, nrow(sig_flips_df),
                agree_fixed_wilcox, nrow(sig_flips_df), agree_buggy_wilcox, nrow(sig_flips_df)))
    cat("Top sig flips:\n")
    print(head(sig_flips_df[, c("gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc","is_receptor")], 12))
  }
  if (nrow(rec_rep_sig) > 0) {
    cat("Replaced significant receptor genes:\n")
    print(head(rec_rep_sig[, c("gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 10))
  }

  list(
    label = label,
    cohort = cohort,
    metric = metric,
    low_cut = low_cut,
    high_cut = high_cut,
    cell_counts = list(Low = sum(meta$group == "Low"), High = sum(meta$group == "High")),
    n_genes_input = nrow(df),
    n_genes_tested = n_genes_tested,
    n_sig_genes = sum(df$sig),
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    voom_agreement_fixed_sig_flips = agree_fixed_voom,
    voom_agreement_buggy_sig_flips = agree_buggy_voom,
    wilcox_agreement_fixed_sig_flips = agree_fixed_wilcox,
    wilcox_agreement_buggy_sig_flips = agree_buggy_wilcox,
    receptors_expressed = nrow(rec_df),
    receptors_sig = nrow(rec_sig),
    receptors_sig_flips = nrow(rec_flips),
    receptors_replaced_sig = nrow(rec_rep_sig),
    top_sig_flips = head(sig_flips_df[, c("gene_id","gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc","is_receptor")], 20),
    receptor_sig_flips_table = rec_flips[, c("gene_id","gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")],
    receptor_replaced_sig_top = head(rec_rep_sig[, c("gene_id","gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 10)
  )
}

# Run the 4 exact published-breakpoint spotlight contrasts from Results text (Figs 2 & 3)
r_luad_tmb <- run_tcga_contrast("LUAD", "TMB", 23.57, 23.57)
r_luad_fga <- run_tcga_contrast("LUAD", "FGA", 0.318, 0.494)
r_coad_tmb <- run_tcga_contrast("COAD", "TMB", 5.9, 5.9)
r_coad_fga <- run_tcga_contrast("COAD", "FGA", 0.004, 0.465)

out <- list(
  pmcid = "PMC12407147",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  runs = list(
    TCGA_LUAD_TMB = r_luad_tmb,
    TCGA_LUAD_FGA = r_luad_fga,
    TCGA_COAD_TMB = r_coad_tmb,
    TCGA_COAD_FGA = r_coad_fga
  )
)
write_json(out, file.path(data_dir, "replay_PMC12407147_out.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC12407147_out.json\n")
