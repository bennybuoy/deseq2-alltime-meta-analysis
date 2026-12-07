#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10231792)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10231792
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-Replacement Split-Brain Replay: PMC10231792
# ==============================================================================
# Paper:      "Functional screening of lysosomal storage disorder genes identifies
#             modifiers of alpha-synuclein neurotoxicity" (PLOS Genetics 2023)
# PMCID:      PMC10231792
# DOI:        10.1371/journal.pgen.1010760
# Data:       PLOS Genetics Supporting Information (open access):
#             - S1_Dataset.txt (Proteome Discoverer TMT 16-plex protein table)
#             - S4_Table.xlsx  (Published DESeq2 results for 48 LSD proteins)
#             - S6_Table.xlsx  (16 TMT channel -> genotype mapping: 8 Ctrl, 8 Exp)
# Design:     ~ genotype  (Exp [elav>aSyn, n=8] vs Ctrl [elav-GAL4/+, n=8])
# Shrinkage:  DESeq2::lfcShrink(coef = "genotype_Exp_vs_Ctrl", type = "apeglm")
#             (Methods explicitly specify apeglm shrinkage; normal also audited)
# Validation: limma-voom & Wilcoxon rank-sum AUC on normalized counts
#             + exact cross-check against published S4_Table.xlsx
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10231792")

cat("=== Environment ===\n")
cat(sprintf("R: %s | DESeq2: %s | apeglm: %s | limma: %s\n",
            R.version.string, as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")), as.character(packageVersion("limma"))))

# 1. Load S1_Dataset.txt, S4_Table.xlsx, S6_Table.xlsx
s1 <- read.delim(file.path(data_dir, "S1_Dataset.txt"), check.names = FALSE, stringsAsFactors = FALSE)
s4 <- as.data.frame(read_excel(file.path(data_dir, "S4_Table.xlsx")))
s6 <- as.data.frame(read_excel(file.path(data_dir, "S6_Table.xlsx")))
s6$ch_clean <- gsub("_", "", s6$Channel)

# Extract normalized TMT abundance columns (matches S4_Table.xlsx baseMean to 0.01)
norm_cols <- grep("^Abundances \\(Normalized\\): F1:", names(s1), value = TRUE)
raw_cols  <- grep("^Abundance: F1:", names(s1), value = TRUE)
stopifnot(length(norm_cols) == 16, length(raw_cols) == 16)

build_matrix <- function(df, cols, prefix_regex) {
  mat <- as.matrix(df[, cols, drop = FALSE])
  storage.mode(mat) <- "numeric"
  keep <- rowSums(is.na(mat)) == 0 & !is.na(df$`Ensembl Gene ID`) & nzchar(trimws(df$`Ensembl Gene ID`))
  ids <- trimws(df$`Ensembl Gene ID`[keep])
  agg <- rowsum(mat[keep, , drop = FALSE], group = ids)
  ch <- sub(paste0("^", prefix_regex, " ([^,]+),.*"), "\\1", colnames(agg))
  m <- match(ch, s6$ch_clean)
  stopifnot(!any(is.na(m)))
  cd <- data.frame(
    channel = ch,
    genotype = factor(s6$Genotype[m], levels = c("Ctrl", "Exp")),
    row.names = colnames(agg)
  )
  # Gene symbol / description lookup
  sub_df <- df[keep, c("Ensembl Gene ID", "Accession", "Description"), drop = FALSE]
  sub_df$gene_id <- trimws(sub_df$`Ensembl Gene ID`)
  sub_df$symbol <- sub(".*GN=([^ ]+).*", "\\1", sub_df$Description)
  sub_df$symbol[!grepl("GN=", sub_df$Description)] <- NA_character_
  annot <- sub_df[!duplicated(sub_df$gene_id), c("gene_id", "Accession", "symbol", "Description")]
  rownames(annot) <- annot$gene_id
  list(counts = round(agg), coldata = cd, annot = annot)
}

run_audit <- function(counts_mat, coldata, annot, shrink_type = "apeglm", label = "primary_norm") {
  dds <- DESeqDataSetFromMatrix(countData = counts_mat, colData = coldata, design = ~ genotype)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- results(dds, name = "genotype_Exp_vs_Ctrl")
  res_bug  <- lfcShrink(dds, coef = "genotype_Exp_vs_Ctrl", type = shrink_type, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = "genotype_Exp_vs_Ctrl", type = shrink_type, quiet = TRUE)

  # Validation 1: limma-voom on same count matrix
  des <- model.matrix(~ genotype, data = coldata)
  v <- voom(counts_mat, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "genotypeExp", number = Inf, sort.by = "none")
  voom_lfc <- tt[rownames(dds), "logFC"]

  # Validation 2: Wilcoxon rank-sum AUC on DESeq2 normalized counts (Exp vs Ctrl)
  nc <- counts(dds, normalized = TRUE)
  idx_exp  <- which(coldata$genotype == "Exp")
  idx_ctrl <- which(coldata$genotype == "Ctrl")
  n1 <- length(idx_exp); n0 <- length(idx_ctrl)
  wilcox_auc <- vapply(seq_len(nrow(nc)), function(i) {
    x <- nc[i, idx_exp]; y <- nc[i, idx_ctrl]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
  names(wilcox_auc) <- rownames(nc)
  wilcox_dir <- ifelse(wilcox_auc > 0.5, 1, ifelse(wilcox_auc < 0.5, -1, 0))

  replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
  flips <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  sig05 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.05)
  sig10 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.10)
  sig05_flips <- flips & sig05
  sig10_flips <- flips & sig10

  # Published S4_Table.xlsx cross-check
  pub_check <- list()
  if (!is.null(s4) && "flybase_id" %in% names(s4)) {
    common <- intersect(s4$flybase_id, rownames(res_bug))
    m_s4 <- match(common, s4$flybase_id)
    pub_bm  <- as.numeric(s4$baseMean[m_s4])
    pub_lfc <- as.numeric(s4$log2FoldChange[m_s4])
    pub_p   <- as.numeric(s4$pvalue[m_s4])
    rep_bm  <- as.numeric(res_bug[common, "baseMean"])
    rep_lfc <- as.numeric(res_bug[common, "log2FoldChange"])
    rep_p   <- as.numeric(res_bug[common, "pvalue"])
    # Check both shrunk and unshrunk Wald LFC vs published S4_Table
    wald_lfc <- as.numeric(res_wald[common, "log2FoldChange"])
    pub_check <- list(
      n_matched = length(common),
      r_baseMean = cor(pub_bm, rep_bm, use = "complete.obs"),
      max_abs_diff_baseMean = max(abs(pub_bm - rep_bm), na.rm = TRUE),
      r_lfc_bug_shrunk = cor(pub_lfc, rep_lfc, use = "complete.obs"),
      max_abs_diff_lfc_bug_shrunk = max(abs(pub_lfc - rep_lfc), na.rm = TRUE),
      r_lfc_wald_unshrunk = cor(pub_lfc, wald_lfc, use = "complete.obs"),
      max_abs_diff_lfc_wald = max(abs(pub_lfc - wald_lfc), na.rm = TRUE),
      r_neglog10p = cor(-log10(pmax(pub_p, 1e-300)), -log10(pmax(rep_p, 1e-300)), use = "complete.obs"),
      n_replaced_in_s4 = sum(replaced[common])
    )
  }

  # Build top flips table (all sig05 flips + top shifted sig05 genes)
  extract_genes <- function(idx) {
    if (length(idx) == 0) return(list())
    ord <- idx[order(-delta[idx])]
    lapply(ord, function(i) {
      gid <- rownames(dds)[i]
      list(
        gene = gid,
        symbol = if (gid %in% rownames(annot)) annot[gid, "symbol"] else NA_character_,
        accession = if (gid %in% rownames(annot)) annot[gid, "Accession"] else NA_character_,
        baseMean = round(as.numeric(res_bug$baseMean[i]), 3),
        padj = signif(as.numeric(res_bug$padj[i]), 4),
        pvalue = signif(as.numeric(res_bug$pvalue[i]), 4),
        wald_lfc = round(as.numeric(res_wald$log2FoldChange[i]), 4),
        bug_lfc = round(as.numeric(res_bug$log2FoldChange[i]), 4),
        fix_lfc = round(as.numeric(res_fix$log2FoldChange[i]), 4),
        abs_delta = round(as.numeric(delta[i]), 4),
        voom_lfc = round(as.numeric(voom_lfc[i]), 4),
        wilcox_auc = round(as.numeric(wilcox_auc[i]), 4),
        voom_agrees_fix = sign(voom_lfc[i]) == sign(res_fix$log2FoldChange[i]),
        wilcox_agrees_fix = (wilcox_dir[i] != 0) && (wilcox_dir[i] == sign(res_fix$log2FoldChange[i])),
        raw_ctrl = as.numeric(counts_mat[i, idx_ctrl]),
        raw_exp  = as.numeric(counts_mat[i, idx_exp]),
        rep_ctrl = as.numeric(counts(dds, replaced = TRUE)[i, idx_ctrl]),
        rep_exp  = as.numeric(counts(dds, replaced = TRUE)[i, idx_exp])
      )
    })
  }

  sig_idx <- which(sig05_flips)
  tot_idx <- which(flips)
  shift_sig_idx <- which(sig05 & replaced)

  voom_sig_fixed <- sum(sign(voom_lfc[sig_idx]) == sign(res_fix$log2FoldChange[sig_idx]), na.rm = TRUE)
  voom_tot_fixed <- sum(sign(voom_lfc[tot_idx]) == sign(res_fix$log2FoldChange[tot_idx]), na.rm = TRUE)
  wilcox_sig_nz  <- sum(wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_sig_fixed <- sum(wilcox_dir[sig_idx] == sign(res_fix$log2FoldChange[sig_idx]) & wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_tot_nz  <- sum(wilcox_dir[tot_idx] != 0, na.rm = TRUE)
  wilcox_tot_fixed <- sum(wilcox_dir[tot_idx] == sign(res_fix$log2FoldChange[tot_idx]) & wilcox_dir[tot_idx] != 0, na.rm = TRUE)

  out <- list(
    label = label,
    shrink_type = shrink_type,
    n_samples = ncol(dds),
    group_counts = as.list(table(coldata$genotype)),
    n_genes_tested = nrow(dds),
    n_replaced = sum(replaced),
    n_total_flips = sum(flips),
    n_sig_flips_005 = sum(sig05_flips),
    n_sig_flips_010 = sum(sig10_flips),
    n_sig_delta_ge_1 = sum(sig05 & (delta >= 1.0)),
    max_abs_delta_all = round(max(delta[ok], na.rm = TRUE), 4),
    max_abs_delta_sig = if (any(sig05)) round(max(delta[sig05], na.rm = TRUE), 4) else 0,
    voom_sig_fixed = voom_sig_fixed,
    voom_sig_total = length(sig_idx),
    voom_all_flips_fixed = voom_tot_fixed,
    voom_all_flips_total = length(tot_idx),
    wilcox_sig_fixed = wilcox_sig_fixed,
    wilcox_sig_total = wilcox_sig_nz,
    wilcox_all_flips_fixed = wilcox_tot_fixed,
    wilcox_all_flips_total = wilcox_tot_nz,
    pub_s4_crosscheck = pub_check,
    sig05_flips_detail = extract_genes(sig_idx),
    top_shifted_sig05 = extract_genes(shift_sig_idx)
  )
  cat(sprintf("\n[%s | %s] nG=%d | replaced=%d | tot_flips=%d | sig05_flips=%d | sig10_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom_sig=%d/%d | wilcox_sig=%d/%d | voom_all=%d/%d | wilcox_all=%d/%d\n",
              label, shrink_type, out$n_genes_tested, out$n_replaced, out$n_total_flips,
              out$n_sig_flips_005, out$n_sig_flips_010, out$n_sig_delta_ge_1, out$max_abs_delta_sig,
              out$voom_sig_fixed, out$voom_sig_total, out$wilcox_sig_fixed, out$wilcox_sig_total,
              out$voom_all_flips_fixed, out$voom_all_flips_total, out$wilcox_all_flips_fixed, out$wilcox_all_flips_total))
  out
}

d_norm <- build_matrix(s1, norm_cols, "Abundances \\(Normalized\\): F1:")
d_raw  <- build_matrix(s1, raw_cols,  "Abundance: F1:")

res_norm_apeglm <- run_audit(d_norm$counts, d_norm$coldata, d_norm$annot, "apeglm", "primary_normalized_tmt")
res_norm_normal <- run_audit(d_norm$counts, d_norm$coldata, d_norm$annot, "normal", "primary_normalized_tmt")
res_raw_apeglm  <- run_audit(d_raw$counts,  d_raw$coldata,  d_raw$annot,  "apeglm", "sensitivity_raw_tmt")

summary_obj <- list(
  pmcid = "PMC10231792",
  doi = "10.1371/journal.pgen.1010760",
  versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  primary_apeglm = res_norm_apeglm,
  diagnostic_normal = res_norm_normal,
  sensitivity_raw_apeglm = res_raw_apeglm
)

cat("\nJSON_SUMMARY_START\n")
cat(toJSON(summary_obj, auto_unbox = TRUE, pretty = TRUE, digits = NA))
cat("\nJSON_SUMMARY_END\n")
