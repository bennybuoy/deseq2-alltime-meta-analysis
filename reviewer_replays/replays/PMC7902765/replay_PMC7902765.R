#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7902765)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7902765
# ---------------------------------------------------------------------------
# Standalone replay script for PMC7902765 (Frontiers in Oncology 2021, DOI: 10.3389/fonc.2020.614487)
# Title: Distinguishable Prognostic miRNA Signatures of Head and Neck Squamous Cell Cancer With or Without HPV Infection
# Accession: GDC open-access TCGA-HNSC miRNA Expression Quantification (569 files -> Primary Tumor + Solid Tissue Normal)
#            + cBioPortal TCGA-HNSC clinical HPV status (hnsc_tcga_pan_can_atlas_2018 SUBTYPE + hnsc_tcga HPV_STATUS_ISH/P16)
# Exact PMC7902765 Methods:
#   - Filter: exclude miRNAs with row mean read <= 1 (keep rowMeans(counts) > 1)
#   - DESeq2 Wald test (~ group) + lfcShrink(..., type = "apeglm")
#   - Paper DEG cutoffs: |log2FC| > 1 & padj < 0.05
#   - Contrasts: HPV+ vs Normal, HPV- vs Normal, HPV+ vs HPV-, plus All Primary Tumor vs Normal
# Usage: Rscript replay_PMC7902765.R [data_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7902765")
}

cat(sprintf("PMC7902765 replay | DESeq2 %s | apeglm %s | limma %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"), packageVersion("limma")))

cts_df <- read.delim(gzfile(file.path(data_dir, "tcga_hnsc_mirna_counts.tsv.gz")),
                     check.names = FALSE, stringsAsFactors = FALSE)
cts_all <- as.matrix(cts_df[, -1, drop = FALSE])
rownames(cts_all) <- as.character(cts_df[[1]])
storage.mode(cts_all) <- "integer"

meta <- read.delim(file.path(data_dir, "tcga_hnsc_mirna_meta.tsv"),
                   stringsAsFactors = FALSE)
rownames(meta) <- meta$file_id
meta <- meta[colnames(cts_all), , drop = FALSE]

# Keep Primary Tumor & Solid Tissue Normal; deduplicate by patient_id within sample_type (first file)
meta <- meta[meta$sample_type %in% c("Primary Tumor", "Solid Tissue Normal"), , drop = FALSE]
dedup_key <- paste(meta$patient_id, meta$sample_type, sep = "__")
meta <- meta[!duplicated(dedup_key), , drop = FALSE]
cts_all <- cts_all[, meta$file_id, drop = FALSE]

# Resolve HPV status: PanCanAtlas SUBTYPE (HNSC_HPV+ / HNSC_HPV-), supplemented by ISH/P16
is_pos <- (meta$hpv_pancan == "HNSC_HPV+") |
          (meta$hpv_pancan == "NA" & (meta$hpv_ish == "Positive" | meta$hpv_p16 == "Positive"))
is_neg <- (meta$hpv_pancan == "HNSC_HPV-") |
          (meta$hpv_pancan == "NA" & !is_pos & (meta$hpv_ish == "Negative" | meta$hpv_p16 == "Negative"))

meta$group <- ifelse(
  meta$sample_type == "Solid Tissue Normal", "Normal",
  ifelse(is_pos, "HPV_pos", ifelse(is_neg, "HPV_neg", "HPV_unk"))
)
cat("TCGA-HNSC miRNA cohort breakdown:\n")
print(table(meta$group))

run_contrast <- function(sub_meta, grp_col, ref_lvl, case_lvl, label) {
  sub_cts <- cts_all[, sub_meta$file_id, drop = FALSE]
  # Exact paper filter: rowMeans > 1
  keep <- rowMeans(sub_cts) > 1
  sub_cts <- sub_cts[keep, , drop = FALSE]
  sub_meta$grp <- factor(sub_meta[[grp_col]], levels = c(ref_lvl, case_lvl))
  rownames(sub_meta) <- sub_meta$file_id

  cat(sprintf("\n--- %s (%s=%d vs %s=%d) | miRNAs (rowMean>1)=%d ---\n",
              label, case_lvl, sum(sub_meta$grp == case_lvl), ref_lvl, sum(sub_meta$grp == ref_lvl), nrow(sub_cts)))

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = sub_meta, design = ~ grp)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- paste0("grp_", case_lvl, "_vs_", ref_lvl)
  stopifnot(coef_name %in% resultsNames(dds))

  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, res = res_mle, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_mle, type = "apeglm", quiet = TRUE)

  rep_flag <- if (!is.null(mcols(dds)$replace)) mcols(dds)$replace else rep(FALSE, nrow(dds))
  rep_flag[is.na(rep_flag)] <- FALSE

  # limma-voom
  dge <- calcNormFactors(DGEList(counts = sub_cts))
  dm <- model.matrix(~ grp, data = sub_meta)
  v <- voom(dge, dm, plot = FALSE)
  tt_v <- topTable(eBayes(lmFit(v, dm)), coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- tt_v[rownames(dds), "logFC"]

  # Wilcoxon AUC on DESeq2 normalized counts
  nc <- counts(dds, normalized = TRUE)
  i1 <- which(sub_meta$grp == case_lvl)
  i0 <- which(sub_meta$grp == ref_lvl)
  calc_auc <- function(x) {
    r <- rank(x)
    (sum(r[i1]) - length(i1) * (length(i1) + 1) / 2) / (length(i1) * length(i0))
  }

  b <- res_bug$log2FoldChange
  f <- res_fix$log2FoldChange
  m <- res_mle$log2FoldChange
  p <- res_mle$padj
  d <- f - b

  valid <- !is.na(b) & !is.na(f)
  sig <- valid & !is.na(p) & (p < 0.05)
  tot_flips <- which(valid & (sign(b) != sign(f)) & (b != 0) & (f != 0))
  sig_flips <- which(sig & (sign(b) != sign(f)) & (b != 0) & (f != 0))
  sig_d1 <- which(sig & abs(d) >= 1.0)

  # Paper exact DEG cutoff: |log2FC| > 1 & padj < 0.05
  deg_bug <- sig & abs(b) > 1.0
  deg_fix <- sig & abs(f) > 1.0
  deg_disc <- sum(deg_bug != deg_fix)

  sf_df <- if (length(sig_flips) > 0) {
    ord <- sig_flips[order(-abs(d[sig_flips]))]
    aucs <- vapply(ord, function(i) calc_auc(nc[i, ]), numeric(1))
    data.frame(
      miRNA = rownames(dds)[ord],
      baseMean = round(res_mle$baseMean[ord], 2),
      padj = signif(p[ord], 4),
      mle_lfc = round(m[ord], 4),
      buggy_lfc = round(b[ord], 4),
      fixed_lfc = round(f[ord], 4),
      delta = round(d[ord], 4),
      voom_lfc = round(voom_lfc[ord], 4),
      voom_agrees_fixed = sign(voom_lfc[ord]) == sign(f[ord]),
      wilcox_auc = round(aucs, 4),
      wilcox_agrees_fixed = ((aucs > 0.5) & (f[ord] > 0)) | ((aucs < 0.5) & (f[ord] < 0)),
      stringsAsFactors = FALSE
    )
  } else data.frame()

  v_ag <- if (nrow(sf_df) > 0) sum(sf_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  w_ag <- if (nrow(sf_df) > 0) sum(sf_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L
  max_ds <- if (any(sig)) max(abs(d[sig]), na.rm = TRUE) else 0
  max_da <- if (any(valid)) max(abs(d[valid]), na.rm = TRUE) else 0

  cat(sprintf("  tested=%d | repl=%d | sig05=%d | tot_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | deg1_disc=%d | voom=%d/%d | auc=%d/%d\n",
              sum(valid), sum(rep_flag), sum(sig), length(tot_flips), length(sig_flips),
              length(sig_d1), max_ds, deg_disc, v_ag, nrow(sf_df), w_ag, nrow(sf_df)))
  if (nrow(sf_df) > 0) print(head(sf_df, 20))

  # Also inspect the 6 HPV+ signature miRNAs and HPV- signature miRNAs from XML
  sig_hpv_pos <- c("hsa-mir-378a", "hsa-mir-16-1", "hsa-mir-493", "hsa-mir-380", "hsa-mir-376c", "hsa-mir-338")
  hit_sig <- intersect(sig_hpv_pos, rownames(dds))
  sig_check <- if (length(hit_sig) > 0) {
    idx <- match(hit_sig, rownames(dds))
    data.frame(
      miRNA = hit_sig, padj = signif(p[idx], 4),
      buggy_lfc = round(b[idx], 4), fixed_lfc = round(f[idx], 4),
      delta = round(d[idx], 4), replaced = rep_flag[idx],
      stringsAsFactors = FALSE
    )
  } else data.frame()

  list(
    label = label,
    n_case = length(i1),
    n_ctrl = length(i0),
    n_genes_tested = sum(valid),
    n_sig05 = sum(sig),
    n_replaced = sum(rep_flag),
    n_total_flips = length(tot_flips),
    n_sig_flips = length(sig_flips),
    n_sig_delta_ge_1 = length(sig_d1),
    max_abs_delta_sig = round(max_ds, 4),
    max_abs_delta_all = round(max_da, 4),
    n_deg1_buggy = sum(deg_bug),
    n_deg1_fixed = sum(deg_fix),
    n_deg1_discordant = deg_disc,
    voom_fixed = v_ag,
    voom_total = nrow(sf_df),
    wilcox_fixed = w_ag,
    wilcox_total = nrow(sf_df),
    sig_flips = head(sf_df, 50),
    signature_mirna_check = sig_check
  )
}

contrasts <- list()
# 1. HPV+ vs Normal
contrasts[["HPV_pos_vs_Normal"]] <- run_contrast(meta[meta$group %in% c("Normal", "HPV_pos"), ], "group", "Normal", "HPV_pos", "HPV_pos_vs_Normal")
# 2. HPV- vs Normal
contrasts[["HPV_neg_vs_Normal"]] <- run_contrast(meta[meta$group %in% c("Normal", "HPV_neg"), ], "group", "Normal", "HPV_neg", "HPV_neg_vs_Normal")
# 3. HPV+ vs HPV-
contrasts[["HPV_pos_vs_HPV_neg"]] <- run_contrast(meta[meta$group %in% c("HPV_neg", "HPV_pos"), ], "group", "HPV_neg", "HPV_pos", "HPV_pos_vs_HPV_neg")
# 4. All Primary Tumor vs Normal (full 515+ vs 44 cohort)
meta$tumor_bin <- ifelse(meta$sample_type == "Solid Tissue Normal", "Normal", "Tumor")
contrasts[["All_Tumor_vs_Normal"]] <- run_contrast(meta, "tumor_bin", "Normal", "Tumor", "All_Tumor_vs_Normal")

out <- list(
  pmcid = "PMC7902765",
  cohort = "GDC open-access TCGA-HNSC miRNA-seq (Primary Tumor + Solid Tissue Normal)",
  design = "~ group (rowMeans > 1)",
  shrinkage = "apeglm",
  contrasts = contrasts
)
out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_path, "\n")
