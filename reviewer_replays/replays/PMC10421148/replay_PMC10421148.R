#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10421148)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10421148
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC10421148
# Citation : Liu R, Yang G, Sheng L, Wan YJY, Nutrients (2023) 15(15):3406
# DOI      : 10.3390/nu15153406
# Title    : Uncovering the Gut-Liver Axis Biomarkers for Predicting Metabolic
#            Burden in Mice
# Accession: GEO GSE216375
#            Files: GSE216375_Liver_RNA_seq_raw_count.txt.gz (48 male mouse
#            livers: 2 genotypes [WT, FXR KO] x 2 diets [CD, WD] x 3 ages
#            [5m, 10m, 15m] x n=4) + GSE216375_series_matrix.txt.gz
# Design   : Pooled binary feature-selection contrasts per Sec. 2.7:
#              1) ~ age  (15m vs 5m, n=16 vs 16 all genotypes; also WT 8 vs 8)
#              2) ~ diet (WD vs CD, n=24 vs 24 all genotypes; also WT 12 vs 12)
#              3) ~ geno (FXR_KO vs WT, n=24 vs 24 across all diets & ages)
# Shrinkage: DESeq2 lfcShrink() (Methods cites DESeq2 v1.18 in R 4.0.3 without
#            naming type; both apeglm [R 4.0.3/DESeq2 1.30 default] and normal
#            [DESeq2 1.18 default] are evaluated)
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

data_dir <- Sys.getenv("PMC10421148_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10421148"))
out_json <- Sys.getenv("PMC10421148_OUT_JSON",
                       unset = file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10421148", "replay_PMC10421148_out.json"))
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

# Parse GEO series_matrix metadata
lines <- readLines(gzfile(file.path(data_dir, "GSE216375_series_matrix.txt.gz")))
titles <- gsub('^"|"$', "", strsplit(lines[startsWith(lines, "!Sample_title")][1], "\t")[[1]][-1])
chars <- lines[startsWith(lines, "!Sample_characteristics_ch1")]
geno <- gsub("[^A-Za-z0-9]", "_", sub("^genotype: ", "", gsub('^"|"$', "", strsplit(chars[4], "\t")[[1]][-1])))
diet <- gsub("[^A-Za-z0-9]", "_", sub("^treatment: ", "", gsub('^"|"$', "", strsplit(chars[5], "\t")[[1]][-1])))
age  <- gsub("[^A-Za-z0-9]", "_", sub("^timepoint: ", "", gsub('^"|"$', "", strsplit(chars[6], "\t")[[1]][-1])))
meta <- data.frame(sample = titles, geno = geno, diet = diet, age = age,
                   stringsAsFactors = FALSE, row.names = titles)

# Load Salmon-quantified raw counts (rounded to integer per DESeq2 / tximport)
df <- read.delim(file.path(data_dir, "GSE216375_Liver_RNA_seq_raw_count.txt.gz"),
                 check.names = FALSE, row.names = 1, stringsAsFactors = FALSE)
gene_sym <- setNames(as.character(df$gene_name), rownames(df))
cnt <- round(as.matrix(df[, setdiff(colnames(df), "gene_name")]))
storage.mode(cnt) <- "integer"
stopifnot(all(rownames(meta) %in% colnames(cnt)))
cnt <- cnt[, rownames(meta)]

calc_wilcox_auc <- function(x_num, x_den) {
  n1 <- length(x_num); n0 <- length(x_den)
  r <- rank(c(x_num, x_den))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_contrast <- function(sub_idx, col, ref, lvl, label, pub_genes = character(0)) {
  m <- meta[sub_idx, , drop = FALSE]
  cmat <- cnt[, sub_idx, drop = FALSE]
  cmat <- cmat[rowSums(cmat) > 0, , drop = FALSE]
  m[[col]] <- relevel(factor(m[[col]]), ref = ref)

  dds <- DESeqDataSetFromMatrix(countData = cmat, colData = m,
                                design = as.formula(paste("~", col)))
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2]
  res <- results(dds, name = coef_name)
  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  dds_rep <- dds
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  # Orthogonal comparator 1: limma-voom
  des_mat <- model.matrix(as.formula(paste("~", col)), data = m)
  v <- voom(cmat, design = des_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, des_mat))
  voom_lfc <- fit$coefficients[, 2]

  # Orthogonal comparator 2: Wilcoxon AUC on DESeq2 normalized counts
  norm_cts <- counts(dds, normalized = TRUE)
  idx_num <- which(m[[col]] == lvl)
  idx_den <- which(m[[col]] == ref)

  out_sh <- list()
  for (sh in c("apeglm", "normal")) {
    b <- lfcShrink(dds, coef = coef_name, type = sh, quiet = TRUE)
    f <- lfcShrink(dds_rep, coef = coef_name, type = sh, quiet = TRUE)

    sig <- !is.na(b$padj) & b$padj < 0.05
    flips_all <- which(!is.na(b$log2FoldChange) & !is.na(f$log2FoldChange) &
                         sign(b$log2FoldChange) != sign(f$log2FoldChange) &
                         b$log2FoldChange != 0 & f$log2FoldChange != 0)
    flips_sig <- intersect(flips_all, which(sig))
    delta_all <- abs(b$log2FoldChange - f$log2FoldChange)
    d1_sig <- sum(sig & delta_all >= 1, na.rm = TRUE)
    maxd_sig <- if (any(sig)) max(delta_all[sig], na.rm = TRUE) else 0
    maxd_all <- max(delta_all, na.rm = TRUE)
    deg_fc2_bug <- sum(sig & abs(b$log2FoldChange) >= 1, na.rm = TRUE)
    deg_fc2_fix <- sum(sig & abs(f$log2FoldChange) >= 1, na.rm = TRUE)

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
          gene = gid,
          symbol = unname(gene_sym[gid]),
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

    # Check published biomarker genes
    pub_check <- list()
    for (pg in pub_genes) {
      w <- which(gene_sym == pg)
      if (length(w) > 0 && names(gene_sym)[w[1]] %in% rownames(b)) {
        gid <- names(gene_sym)[w[1]]
        pub_check[[pg]] <- list(
          ensembl = gid,
          padj = signif(b[gid, "padj"], 4),
          unshrunk_lfc = round(res[gid, "log2FoldChange"], 4),
          buggy_lfc = round(b[gid, "log2FoldChange"], 4),
          fixed_lfc = round(f[gid, "log2FoldChange"], 4),
          replaced = isTRUE(mcols(dds)[gid, "replace"])
        )
      }
    }

    cat(sprintf("[%s | %s] n=%d (%dv%d) tested=%d rep=%d deg_fc2(bug=%d,fix=%d) flips_all=%d sig05=%d d>=1_sig=%d max|d|_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
                label, sh, ncol(cmat), length(idx_num), length(idx_den),
                sum(!is.na(res$padj)), n_rep, deg_fc2_bug, deg_fc2_fix,
                length(flips_all), length(flips_sig), d1_sig, maxd_sig,
                voom_agree, length(flips_sig), wilcox_agree, length(flips_sig)))
    for (fr in flip_rows) {
      cat(sprintf("   SIG_FLIP %s (%s): unshr=%.4f bug=%.4f fix=%.4f |d|=%.4f padj=%.3g voom=%.4f auc=%.4f\n",
                  fr$gene, fr$symbol, fr$unshrunk_lfc, fr$buggy_lfc, fr$fixed_lfc,
                  fr$abs_delta, fr$padj, fr$voom_lfc, fr$wilcox_auc))
    }

    out_sh[[sh]] <- list(
      contrast = label,
      coef = coef_name,
      shrinkage_type = sh,
      n_samples = ncol(cmat),
      n_numerator = length(idx_num),
      n_denominator = length(idx_den),
      n_genes_tested = sum(!is.na(res$padj)),
      n_padj_lt_05 = sum(sig),
      n_deg_fc2_buggy = deg_fc2_bug,
      n_deg_fc2_fixed = deg_fc2_fix,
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
      published_biomarker_check = pub_check
    )
  }
  out_sh
}

results <- list(
  pmcid = "PMC10421148",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  Age_15m_vs_5m_all32 = run_contrast(
    meta$age %in% c("5m", "15m"), "age", "5m", "15m", "Age_15m_vs_5m_all32",
    pub_genes = c("Zbtb16", "Rps27rt", "Cyp46a1", "Mfsd2a", "A4gnt", "Pclo", "Hsf2bp", "Kcnj16")
  ),
  Age_15m_vs_5m_WT16 = run_contrast(
    meta$age %in% c("5m", "15m") & meta$geno == "Wild_type", "age", "5m", "15m", "Age_15m_vs_5m_WT16",
    pub_genes = c("Zbtb16", "Rps27rt", "Cyp46a1")
  ),
  Diet_WD_vs_CD_all48 = run_contrast(
    rep(TRUE, nrow(meta)), "diet", "Control_diet", "Western_diet", "Diet_WD_vs_CD_all48",
    pub_genes = c("Cyp39a1", "Gramd1b", "Pde5a", "Csad", "Slc39a4", "Hamp2", "Loxl4", "Rec8", "Adam11")
  ),
  Diet_WD_vs_CD_WT24 = run_contrast(
    meta$geno == "Wild_type", "diet", "Control_diet", "Western_diet", "Diet_WD_vs_CD_WT24",
    pub_genes = c("Cyp39a1", "Gramd1b", "Pde5a", "Csad")
  ),
  FXR_KO_vs_WT_all48 = run_contrast(
    rep(TRUE, nrow(meta)), "geno", "Wild_type", "FXR_KO", "FXR_KO_vs_WT_all48",
    pub_genes = c("Acmsd", "Tdg", "Nr1h4")
  )
)

write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
