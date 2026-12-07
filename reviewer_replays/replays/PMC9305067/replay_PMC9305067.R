#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9305067)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9305067
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9305067
# Citation : Wang T et al., Frontiers in Genetics (2022) 13:919188
# DOI      : 10.3389/fgene.2022.919188
# Title    : The Classification and Prediction of Ferroptosis-Related Genes in
#            ALS: A Pilot Study
# Accession: GEO GSE153960 (NYGC ALS Consortium)
#            Files: GSE153960_counts.txt.gz +
#                   GSE153960-GPL24676_series_matrix.txt.gz
#            Primary dataset (GPL24676): 522 ALS Spectrum MND vs 190
#            Non-Neurological Control (N = 712; published 521 vs 190 = 711;
#            GPL16791 secondary external validation is 442 ALS vs 90 Ctrl = 532)
# Design   : ~ group (ALS vs Non-Neurological Control; max_cell_n = 522 >= 7)
# Shrinkage: DESeq2 v1.32.0 lfcShrink() (default type = "apeglm" since DESeq2
#            v1.28.0; type = "normal" also evaluated as sensitivity)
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

data_dir <- Sys.getenv("PMC9305067_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9305067"))
gene_info_path <- Sys.getenv("HUMAN_GENE_INFO",
                             unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9305067", "Homo_sapiens.gene_info.gz"))
out_json <- Sys.getenv("PMC9305067_OUT_JSON",
                       unset = file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9305067", "replay_PMC9305067_out.json"))
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

# Build Ensembl -> Symbol lookup from NCBI Homo_sapiens.gene_info.gz if present
ens2sym <- character(0)
if (file.exists(gene_info_path)) {
  gi <- read.delim(gene_info_path, check.names = FALSE, stringsAsFactors = FALSE,
                   quote = "", comment.char = "")
  m_ens <- regmatches(gi$dbXrefs, regexpr("Ensembl:ENSG[0-9]+", gi$dbXrefs))
  has_e <- grepl("Ensembl:ENSG[0-9]+", gi$dbXrefs)
  ens_ids <- sub("^Ensembl:", "", m_ens)
  ens2sym <- setNames(gi$Symbol[has_e], ens_ids)
  ens2sym <- ens2sym[!duplicated(names(ens2sym))]
}

# Parse GPL24676 primary cohort metadata
lines <- readLines(gzfile(file.path(data_dir, "GSE153960-GPL24676_series_matrix.txt.gz")))
chars <- lines[startsWith(lines, "!Sample_characteristics_ch1")]
grp <- alt <- tissue <- NULL
for (cl in chars) {
  v <- gsub('^"|"$', "", strsplit(cl, "\t")[[1]][-1])
  if (startsWith(v[1], "group:")) grp <- sub("^group: ", "", v)
  if (startsWith(v[1], "sample id alt:")) alt <- sub("^sample id alt: ", "", v)
  if (startsWith(v[1], "tissue:")) tissue <- sub("^tissue: ", "", v)
}
stopifnot(!is.null(grp), !is.null(alt))

# Load GSE153960_counts.txt.gz (1660 header cols + leading R row index col)
if (requireNamespace("data.table", quietly = TRUE)) {
  dt <- data.table::fread(file.path(data_dir, "GSE153960_counts.txt.gz"),
                          data.table = FALSE, showProgress = FALSE)
  if ("EnsemblID" %in% colnames(dt)) {
    ens <- dt$EnsemblID
    cnt_df <- dt[, setdiff(colnames(dt), c("V1", "EnsemblID")), drop = FALSE]
  } else {
    ens <- dt[[2]]
    cnt_df <- dt[, -(1:2), drop = FALSE]
  }
} else {
  dt <- read.table(file.path(data_dir, "GSE153960_counts.txt.gz"),
                   header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  ens <- dt$EnsemblID
  cnt_df <- dt[, -1, drop = FALSE]
}

keep_m <- grp %in% c("ALS Spectrum MND", "Non-Neurological Control") & alt %in% colnames(cnt_df)
meta <- data.frame(
  sample = alt[keep_m],
  group = factor(ifelse(grp[keep_m] == "ALS Spectrum MND", "ALS", "Control"),
                 levels = c("Control", "ALS")),
  tissue = tissue[keep_m],
  row.names = alt[keep_m],
  stringsAsFactors = FALSE
)
print(table(meta$group))

cnt <- as.matrix(cnt_df[, rownames(meta)])
rownames(cnt) <- sub("\\.[0-9]+$", "", ens)
storage.mode(cnt) <- "integer"
rm(dt, cnt_df); gc(verbose = FALSE)

# Standard expression filter (rowSums >= 10 across 712 samples)
cnt_f <- cnt[rowSums(cnt) >= 10, , drop = FALSE]
cat(sprintf("Filtered matrix (rowSums >= 10): %d genes x %d samples\n", nrow(cnt_f), ncol(cnt_f)))

dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)

coef_name <- "group_ALS_vs_Control"
res <- results(dds, name = coef_name)
has_rep <- "replaceCounts" %in% assayNames(dds)
n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
cat(sprintf("has_replaceCounts=%s, n_replaced=%d\n", has_rep, n_rep))

dds_rep <- dds
if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

# Orthogonal comparator 1: limma-voom
des_mat <- model.matrix(~ group, data = meta)
v <- voom(cnt_f, design = des_mat, plot = FALSE)
fit <- eBayes(lmFit(v, des_mat))
voom_lfc <- fit$coefficients[, "groupALS"]

# Orthogonal comparator 2: Wilcoxon AUC on DESeq2 normalized counts
norm_cts <- counts(dds, normalized = TRUE)
idx_num <- which(meta$group == "ALS")
idx_den <- which(meta$group == "Control")

calc_wilcox_auc <- function(x_num, x_den) {
  n1 <- length(x_num); n0 <- length(x_den)
  r <- rank(c(x_num, x_den))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 21 published autopsy Ferroptosis-Related Genes (FRGs) from Abstract / Results
pub_frgs <- c("NR4A1", "CYBB", "DRD4", "SETD1B", "LAMP2", "ACSL4", "MYB",
              "PROM2", "CHMP5", "ULK1", "AKR1C2", "TGFBR1", "TMBIM4", "MLLT1",
              "PSAT1", "HIF1A", "LINC00336", "AMN", "SLC38A1", "CISD1", "GABARAPL2")

eval_shrink <- function(sh) {
  b <- lfcShrink(dds, coef = coef_name, type = sh, quiet = TRUE)
  f <- lfcShrink(dds_rep, coef = coef_name, type = sh, quiet = TRUE)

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
    for (k in seq_along(ord)) {
      g <- ord[k]; gid <- rownames(b)[g]
      sym <- if (gid %in% names(ens2sym)) unname(ens2sym[gid]) else NA_character_
      vlfc <- unname(voom_lfc[gid])
      auc <- calc_wilcox_auc(norm_cts[gid, idx_num], norm_cts[gid, idx_den])
      fix_s <- sign(f$log2FoldChange[g])
      v_ok <- !is.na(vlfc) && sign(vlfc) == fix_s
      w_ok <- !is.na(auc) && ((fix_s > 0 && auc > 0.5) || (fix_s < 0 && auc < 0.5))
      if (v_ok) voom_agree <- voom_agree + 1L
      if (w_ok) wilcox_agree <- wilcox_agree + 1L
      if (k <= 25) {
        flip_rows[[length(flip_rows) + 1L]] <- list(
          gene = gid,
          symbol = sym,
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
  }

  # Published 21 FRG check (paper cutoff: padj < 0.05 & |LFC| > 0.5)
  frg_check <- list()
  frg_sig_n <- 0L; frg_lfc05_n <- 0L
  for (fg in pub_frgs) {
    w <- which(ens2sym == fg)
    if (length(w) > 0 && names(ens2sym)[w[1]] %in% rownames(b)) {
      gid <- names(ens2sym)[w[1]]
      is_s <- !is.na(b[gid, "padj"]) && b[gid, "padj"] < 0.05
      is_cut <- is_s && abs(b[gid, "log2FoldChange"]) > 0.5
      if (is_s) frg_sig_n <- frg_sig_n + 1L
      if (is_cut) frg_lfc05_n <- frg_lfc05_n + 1L
      frg_check[[fg]] <- list(
        ensembl = gid,
        padj = signif(b[gid, "padj"], 6),
        unshrunk_lfc = signif(res[gid, "log2FoldChange"], 6),
        buggy_lfc = signif(b[gid, "log2FoldChange"], 6),
        fixed_lfc = signif(f[gid, "log2FoldChange"], 6),
        replaced = isTRUE(mcols(dds)[gid, "replace"])
      )
    }
  }

  cat(sprintf("[%s] tested=%d rep=%d padj<.05=%d | flips_all=%d sig05=%d d>=1_sig=%d max|d|_sig=%.4f | voom=%d/%d wilcox=%d/%d | pub21_FRGs_padj05=%d lfc05=%d\n",
              sh, sum(!is.na(res$padj)), n_rep, sum(sig05),
              length(flips_all), length(flips_sig), d1_sig, maxd_sig,
              voom_agree, length(flips_sig), wilcox_agree, length(flips_sig),
              frg_sig_n, frg_lfc05_n))
  for (fr in head(flip_rows, 15)) {
    cat(sprintf("   SIG_FLIP %s (%s): baseMean=%.1f unshr=%.4f bug=%.4f fix=%.4f |d|=%.4f padj=%.3g voom=%.4f auc=%.4f\n",
                fr$gene, ifelse(is.na(fr$symbol), "NA", fr$symbol), fr$baseMean,
                fr$unshrunk_lfc, fr$buggy_lfc, fr$fixed_lfc, fr$abs_delta,
                fr$padj, fr$voom_lfc, fr$wilcox_auc))
  }

  list(
    shrinkage_type = sh,
    n_samples = ncol(cnt_f),
    n_als = length(idx_num),
    n_control = length(idx_den),
    n_genes_tested = sum(!is.na(res$padj)),
    n_padj_lt_05 = sum(sig05),
    n_deg_lfc05_buggy = sum(sig05 & abs(b$log2FoldChange) > 0.5, na.rm = TRUE),
    n_deg_lfc05_fixed = sum(sig05 & abs(f$log2FoldChange) > 0.5, na.rm = TRUE),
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
    pub21_frgs_padj05 = frg_sig_n,
    pub21_frgs_padj05_lfc05 = frg_lfc05_n,
    top_sig_flips = flip_rows,
    published_frg_check = frg_check
  )
}

results <- list(
  pmcid = "PMC9305067",
  cohort = "GSE153960_GPL24676_ALS_vs_NonNeuroControl",
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  apeglm = eval_shrink("apeglm"),
  normal = eval_shrink("normal")
)

write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
