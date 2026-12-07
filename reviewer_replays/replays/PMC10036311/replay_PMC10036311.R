#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10036311)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10036311
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "normal") Cook's-replacement split-brain replay
# Paper: PMC10036311 (Cytokine, 2023-03-24, doi:10.1016/j.cyto.2023.156187)
# Title: Identification of key differentially expressed genes in SARS-CoV-2 using RNA-seq analysis with a systems biology approach
# Dataset: GEO GSE184610 (GSE184610_RAW.tar: 342 oronasopharyngeal swab raw integer count files)
# Design: ~ group (forensic check of BOTH:
#         (A) disease_state from GEO metadata: 159 SARS-CoV-2 positive vs 183 Control
#         (B) title_prefix / submission batch: 204 Covid_* [B.1] vs 138 P_*/92860 [B.1.617],
#             matching the paper's exact reported 204 vs 138 counts, cross-checked vs Table 1 & Table 2!)
# Shrinkage: lfcShrink(dds, coef = ..., type = "normal") — exact published shrinkage estimator!
# R environment: DESeq2 1.46.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv(
  "DESEQ2_DATA_DIR",
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10036311")
)
tar_path <- file.path(data_dir, "GSE184610_RAW.tar")
sm_path <- file.path(data_dir, "GSE184610_series_matrix.txt.gz")
out_json <- file.path(data_dir, "replay_result.json")

# Parse GEO series_matrix metadata (342 GSMs)
sm_lines <- readLines(gzfile(sm_path))
parse_sm <- function(prefix, grep_pat = NULL) {
  idx <- which(startsWith(sm_lines, prefix))
  if (!is.null(grep_pat)) idx <- idx[grepl(grep_pat, sm_lines[idx])]
  gsub('^"|"$', "", strsplit(sm_lines[idx[1]], "\t", fixed = TRUE)[[1]][-1])
}
gsms <- parse_sm("!Sample_geo_accession")
titles <- parse_sm("!Sample_title")
dstates <- sub("^disease state:\\s*", "", parse_sm("!Sample_characteristics_ch1", "disease state:"))
sub_dates <- parse_sm("!Sample_submission_date")

meta <- data.frame(
  gsm = gsms,
  title = titles,
  disease_state = ifelse(dstates == "SARS-CoV-2 positive", "SARS_CoV2", "Control"),
  title_batch = ifelse(grepl("^Covid_", titles), "Covid_204", "Other_138"),
  sub_date = sub_dates,
  stringsAsFactors = FALSE,
  row.names = gsms
)

# Extract tar into temporary dir so disk stays clean
tmp_ext <- tempfile("gse184610_")
dir.create(tmp_ext, recursive = TRUE)
on.exit(unlink(tmp_ext, recursive = TRUE), add = TRUE)
untar(tar_path, exdir = tmp_ext)

files <- sort(list.files(tmp_ext, pattern = "_unique_counts\\.txt\\.gz$", full.names = TRUE))
stopifnot(length(files) == 342L)
file_gsms <- sub("_.*$", "", basename(files))
names(files) <- file_gsms
files <- files[meta$gsm]
stopifnot(all(!is.na(files)))

# Read 342 raw integer count files into matrix
first_df <- read.delim(gzfile(files[1]), header = FALSE, stringsAsFactors = FALSE)
genes <- as.character(first_df[[1]])
cnt_mat <- matrix(0L, nrow = length(genes), ncol = length(files), dimnames = list(genes, names(files)))
cnt_mat[, 1] <- as.integer(first_df[[2]])
for (i in 2:length(files)) {
  d <- read.delim(gzfile(files[i]), header = FALSE, stringsAsFactors = FALSE)
  if (!identical(d[[1]], genes)) {
    cnt_mat[, i] <- as.integer(d[[2]][match(genes, d[[1]])])
  } else {
    cnt_mat[, i] <- as.integer(d[[2]])
  }
}
# Drop HTSeq summary lines (e.g. __no_feature) if present
keep_ens <- !grepl("^__", rownames(cnt_mat))
cnt_mat <- cnt_mat[keep_ens, , drop = FALSE]
cat(sprintf("Loaded GSE184610: %d genes x %d samples\n", nrow(cnt_mat), ncol(cnt_mat)))
print(table(meta$disease_state, meta$title_batch))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# Table 1 & Table 2 published benchmark Ensembl IDs
pub_markers <- c(
  RHO = "ENSG00000163914",
  CCL3 = "ENSG00000277632",
  RSAD2 = "ENSG00000134321",
  IFIT3 = "ENSG00000119917",
  IFITM1 = "ENSG00000185885",
  ISG15 = "ENSG00000187608",
  MX1 = "ENSG00000157601",
  STAT2 = "ENSG00000170581",
  PELATON = "ENSG00000231887"
)

run_model <- function(grp_vec, ref_lvl, num_lvl, label) {
  keep_g <- rowSums(cnt_mat) >= 10L
  csub <- cnt_mat[keep_g, , drop = FALSE]
  g <- factor(grp_vec, levels = c(ref_lvl, num_lvl))
  coldata <- data.frame(group = g, row.names = colnames(csub))

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)
  cf <- resultsNames(dds)[2]

  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "normal", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "normal", quiet = TRUE)

  lfc_wald <- res_wald$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  padj_bonf <- p.adjust(res_wald$pvalue, method = "bonferroni")
  delta <- abs(lfc_bug - lfc_fix)

  rep_flag <- if ("replaceCounts" %in% assayNames(dds)) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(csub))
  }

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- tested & (padj < 0.05)
  sig_bonf <- tested & !is.na(padj_bonf) & (padj_bonf < 0.05)
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & (lfc_bug * lfc_fix < 0)
  flips_bonf <- sig_bonf & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig05 & (delta >= 1)

  # limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ group, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, 2]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(g == num_lvl)
  idx_neg <- which(g == ref_lvl)

  flip_records <- list()
  lm_agree <- 0L; wc_agree <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[gi]))
      if (isTRUE(lm_ag)) lm_agree <- lm_agree + 1L
      if (isTRUE(wc_ag)) wc_agree <- wc_agree + 1L
      if (length(flip_records) < 25L) {
        flip_records[[length(flip_records) + 1L]] <- list(
          gene = rownames(csub)[gi],
          baseMean = res_wald$baseMean[gi],
          padj = padj[gi],
          padj_bonf = padj_bonf[gi],
          lfc_wald = lfc_wald[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          abs_delta = delta[gi],
          replaced = isTRUE(rep_flag[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = isTRUE(lm_ag),
          wilcox_auc = auc,
          wilcox_agrees_fix = isTRUE(wc_ag)
        )
      }
    }
  }

  # Published Table 1/2 marker check
  mcheck <- list()
  ens_nov <- sub("\\..*$", "", rownames(csub))
  for (sym in names(pub_markers)) {
    gi <- match(pub_markers[[sym]], ens_nov)
    if (!is.na(gi)) {
      mcheck[[sym]] <- list(
        ensembl = rownames(csub)[gi],
        padj_bh = padj[gi],
        padj_bonf = padj_bonf[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi])
      )
    }
  }

  rec <- list(
    label = label,
    contrast = cf,
    n_num = as.integer(sum(g == num_lvl)),
    n_ref = as.integer(sum(g == ref_lvl)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    n_sig_bonf_005_lfc1_bug = as.integer(sum(sig_bonf & abs(lfc_bug) > 1)),
    n_sig_bonf_005_lfc1_fix = as.integer(sum(sig_bonf & abs(lfc_fix) > 1)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_bonf_flips = as.integer(sum(flips_bonf)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    voom_fixed = as.integer(lm_agree),
    voom_total = as.integer(sum(flips_sig)),
    wilcox_fixed = as.integer(wc_agree),
    wilcox_total = as.integer(sum(flips_sig)),
    top_sig_flips = flip_records,
    published_marker_check = mcheck
  )
  cat(sprintf(
    "%-28s | n=%3dv%3d | tested=%5d | sig05=%5d | bonf_fc1=%3d->%3d | rep=%4d | tot_fl=%3d | sig_fl=%3d (bonf=%2d) | d>=1=%3d | maxd_sig=%.4f | voom=%d/%d | auc=%d/%d\n",
    label, rec$n_num, rec$n_ref, rec$n_genes_tested, rec$n_sig_padj_005,
    rec$n_sig_bonf_005_lfc1_bug, rec$n_sig_bonf_005_lfc1_fix,
    rec$n_replaced, rec$n_total_flips, rec$n_sig_flips, rec$n_bonf_flips,
    rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$voom_fixed, rec$voom_total,
    rec$wilcox_fixed, rec$wilcox_total
  ))
  rec
}

cat("\n=== PMC10036311 (GSE184610) Live DESeq2 + lfcShrink(type='normal') Replay ===\n")
r_covid_vs_ctrl <- run_model(meta$disease_state, "Control", "SARS_CoV2", "disease_state_159_vs_183")
r_title_204_138 <- run_model(meta$title_batch, "Other_138", "Covid_204", "title_prefix_204_vs_138")

models <- list(
  disease_state_159_vs_183 = r_covid_vs_ctrl,
  title_prefix_204_vs_138 = r_title_204_138
)

tot_sig <- max(r_covid_vs_ctrl$n_sig_flips, r_title_204_138$n_sig_flips)
tot_rep <- max(r_covid_vs_ctrl$n_replaced, r_title_204_138$n_replaced)
classification <- if (tot_rep == 0L) "REPLAYED_ZERO_REPLACED" else if (tot_sig > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"
cat("\nOverall Classification:", classification, "\n")

out <- list(
  pmcid = "PMC10036311",
  doi = "10.1016/j.cyto.2023.156187",
  gse = "GSE184610",
  shrinkage_type = "normal",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  limma_version = as.character(packageVersion("limma")),
  edgeR_version = as.character(packageVersion("edgeR")),
  models = models
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
