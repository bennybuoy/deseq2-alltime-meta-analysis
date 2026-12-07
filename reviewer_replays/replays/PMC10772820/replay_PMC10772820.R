#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10772820)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10772820
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "normal") Cook's-replacement split-brain replay
# Paper: PMC10772820 (Molecular Metabolism, 2023-12-07, doi:10.1016/j.molmet.2023.101850)
# Dataset: GEO GSE220519 (GSE220519_gene_counts_matrix.txt.gz, 19,168 genes x 47 mouse livers)
# Design: ~ treatment (6 groups, ALL n >= 7: NASH_Vehicle=8, Semaglutide=8, NNC1177_low=8, NNC1177_med=8, NNC1177_high=8, CHOW_Vehicle=7)
# Shrinkage: lfcShrink(..., type = "normal") — exact published shrinkage estimator!

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv(
  "DESEQ2_DATA_DIR",
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10772820")
)
cnt_path <- file.path(data_dir, "GSE220519_gene_counts_matrix.txt.gz")
sm_path <- file.path(data_dir, "GSE220519_series_matrix.txt.gz")
out_json <- file.path(data_dir, "replay_result.json")

# Parse sample metadata from GEO series_matrix
sm_lines <- readLines(gzfile(sm_path))
parse_sm <- function(prefix) {
  ln <- sm_lines[startsWith(sm_lines, prefix)][1]
  vals <- strsplit(ln, "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}
s_titles <- parse_sm("!Sample_title")
trt_line <- sm_lines[startsWith(sm_lines, "!Sample_characteristics_ch1") & grepl("treatment:", sm_lines)][1]
s_trt <- sub("^treatment:\\s*", "", gsub('^"|"$', "", strsplit(trt_line, "\t", fixed = TRUE)[[1]][-1]))
meta <- data.frame(sample_id = s_titles, treatment = factor(s_trt), row.names = s_titles, stringsAsFactors = FALSE)

# Load space-delimited count matrix
df <- read.table(gzfile(cnt_path), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
genes <- as.character(df[[1]])
cnt_mat <- as.matrix(df[, -1])
rownames(cnt_mat) <- genes
stopifnot(setequal(colnames(cnt_mat), rownames(meta)))
cnt_mat <- cnt_mat[, rownames(meta), drop = FALSE]
# Note: Salmon tximport counts may be non-integer floats; check and round if needed
is_exact_int <- all(abs(cnt_mat - round(cnt_mat)) < 1e-6, na.rm = TRUE)
cat("Counts exact integer?:", is_exact_int, "| max frac diff:", max(abs(cnt_mat - round(cnt_mat))), "\n")
cnt_int <- round(cnt_mat)
storage.mode(cnt_int) <- "integer"

# Paper filter: expressed in at least half of samples of one group (i.e. >=4 samples with count > 0 in at least one group)
keep_grp <- rep(FALSE, nrow(cnt_int))
for (g in levels(meta$treatment)) {
  idx_g <- which(meta$treatment == g)
  keep_grp <- keep_grp | (rowSums(cnt_int[, idx_g, drop = FALSE] > 0) >= ceiling(length(idx_g) / 2))
}
csub <- cnt_int[keep_grp, , drop = FALSE]
cat("Loaded GSE220519:", nrow(cnt_int), "genes ->", nrow(csub), "after half-group filter x", ncol(csub), "samples\n")
print(table(meta$treatment))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# Fit single joint ~ treatment model with NASH_Vehicle as reference (47/47 replaceable!)
meta$treatment <- relevel(meta$treatment, ref = "NASH_Vehicle")
dds <- DESeqDataSetFromMatrix(countData = csub, colData = meta, design = ~ treatment)
dds <- DESeq(dds, quiet = TRUE)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

n_rep_total <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
cat("Replaceable samples:", sum(dds$replaceable), "/ 47 | Cook-replaced genes:", n_rep_total, "\n")

# Check union of padj <= 0.05 across all 15 pairwise comparisons (paper reports 11,537!)
all_lvls <- levels(meta$treatment)
union_sig <- rep(FALSE, nrow(csub))
for (i in seq_len(length(all_lvls) - 1L)) {
  for (j in (i + 1L):length(all_lvls)) {
    rw <- results(dds, contrast = c("treatment", all_lvls[j], all_lvls[i]))
    union_sig <- union_sig | (!is.na(rw$padj) & rw$padj <= 0.05)
  }
}
cat("Union padj<=0.05 across all 15 pairwise contrasts:", sum(union_sig), "(paper reports 11,537)\n")

# Limma-voom joint model
dge <- calcNormFactors(DGEList(counts = csub))
dm <- model.matrix(~ 0 + treatment, data = meta)
colnames(dm) <- levels(meta$treatment)
fit_v <- lmFit(voom(dge, dm, plot = FALSE), dm)
norm_cnt <- counts(dds, normalized = TRUE)

eval_contrast <- function(pos_lvl, ref_lvl) {
  lbl <- paste0(pos_lvl, "_vs_", ref_lvl)
  res_wald <- results(dds, contrast = c("treatment", pos_lvl, ref_lvl))
  res_bug <- lfcShrink(dds, contrast = c("treatment", pos_lvl, ref_lvl), res = res_wald, type = "normal", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, contrast = c("treatment", pos_lvl, ref_lvl), res = res_wald, type = "normal", quiet = TRUE)

  lfc_wald <- res_wald$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj < 0.05)
  rep_flag <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(csub))
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)

  cm <- makeContrasts(contrasts = paste0(pos_lvl, " - ", ref_lvl), levels = dm)
  fit_c <- eBayes(contrasts.fit(fit_v, cm))
  lm_lfc <- fit_c$coefficients[, 1]

  idx_pos <- which(meta$treatment == pos_lvl)
  idx_neg <- which(meta$treatment == ref_lvl)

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
      flip_records[[length(flip_records) + 1L]] <- list(
        gene = rownames(csub)[gi],
        baseMean = res_wald$baseMean[gi],
        padj = padj[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi]),
        limma_lfc = unname(lm_lfc[gi]),
        limma_agrees_fix = isTRUE(lm_ag),
        wilcox_auc = auc,
        wilcox_agrees_fix = isTRUE(wc_ag),
        direction_label = sprintf("bug=%.4f ❌ vs fix=%.4f ✅", lfc_bug[gi], lfc_fix[gi])
      )
    }
  }

  top_shifts <- list()
  si <- which(sig & delta > 0.25)
  si <- si[order(-delta[si])]
  for (gi in head(si, 8)) {
    auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
    top_shifts[[length(top_shifts) + 1L]] <- list(
      gene = rownames(csub)[gi],
      padj = padj[gi],
      lfc_wald = lfc_wald[gi],
      lfc_bug = lfc_bug[gi],
      lfc_fix = lfc_fix[gi],
      abs_delta = delta[gi],
      replaced = isTRUE(rep_flag[gi]),
      limma_lfc = unname(lm_lfc[gi]),
      wilcox_auc = auc,
      sign_flip = isTRUE(lfc_bug[gi] * lfc_fix[gi] < 0)
    )
  }

  rec <- list(
    contrast = lbl,
    n_pos = as.integer(length(idx_pos)),
    n_ref = as.integer(length(idx_neg)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep_total),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_voom_agreement = if (sum(flips_sig) > 0) sprintf("%d/%d", lm_agree, sum(flips_sig)) else "0/0",
    wilcoxon_auc_agreement = if (sum(flips_sig) > 0) sprintf("%d/%d", wc_agree, sum(flips_sig)) else "0/0",
    sig_flip_genes = flip_records,
    top_shifted_sig_genes = top_shifts
  )
  cat(sprintf(
    "%-28s | tested=%5d | sig=%5d | tot_fl=%3d | sig_fl=%2d | d>=1=%2d | maxd_sig=%.4f | voom=%s | auc=%s\n",
    lbl, rec$n_genes_tested, rec$n_sig_padj_005, rec$n_total_flips, rec$n_sig_flips,
    rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$limma_voom_agreement, rec$wilcoxon_auc_agreement
  ))
  rec
}

cat("\n=== PMC10772820 (GSE220519) Live DESeq2 + lfcShrink(type='normal') Replay ===\n")
contrast_pairs <- list(
  c("CHOW_Vehicle", "NASH_Vehicle"),
  c("Semaglutide", "NASH_Vehicle"),
  c("NNC1177_low", "NASH_Vehicle"),
  c("NNC1177_med", "NASH_Vehicle"),
  c("NNC1177_high", "NASH_Vehicle"),
  c("NNC1177_high", "Semaglutide")
)
res_list <- list()
for (cp in contrast_pairs) {
  nm <- paste0(cp[1], "_vs_", cp[2])
  res_list[[nm]] <- eval_contrast(cp[1], cp[2])
}

tot_sig_flips <- sum(sapply(res_list, function(x) x$n_sig_flips))
classification <- if (n_rep_total == 0L) "REPLAYED_ZERO_REPLACED" else if (tot_sig_flips > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"
cat("\nClassification:", classification, "| total sig flips across 6 contrasts:", tot_sig_flips, "\n")

out <- list(
  pmcid = "PMC10772820",
  gse = "GSE220519",
  shrinkage_type = "normal",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  limma_version = as.character(packageVersion("limma")),
  counts_exact_integer = is_exact_int,
  n_replaceable_samples = as.integer(sum(dds$replaceable)),
  n_replaced_model = as.integer(n_rep_total),
  union_sig_15_pairwise_padj005 = as.integer(sum(union_sig)),
  cell_counts = as.list(table(meta$treatment)),
  contrasts = res_list
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
