#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13225205)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13225205
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13225205")
out_json <- file.path(data_dir, "replay_result.json")

# Load combined raw HTG EdgeSeq counts (Run1 + Run2 Raw sheets) and QC Summary
cnt <- read.csv(file.path(data_dir, "gse319656_raw_counts.csv"), check.names = FALSE, stringsAsFactors = FALSE)
qc  <- read.csv(file.path(data_dir, "gse319656_qc_summary.csv"), check.names = FALSE, stringsAsFactors = FALSE)
cnt <- cnt[nzchar(cnt$Gene), ]

# Parse biological group labels directly from GEO GSE319656 series_matrix
sm <- readLines(gzfile(file.path(data_dir, "GSE319656_series_matrix.txt.gz")))
titles <- gsub("\"", "", strsplit(sub("^!Sample_title\t", "", grep("^!Sample_title\t", sm, value = TRUE)), "\t")[[1]])
parts <- strsplit(titles, "; ")
meta <- data.frame(
  group_raw = sapply(parts, function(x) if (length(x) == 3) x[2] else "TechCtrl"),
  sample    = sapply(parts, function(x) x[length(x)]),
  stringsAsFactors = FALSE
)
meta <- merge(meta, qc, by.x = "sample", by.y = "Sample Name", all.x = TRUE)
meta$group <- ifelse(meta$group_raw %in% c("mAA", "sAA"), "AA", meta$group_raw)

# Exclude 3 HCT-15 technical control replicates and 5 QC2-fail biological samples
# Matches paper Methods: 16 AA (3 mAA + 13 (v)sAA) + 4 Controls = 20 samples
keep_s <- meta$sample[meta$group %in% c("Control", "AA") & meta[["QC2 Status"]] == "PASS"]
m_sub  <- meta[match(keep_s, meta$sample), ]
rownames(m_sub) <- m_sub$sample
m_sub$group <- factor(m_sub$group, levels = c("Control", "AA"))
m_sub$Run   <- factor(m_sub$Run)

# Drop HTG negative/positive/ERCC/ANT control probes (leaving 19,420 biological genes)
rows_use <- !grepl("^(NC-|POS-|ERCC-|ANT-)", cnt$Gene)
mat_all  <- as.matrix(cnt[rows_use, keep_s])
rownames(mat_all) <- cnt$Gene[rows_use]
storage.mode(mat_all) <- "integer"

cat("Loaded GSE319656 post-QC2 cohort:", nrow(mat_all), "genes x", ncol(mat_all), "samples\n")
print(table(m_sub$group, m_sub$group_raw))
print(table(m_sub$group, m_sub$Run))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_model <- function(label, keep_genes, design_formula) {
  mat <- mat_all[keep_genes, , drop = FALSE]
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = m_sub, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  cf <- "group_AA_vs_Control"
  res_wald <- results(dds, name = cf)
  res_bug  <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj    <- res_wald$padj
  delta   <- abs(lfc_bug - lfc_fix)

  tested        <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig           <- tested & (padj < 0.05)
  flips_all     <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig     <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)
  n_rep         <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L

  # DEG cutoff changes under paper heatmap (|LFC|>0.58) and boxplot (|LFC|>1) thresholds
  deg058_bug <- sig & (abs(lfc_bug) > 0.58)
  deg058_fix <- sig & (abs(lfc_fix) > 0.58)
  deg100_bug <- sig & (abs(lfc_bug) > 1.0)
  deg100_fix <- sig & (abs(lfc_fix) > 1.0)

  # Independent comparators: limma-voom and Wilcoxon AUC on normalized counts
  dge <- calcNormFactors(DGEList(counts = mat))
  dm  <- model.matrix(design_formula, data = m_sub)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc   <- fit$coefficients[, "groupAA"]
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos  <- which(m_sub$group == "AA")
  idx_neg  <- which(m_sub$group == "Control")

  # Inspect sig flips (if any)
  sig_flip_list <- list()
  lm_ag_sig <- 0L; wc_ag_sig <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc   <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- sign(auc - 0.5) == sign(lfc_fix[gi])
      if (isTRUE(lm_ag)) lm_ag_sig <- lm_ag_sig + 1L
      if (isTRUE(wc_ag)) wc_ag_sig <- wc_ag_sig + 1L
      sig_flip_list[[length(sig_flip_list) + 1]] <- list(
        gene = rownames(mat)[gi],
        padj = padj[gi],
        lfc_wald = res_wald$log2FoldChange[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        direction_label = sprintf("bug=%+.4f ❌ vs fix=%+.4f ✅", lfc_bug[gi], lfc_fix[gi]),
        abs_delta = delta[gi],
        replaced = isTRUE(mcols(dds)$replace[gi]),
        limma_lfc = unname(lm_lfc[gi]),
        limma_agrees_fix = lm_ag,
        wilcox_auc = auc,
        wilcox_agrees_fix = wc_ag
      )
    }
  }

  # Inspect non-sig flip comparator agreement
  lm_ag_all <- 0L; wc_ag_all <- 0L
  top_nonsig_flips <- list()
  if (sum(flips_all) > 0) {
    fi_all <- which(flips_all)
    fi_all <- fi_all[order(-delta[fi_all])]
    for (k in seq_along(fi_all)) {
      gi <- fi_all[k]
      auc   <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- sign(auc - 0.5) == sign(lfc_fix[gi])
      if (isTRUE(lm_ag)) lm_ag_all <- lm_ag_all + 1L
      if (isTRUE(wc_ag)) wc_ag_all <- wc_ag_all + 1L
      if (k <= 8) {
        top_nonsig_flips[[length(top_nonsig_flips) + 1]] <- list(
          gene = rownames(mat)[gi],
          padj = padj[gi],
          lfc_wald = res_wald$log2FoldChange[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          direction_label = sprintf("bug=%+.4f ❌ vs fix=%+.4f ✅", lfc_bug[gi], lfc_fix[gi]),
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = lm_ag,
          wilcox_auc = auc,
          wilcox_agrees_fix = wc_ag
        )
      }
    }
  }

  # Top shifted significant genes
  top_shift_sig <- list()
  if (sum(sig) > 0) {
    si <- which(sig)
    si <- si[order(-delta[si])]
    for (gi in head(si, 8)) {
      if (delta[gi] > 0.05) {
        auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
        top_shift_sig[[length(top_shift_sig) + 1]] <- list(
          gene = rownames(mat)[gi],
          padj = padj[gi],
          lfc_wald = res_wald$log2FoldChange[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          direction_label = sprintf("bug=%+.4f ❌ vs fix=%+.4f ✅", lfc_bug[gi], lfc_fix[gi]),
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          wilcox_auc = auc
        )
      }
    }
  }

  # Published Fig. 3 marker gene check
  markers <- intersect(c("JCHAIN", "FOLR2", "VCAM1", "PAK1", "CDKN1A", "CXCL12"), rownames(mat))
  marker_check <- lapply(markers, function(gname) {
    gi <- match(gname, rownames(mat))
    list(
      gene = gname,
      baseMean = res_wald$baseMean[gi],
      padj = padj[gi],
      lfc_wald = res_wald$log2FoldChange[gi],
      lfc_bug = lfc_bug[gi],
      lfc_fix = lfc_fix[gi],
      abs_delta = delta[gi],
      replaced = isTRUE(mcols(dds)$replace[gi])
    )
  })

  rec <- list(
    model = label,
    design = deparse(design_formula),
    n_samples = ncol(mat),
    n_replaceable = as.integer(sum(dds$replaceable)),
    n_genes_input = nrow(mat),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_up_padj_005 = as.integer(sum(sig & res_wald$log2FoldChange > 0)),
    n_dn_padj_005 = as.integer(sum(sig & res_wald$log2FoldChange < 0)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = if (any(tested)) max(delta[tested], na.rm = TRUE) else 0,
    deg058_bug = as.integer(sum(deg058_bug)),
    deg058_fix = as.integer(sum(deg058_fix)),
    deg058_fp = as.integer(sum(deg058_bug & !deg058_fix)),
    deg058_fn = as.integer(sum(!deg058_bug & deg058_fix)),
    deg100_bug = as.integer(sum(deg100_bug)),
    deg100_fix = as.integer(sum(deg100_fix)),
    deg100_fp = as.integer(sum(deg100_bug & !deg100_fix)),
    deg100_fn = as.integer(sum(!deg100_bug & deg100_fix)),
    limma_agreement_sig_flips = if (sum(flips_sig) > 0) sprintf("%d/%d", lm_ag_sig, sum(flips_sig)) else NA,
    wilcox_agreement_sig_flips = if (sum(flips_sig) > 0) sprintf("%d/%d", wc_ag_sig, sum(flips_sig)) else NA,
    limma_agreement_all_flips = if (sum(flips_all) > 0) sprintf("%d/%d", lm_ag_all, sum(flips_all)) else NA,
    wilcox_agreement_all_flips = if (sum(flips_all) > 0) sprintf("%d/%d", wc_ag_all, sum(flips_all)) else NA,
    sig_flip_genes = sig_flip_list,
    top_shifted_sig_genes = top_shift_sig,
    top_nonsig_flip_genes = top_nonsig_flips,
    published_markers = marker_check
  )

  cat(sprintf(
    "\n[%s] (%s) | repl=%d/%d | tested=%d | sig=%d (up=%d, dn=%d) | rep=%d | tot_flip=%d (voom=%s, AUC=%s) | sig_flip=%d | sig_d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f | deg100:%d->%d (FP=%d,FN=%d)\n",
    label, rec$design, rec$n_replaceable, rec$n_samples, rec$n_genes_tested, rec$n_sig_padj_005,
    rec$n_up_padj_005, rec$n_dn_padj_005, rec$n_replaced, rec$n_total_flips,
    as.character(rec$limma_agreement_all_flips), as.character(rec$wilcox_agreement_all_flips),
    rec$n_sig_flips, rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$max_abs_delta_all,
    rec$deg100_bug, rec$deg100_fix, rec$deg100_fp, rec$deg100_fn
  ))
  if (length(top_shift_sig) > 0) {
    cat("  Top shifted sig genes:\n")
    for (x in head(top_shift_sig, 5)) {
      cat(sprintf("    %-12s padj=%.3e %s |d|=%.4f voom=%+.3f AUC=%.3f\n",
                  x$gene, x$padj, x$direction_label, x$abs_delta, x$limma_lfc, x$wilcox_auc))
    }
  }
  rec
}

res_list <- list(
  primary_fBE_group = run_model("primary_fBE_group", filterByExpr(mat_all, group = m_sub$group), ~ group),
  sens_fBE_nogroup  = run_model("sens_fBE_nogroup",  suppressMessages(filterByExpr(mat_all)), ~ group),
  sens_fBE_mc270    = run_model("sens_fBE_mc270",    suppressMessages(filterByExpr(mat_all, min.count = 270)), ~ group),
  sens_Run_group    = run_model("sens_Run_group",    filterByExpr(mat_all, group = m_sub$group), ~ Run + group)
)

p_rec <- res_list$primary_fBE_group
any_sig_flips <- sum(sapply(res_list, function(x) x$n_sig_flips))
classification <- if (p_rec$n_replaced == 0) {
  "REPLAYED_ZERO_REPLACED"
} else if (p_rec$n_sig_flips > 0) {
  "REPLAYED_SIG_FLIP"
} else if (p_rec$max_abs_delta_sig >= 0.5 || p_rec$n_sig_delta_ge_1 > 0 || p_rec$n_total_flips > 0) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

summary_out <- list(
  pmcid = "PMC13225205",
  classification = classification,
  any_sig_flips_across_models = as.integer(any_sig_flips),
  primary_model = "primary_fBE_group",
  shrinkage_type = "apeglm",
  models = res_list
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nDONE PMC13225205 ->", classification, "\n")
