#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11922754)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11922754
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11922754")
out_json <- file.path(data_dir, "replay_result.json")

# Read GSE288355 featureCounts raw counts matrix (first 6 rows are metadata headers!)
lines <- readLines(gzfile(file.path(data_dir, "GSE288355_RNAseq.featurecounts.symbols.raw_counts.csv.gz")))
parse_csv_row <- function(s) strsplit(s, ",", fixed = TRUE)[[1]]
r_age <- parse_csv_row(lines[2])[-1]
r_sex <- parse_csv_row(lines[3])[-1]
r_trt <- parse_csv_row(lines[4])[-1]
r_grp <- parse_csv_row(lines[5])[-1]
r_sid <- parse_csv_row(lines[6])[-1]
tissues <- sub("\\..*$", "", r_sid)

meta_all <- data.frame(
  sample_id = r_sid,
  tissue = tissues,
  age = as.numeric(r_age),
  sex = factor(r_sex),
  treatment = factor(r_trt),
  group = r_grp,
  stringsAsFactors = FALSE
)
rownames(meta_all) <- meta_all$sample_id

cnt_df <- read.csv(text = paste(lines[-(1:5)], collapse = "\n"), check.names = FALSE, stringsAsFactors = FALSE)
gene_sym <- make.unique(as.character(cnt_df[[1]]))
cnt_all <- as.matrix(cnt_df[, -1])
rownames(cnt_all) <- gene_sym
colnames(cnt_all) <- r_sid
storage.mode(cnt_all) <- "integer"

cat("Loaded GSE288355:", nrow(cnt_all), "genes x", ncol(cnt_all), "samples\n")
print(table(meta_all$tissue, meta_all$treatment))

calc_wilcox_auc <- function(vals, grp_pos, grp_neg) {
  x <- vals[grp_pos]; y <- vals[grp_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_tissue <- function(tiss, include_t0 = FALSE) {
  if (include_t0) {
    idx <- which(meta_all$tissue == tiss)
    mode_lbl <- "3grp_Stim_Con_T0"
  } else {
    idx <- which(meta_all$tissue == tiss & meta_all$treatment %in% c("Con", "Stim"))
    mode_lbl <- "2grp_Stim_vs_Con"
  }
  m_sub <- meta_all[idx, , drop = FALSE]
  m_sub$treatment <- relevel(droplevels(m_sub$treatment), ref = "Con")
  c_sub <- cnt_all[, idx, drop = FALSE]
  # Keep expressed genes (rowSums > 0)
  c_sub <- c_sub[rowSums(c_sub) > 0, , drop = FALSE]
  
  dds <- DESeqDataSetFromMatrix(countData = c_sub, colData = m_sub, design = ~ treatment)
  dds <- DESeq(dds, quiet = TRUE)
  n_rep <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  
  cf <- "treatment_Stim_vs_Con"
  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)
  
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)
  
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)
  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & padj < 0.05
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)
  
  # Limma-voom
  dge <- calcNormFactors(DGEList(counts = c_sub))
  dm <- model.matrix(~ treatment, data = m_sub)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, "treatmentStim"]
  
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(m_sub$treatment == "Stim")
  idx_neg <- which(m_sub$treatment == "Con")
  
  flip_list <- list()
  lm_ag_n <- 0L; wc_ag_n <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- sign(auc - 0.5) == sign(lfc_fix[gi])
      if (isTRUE(lm_ag)) lm_ag_n <- lm_ag_n + 1L
      if (isTRUE(wc_ag)) wc_ag_n <- wc_ag_n + 1L
      flip_list[[length(flip_list) + 1]] <- list(
        gene = rownames(c_sub)[gi],
        padj = padj[gi],
        lfc_wald = res_wald$log2FoldChange[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        direction_label = sprintf("bug=%.3f ❌ vs fix=%.3f ✅", lfc_bug[gi], lfc_fix[gi]),
        abs_delta = delta[gi],
        replaced = isTRUE(mcols(dds)$replace[gi]),
        limma_lfc = unname(lm_lfc[gi]),
        limma_agrees_fix = lm_ag,
        wilcox_auc = auc,
        wilcox_agrees_fix = wc_ag
      )
    }
  }
  
  top_shift <- list()
  if (sum(sig) > 0) {
    si <- which(sig)
    si <- si[order(-delta[si])]
    for (gi in head(si, 5)) {
      if (delta[gi] > 0.05) {
        auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
        top_shift[[length(top_shift) + 1]] <- list(
          gene = rownames(c_sub)[gi],
          padj = padj[gi],
          lfc_wald = res_wald$log2FoldChange[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          wilcox_auc = auc
        )
      }
    }
  }
  
  rec <- list(
    tissue = tiss,
    mode = mode_lbl,
    cell_counts = as.list(table(m_sub$treatment)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(lm_ag_n, "/", sum(flips_sig)) else NA,
    wilcox_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(wc_ag_n, "/", sum(flips_sig)) else NA,
    sig_flip_genes = flip_list,
    top_shifted_sig_genes = top_shift
  )
  cat(sprintf("  %-8s %-17s | rep=%4d | sig=%4d | tot_flip=%3d | sig_flip=%2d | sig_d>=1=%2d | max_d_sig=%.3f | max_d_all=%.3f\n",
              tiss, mode_lbl, rec$n_replaced, rec$n_sig_padj_005, rec$n_total_flips, rec$n_sig_flips,
              rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$max_abs_delta_all))
  rec
}

res_list <- list()
for (tiss in c("Cortex", "Kidney", "Liver", "WAT")) {
  res_list[[length(res_list) + 1]] <- run_tissue(tiss, include_t0 = FALSE)
  res_list[[length(res_list) + 1]] <- run_tissue(tiss, include_t0 = TRUE)
}

tot_sig_flips <- sum(sapply(res_list, function(x) x$n_sig_flips))
max_d_sig_any <- max(sapply(res_list, function(x) x$max_abs_delta_sig))
max_d_all_any <- max(sapply(res_list, function(x) x$max_abs_delta_all))
tot_rep <- sum(sapply(res_list, function(x) x$n_replaced))

classification <- if (tot_rep == 0) {
  "REPLAYED_ZERO_REPLACED"
} else if (tot_sig_flips > 0) {
  "REPLAYED_SIG_FLIP"
} else if (max_d_sig_any >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

summary_out <- list(
  pmcid = "PMC11922754",
  classification = classification,
  design = "~ treatment per tissue (Stim/TLS vs Con; also tested with T0 included)",
  shrinkage_type = "apeglm",
  total_sig_flips = as.integer(tot_sig_flips),
  max_abs_delta_sig = max_d_sig_any,
  max_abs_delta_all = max_d_all_any,
  contrasts = res_list
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("DONE PMC11922754 ->", classification, "\n")
