#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12704925)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12704925
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12704925")
out_json <- file.path(data_dir, "replay_result.json")

meta_all <- read.delim(file.path(data_dir, "pb_donors_meta.tsv"), stringsAsFactors = FALSE)
rownames(meta_all) <- meta_all$donor
cat("Donor counts by Construct x SampleOrigin:\n")
print(table(meta_all$Construct, meta_all$SampleOrigin))

calc_wilcox_auc <- function(vals, grp_pos, grp_neg) {
  x <- vals[grp_pos]; y <- vals[grp_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_pb_file <- function(tsv_path, construct_name, label, do_limma = TRUE) {
  df <- read.delim(tsv_path, check.names = FALSE, stringsAsFactors = FALSE)
  genes <- make.unique(as.character(df$gene))
  m_sub <- meta_all[meta_all$Construct == construct_name, , drop = FALSE]
  m_sub$SampleOrigin <- factor(m_sub$SampleOrigin, levels = c("Product", "PBMC"))
  cnt <- as.matrix(df[, m_sub$donor, drop = FALSE])
  rownames(cnt) <- genes
  storage.mode(cnt) <- "integer"
  # Keep expressed genes (rowSums > 0)
  cnt <- cnt[rowSums(cnt) > 0, , drop = FALSE]
  
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = m_sub, design = ~ SampleOrigin)
  # Exact paper Methods (L94): DESeq(test="LRT", sfType="poscounts", useT=T, reduced=~1)
  dds <- suppressMessages(DESeq(dds, test = "LRT", sfType = "poscounts", useT = TRUE, reduced = ~ 1, quiet = TRUE))
  
  n_rep <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  cf <- "SampleOrigin_PBMC_vs_Product"
  res_lrt <- results(dds, name = cf)
  # Exact paper Methods (L94): lfcShrink(type="apeglm", svalue=T)
  res_bug <- suppressMessages(lfcShrink(dds, coef = cf, type = "apeglm", svalue = TRUE, quiet = TRUE))
  
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressMessages(lfcShrink(dds_rep, coef = cf, type = "apeglm", svalue = TRUE, quiet = TRUE))
  
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_lrt$padj
  sval_bug <- res_bug$svalue
  sval_fix <- res_fix$svalue
  delta <- abs(lfc_bug - lfc_fix)
  
  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & padj < 0.05
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig & (lfc_bug * lfc_fix < 0)
  # Also check svalue < 0.005 (apeglm default svalue threshold) flips or false discoveries
  sig_sval <- !is.na(sval_bug) & !is.na(sval_fix) & (sval_bug < 0.005 | sval_fix < 0.005)
  flips_sval <- sig_sval & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)
  
  lm_lfc <- rep(NA_real_, nrow(cnt))
  if (do_limma) {
    dge <- calcNormFactors(DGEList(counts = cnt))
    dm <- model.matrix(~ SampleOrigin, data = m_sub)
    fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
    lm_lfc <- fit$coefficients[, "SampleOriginPBMC"]
  }
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(m_sub$SampleOrigin == "PBMC")
  idx_neg <- which(m_sub$SampleOrigin == "Product")
  
  flip_list <- list()
  lm_ag_n <- 0L; wc_ag_n <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- !is.na(lm_lfc[gi]) && (sign(lm_lfc[gi]) == sign(lfc_fix[gi]))
      wc_ag <- sign(auc - 0.5) == sign(lfc_fix[gi])
      if (lm_ag) lm_ag_n <- lm_ag_n + 1L
      if (wc_ag) wc_ag_n <- wc_ag_n + 1L
      if (length(flip_list) < 25) {
        flip_list[[length(flip_list) + 1]] <- list(
          gene = rownames(cnt)[gi],
          padj = padj[gi],
          svalue_bug = sval_bug[gi],
          svalue_fix = sval_fix[gi],
          lfc_lrt_mle = res_lrt$log2FoldChange[gi],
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
  }
  
  # Also capture top shifted sig genes
  top_shift <- list()
  if (sum(sig) > 0) {
    si <- which(sig)
    si <- si[order(-delta[si])]
    for (gi in head(si, 10)) {
      if (delta[gi] > 0.05) {
        auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
        top_shift[[length(top_shift) + 1]] <- list(
          gene = rownames(cnt)[gi],
          padj = padj[gi],
          svalue_bug = sval_bug[gi],
          svalue_fix = sval_fix[gi],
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
    label = label,
    construct = construct_name,
    cell_counts = as.list(table(m_sub$SampleOrigin)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sval_0005_flips = as.integer(sum(flips_sval)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_agreement_sig_flips = if (sum(flips_sig) > 0 && do_limma) paste0(lm_ag_n, "/", sum(flips_sig)) else NA,
    wilcox_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(wc_ag_n, "/", sum(flips_sig)) else NA,
    sig_flip_genes = flip_list,
    top_shifted_sig_genes = top_shift
  )
  cat(sprintf("  %-24s | rep=%4d | sig=%4d | tot_flip=%4d | sig_flip=%3d | sval_flip=%3d | sig_d>=1=%3d | max_d_sig=%.3f | max_d_all=%.3f | lm=%s | wc=%s\n",
              label, rec$n_replaced, rec$n_sig_padj_005, rec$n_total_flips, rec$n_sig_flips,
              rec$n_sval_0005_flips, rec$n_sig_delta_ge_1, rec$max_abs_delta_sig, rec$max_abs_delta_all,
              ifelse(is.na(rec$limma_agreement_sig_flips), "NA", rec$limma_agreement_sig_flips),
              ifelse(is.na(rec$wilcox_agreement_sig_flips), "NA", rec$wilcox_agreement_sig_flips)))
  list(rec = rec, res_lrt = res_lrt, res_bug = res_bug, res_fix = res_fix, genes = rownames(cnt))
}

results_all <- list()

cat("\n=== Full pseudobulk (all cells per donor) ===\n")
results_all[["IL15.CAR_full"]] <- run_pb_file(file.path(data_dir, "pb_full_counts.tsv"), "IL15.CAR", "IL15.CAR_full", TRUE)$rec
results_all[["CAR_full"]] <- run_pb_file(file.path(data_dir, "pb_full_counts.tsv"), "CAR", "CAR_full", TRUE)$rec

cat("\n=== Exact paper 125-cell downsampled pseudobulk (10 replicates) ===\n")
for (con in c("IL15.CAR", "CAR")) {
  rep_recs <- list()
  for (r in 1:10) {
    fp <- file.path(data_dir, sprintf("pb_ds125_rep%d.tsv", r))
    if (file.exists(fp)) {
      rep_recs[[r]] <- run_pb_file(fp, con, sprintf("%s_ds125_rep%d", con, r), do_limma = (r == 1))$rec
    }
  }
  results_all[[paste0(con, "_ds125_reps")]] <- rep_recs
}

# Aggregate classification across full + 125-cell downsampled replicates
all_flat <- c(
  list(results_all[["IL15.CAR_full"]], results_all[["CAR_full"]]),
  results_all[["IL15.CAR_ds125_reps"]],
  results_all[["CAR_ds125_reps"]]
)
tot_sig_flips <- sum(sapply(all_flat, function(x) x$n_sig_flips))
max_d_sig <- max(sapply(all_flat, function(x) x$max_abs_delta_sig))
max_d_all <- max(sapply(all_flat, function(x) x$max_abs_delta_all))
tot_rep <- sum(sapply(all_flat, function(x) x$n_replaced))

classification <- if (tot_rep == 0) {
  "REPLAYED_ZERO_REPLACED"
} else if (tot_sig_flips > 0) {
  "REPLAYED_SIG_FLIP"
} else if (max_d_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

summary_out <- list(
  pmcid = "PMC12704925",
  classification = classification,
  design = "~ SampleOrigin (Product vs PBMC; IL15.CAR n=12 vs 9, CAR n=12 vs 4; DESeq(test='LRT', sfType='poscounts', useT=T, reduced=~1) + lfcShrink(type='apeglm', svalue=T))",
  shrinkage_type = "apeglm (svalue=TRUE)",
  note_published_protocol = "Methods L94 runs DESeq(test='LRT', sfType='poscounts', useT=T, reduced=~1) + lfcShrink(type='apeglm', svalue=T) across 200x 125-cell downsampled pseudobulks; also states fold change estimates for display were produced from size-factor normalized pseudobulk profiles with pseudocount 1.",
  total_sig_flips_across_runs = as.integer(tot_sig_flips),
  max_abs_delta_sig = max_d_sig,
  max_abs_delta_all = max_d_all,
  runs = results_all
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("DONE PMC12704925 ->", classification, "\n")
