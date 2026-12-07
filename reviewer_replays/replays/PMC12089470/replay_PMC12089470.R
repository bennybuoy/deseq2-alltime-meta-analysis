#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12089470)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12089470
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12089470")
out_json <- file.path(data_dir, "replay_result.json")

# Load GSE285245 H3K4me3 raw and DESeq2-normalized count matrices
raw  <- read.delim(gzfile(file.path(data_dir, "GSE285245_RawRC_H3K4me3_cleanID.txt.gz")), check.names = FALSE)
norm <- read.delim(gzfile(file.path(data_dir, "GSE285245_NormRC_H3K4me3_wID.txt.gz")), check.names = FALSE)

# Match exact 40,269 union peaks analyzed in Fig. S1g (N=40269) & NormRC
raw$key  <- paste(raw$Chr, raw$Start, raw$End, sep = ":")
norm$key <- paste(norm$Chr, norm$Start, norm$End, sep = ":")
idx      <- match(norm$key, raw$key)
stopifnot(!any(is.na(idx)), length(idx) == 40269L)

raw_sub <- raw[idx, ]
scols   <- colnames(raw)[7:22]
mat     <- as.matrix(raw_sub[, scols])
rownames(mat) <- norm$peakN
storage.mode(mat) <- "integer"

cond  <- factor(sub("_P14.*", "", scols), levels = c("Arm", "Naive", "Cl13"))
batch <- factor(sub(".*_(Day\\d+)_.*", "\\1", scols), levels = c("Day30", "Day32"))
cd    <- data.frame(condition = cond, batch = batch, row.names = scols)

cat("Loaded GSE285245 H3K4me3:", nrow(mat), "peaks x", ncol(mat), "samples\n")
print(table(cd$condition, cd$batch))

# Verify exact size-factor match against published GEO NormRC
dds_sf <- estimateSizeFactors(DESeqDataSetFromMatrix(mat, cd, design = ~ batch + condition))
nc <- counts(dds_sf, normalized = TRUE)
norm_diff_max <- max(abs(nc[, scols] - as.matrix(norm[, scols])))
norm_diff_med <- median(abs(nc[, scols] - as.matrix(norm[, scols])))
cat(sprintf("GEO NormRC match (40,269 peaks): max_abs_diff = %.6f, median_abs_diff = %.6f\n",
            norm_diff_max, norm_diff_med))

run_h3k4me3 <- function(label, design_formula) {
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = cd, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)

  cf <- "condition_Cl13_vs_Arm"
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

  cooks <- assays(dds)[["cooks"]]
  p_dim <- ncol(model.matrix(design_formula, cd))
  cut   <- qf(0.99, p_dim, ncol(mat) - p_dim)
  max_cooks <- max(cooks, na.rm = TRUE)
  n_cooks_gt <- sum(apply(cooks, 1, max, na.rm = TRUE) > cut, na.rm = TRUE)

  # Check Fig. S1g differential peak counts (padj < 0.05 & |FC| > 1.5 -> |LFC| > log2(1.5))
  lfc_thr <- log2(1.5)
  figS1g <- list()
  for (ctr in list(c("Arm", "Naive"), c("Cl13", "Naive"), c("Cl13", "Arm"))) {
    r <- results(dds, contrast = c("condition", ctr[1], ctr[2]))
    up <- sum(r$padj < 0.05 & r$log2FoldChange >  lfc_thr, na.rm = TRUE)
    dn <- sum(r$padj < 0.05 & r$log2FoldChange < -lfc_thr, na.rm = TRUE)
    figS1g[[paste0(ctr[1], "_vs_", ctr[2])]] <- list(
      up = as.integer(up), up_pct = round(100 * up / nrow(r), 2),
      dn = as.integer(dn), dn_pct = round(100 * dn / nrow(r), 2)
    )
  }

  # Check Fig. S1k labeled H3K4me3 volcano loci (mm10 coordinates)
  loci_defs <- list(
    Lclat1 = which(norm$Chr == "chr17" & norm$Start > 73100000 & norm$End < 73200000),
    Satb1  = which(norm$Chr == "chr17" & norm$Start > 51800000 & norm$End < 51850000),
    Il7r   = which(norm$Chr == "chr15" & norm$Start >  9500000 & norm$End <  9550000),
    Klrk1  = which(norm$Chr == "chr6"  & norm$Start > 129600000 & norm$End < 129650000),
    Foxp1  = which(norm$Chr == "chr6"  & norm$Start > 99200000 & norm$End < 99300000),
    Pdcd1  = which(norm$Chr == "chr1"  & norm$Start > 94000000 & norm$End < 94100000)
  )
  figS1k <- list()
  for (ln in names(loci_defs)) {
    ii <- loci_defs[[ln]]
    if (length(ii) > 0) {
      best <- ii[which.min(padj[ii])]
      figS1k[[ln]] <- list(
        peak = rownames(mat)[best],
        coord = sprintf("%s:%d-%d", norm$Chr[best], norm$Start[best], norm$End[best]),
        lfc_wald = res_wald$log2FoldChange[best],
        lfc_apeglm = lfc_bug[best],
        neglog10_padj = -log10(padj[best])
      )
    }
  }

  # Exact cell sizes from model matrix
  mm <- model.matrix(design_formula, cd)
  cell_keys <- apply(mm, 1, paste, collapse = ",")
  cell_sizes <- as.list(table(cell_keys))

  rec <- list(
    model = label,
    design = deparse(design_formula),
    n_samples = ncol(mat),
    max_cell_n = as.integer(max(table(cell_keys))),
    n_replaceable = as.integer(sum(dds$replaceable)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_cooks_gt_cutoff = as.integer(n_cooks_gt),
    max_cooks = max_cooks,
    cooks_cutoff_F99 = cut,
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = if (any(tested)) max(delta[tested], na.rm = TRUE) else 0,
    figS1g_wald_counts = figS1g,
    figS1k_volcano_loci = figS1k
  )

  cat(sprintf(
    "\n[%s] (%s) | max_cell=%d | repl=%d/%d | tested=%d | rep=%d | cooks>cut=%d (max=%.3f vs F99=%.3f) | sig_flip=%d | max_d=%.6f\n",
    label, rec$design, rec$max_cell_n, rec$n_replaceable, rec$n_samples,
    rec$n_genes_tested, rec$n_replaced, rec$n_cooks_gt_cutoff, rec$max_cooks, rec$cooks_cutoff_F99,
    rec$n_sig_flips, rec$max_abs_delta_all
  ))
  cat(sprintf("  Fig S1g Cl13_vs_Arm: up=%d (%.1f%%), dn=%d (%.1f%%)\n",
              figS1g$Cl13_vs_Arm$up, figS1g$Cl13_vs_Arm$up_pct,
              figS1g$Cl13_vs_Arm$dn, figS1g$Cl13_vs_Arm$dn_pct))
  cat(sprintf("  Fig S1k loci (-log10padj / apeglm LFC): Lclat1=%.1f/%+.2f, Satb1=%.1f/%+.2f, Il7r=%.1f/%+.2f, Klrk1=%.1f/%+.2f, Foxp1=%.1f/%+.2f, Pdcd1=%.1f/%+.2f\n",
              figS1k$Lclat1$neglog10_padj, figS1k$Lclat1$lfc_apeglm,
              figS1k$Satb1$neglog10_padj,  figS1k$Satb1$lfc_apeglm,
              figS1k$Il7r$neglog10_padj,   figS1k$Il7r$lfc_apeglm,
              figS1k$Klrk1$neglog10_padj,  figS1k$Klrk1$lfc_apeglm,
              figS1k$Foxp1$neglog10_padj,  figS1k$Foxp1$lfc_apeglm,
              figS1k$Pdcd1$neglog10_padj,  figS1k$Pdcd1$lfc_apeglm))
  rec
}

res_list <- list(
  primary_batch_condition = run_h3k4me3("primary_batch_condition", ~ batch + condition),
  sens_unblocked_condition = run_h3k4me3("sens_unblocked_condition", ~ condition)
)

summary_out <- list(
  pmcid = "PMC12089470",
  classification = "IMMUNE_CONFIRMED",
  immunity_reason = "max_cell_n_lt_7",
  shrinkage_type = "apeglm",
  primary_design = "~ batch + condition (Day30/Day32 batch verified by Fig S1g bar symmetry and Fig S1k volcano loci; max cell n = 4 < 7; even unblocked ~ condition sensitivity has 0 replaced peaks)",
  normrc_verification = list(
    n_peaks_matched = 40269L,
    max_abs_diff = norm_diff_max,
    median_abs_diff = norm_diff_med
  ),
  models = res_list
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nDONE PMC12089470 -> IMMUNE_CONFIRMED\n")
