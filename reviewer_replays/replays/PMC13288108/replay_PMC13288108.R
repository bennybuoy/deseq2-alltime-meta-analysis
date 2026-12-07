#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13288108)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13288108
# ---------------------------------------------------------------------------
# Standalone verification & counterfactual apeglm replay script for PMC13288108
# (Pribyl et al., NAR Cancer 2026, doi:10.1093/narcan/zcag014; GEO GSE332646; FairdomHub 1187)
#
# Performs TWO rigorous audits on all 213 samples (96 Mgmt-/- + 117 WT) recovered to exact raw
# integer ESAT counts from GSE332646_MgmtDouble_DESeq2_normed2.txt.gz and GSE332646_WTDouble_DESeq2_normed.txt.gz:
#   Part 1: Proves mathematically against published Supplementary Table S5 (all 9 non-empty contrasts,
#           10,879 total published DEGs) that published LFCs are UNSHRUNK results(dds) MLEs
#           (cor = 1.000000, med_|dLFC| = 3.2e-7 to 3.0e-5 on 7/9 contrasts; 0.980-0.988 on Week10),
#           NOT lfcShrink(apeglm), despite Methods/GEO prose citing Zhu 2019 (apeglm).
#   Part 2: Runs the full counterfactual apeglm replay (buggy default lfcShrink ❌ vs fixed
#           counts(dds_rep) <- counts(dds, replaced=TRUE) ✅, plus limma-voom & Wilcoxon AUC)
#           across all 6 contrasts with n>=7 replaceable cells to quantify what would have flipped
#           had lfcShrink(type="apeglm") actually been exported.

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13288108")
t5_dir <- file.path(data_dir, "supp/table_s5")

load_recovered <- function(fn, skip_first_col) {
  lines <- readLines(gzfile(fn))
  meta <- lapply(1:9, function(i) strsplit(lines[i], "\t", fixed = TRUE)[[1]])
  sc <- if (skip_first_col) 3L else 2L
  samps <- meta[[1]][sc:length(meta[[1]])]
  col_df <- data.frame(
    Sample = samps,
    Genotype = meta[[2]][sc:length(meta[[2]])],
    Sex = meta[[3]][sc:length(meta[[3]])],
    Treatment = meta[[4]][sc:length(meta[[4]])],
    Collection = meta[[6]][sc:length(meta[[6]])],
    Run = meta[[7]][sc:length(meta[[7]])],
    Cohort = meta[[8]][sc:length(meta[[8]])],
    stringsAsFactors = FALSE
  )
  rownames(col_df) <- samps
  df <- read.delim(text = paste(lines[10:length(lines)], collapse = "\n"),
                   header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
  mat <- as.matrix(df[, sc:(sc + length(samps) - 1)])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- make.unique(df[[1]])
  colnames(mat) <- samps
  raw_mat <- matrix(0L, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  max_resid <- 0
  for (j in seq_len(ncol(mat))) {
    col <- mat[, j]
    nz <- col[col > 0]
    u <- min(nz)
    ints <- round(nz / u)
    sf <- median(ints / nz)
    resid <- max(abs(nz * sf - round(nz * sf)))
    if (resid > max_resid) max_resid <- resid
    raw_mat[, j] <- as.integer(round(col * sf))
  }
  list(counts = raw_mat, colData = col_df, max_resid = max_resid)
}

calc_wilcox_auc <- function(norm_vec, grp_num, grp_den) {
  x <- norm_vec[grp_num]
  y <- norm_vec[grp_den]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

mgmt <- load_recovered(file.path(data_dir, "GSE332646_MgmtDouble_DESeq2_normed2.txt.gz"), TRUE)
wt   <- load_recovered(file.path(data_dir, "GSE332646_WTDouble_DESeq2_normed.txt.gz"), FALSE)

cat(sprintf("Exact k=1 integer recovery max residuals: Mgmt=%.2e (96x19540), WT=%.2e (117x18647)\n",
            mgmt$max_resid, wt$max_resid))

contrasts <- list(
  list(id = "Mgmt_Day1",    obj = mgmt, geno = "Mgmt", tp = "Day1",    f = "1_Day",     multi_run = TRUE),
  list(id = "Mgmt_Day2",    obj = mgmt, geno = "Mgmt", tp = "Day2",    f = "2_Days",    multi_run = FALSE),
  list(id = "Mgmt_Day5",    obj = mgmt, geno = "Mgmt", tp = "Day5",    f = "5_Days",    multi_run = FALSE),
  list(id = "Mgmt_Week10",  obj = mgmt, geno = "Mgmt", tp = "Week10",  f = "10_Weeks",  multi_run = FALSE),
  list(id = "Mgmt_Month10", obj = mgmt, geno = "Mgmt", tp = "Month10", f = "10_Months", multi_run = FALSE),
  list(id = "WT_Day1",      obj = wt,   geno = "WT",   tp = "Day1",    f = "1_Day",     multi_run = TRUE),
  list(id = "WT_Day2",      obj = wt,   geno = "WT",   tp = "Day2",    f = "2_Days",    multi_run = TRUE),
  list(id = "WT_Day5",      obj = wt,   geno = "WT",   tp = "Day5",    f = "5_Days",    multi_run = TRUE),
  list(id = "WT_Week10",    obj = wt,   geno = "WT",   tp = "Week10",  f = "10_Weeks",  multi_run = TRUE)
)

summary_list <- list()

for (sp in contrasts) {
  idx <- sp$obj$colData$Collection == sp$tp
  cd <- sp$obj$colData[idx, ]
  cd$Treatment <- relevel(factor(cd$Treatment), ref = "Saline")
  cd$Run <- factor(cd$Run)
  des_form <- if (nlevels(cd$Run) > 1) ~ Run + Treatment else ~ Treatment
  mm <- model.matrix(des_form, data = cd)
  n_replaceable <- sum(DESeq2:::nOrMoreInCell(mm, 7))

  dds <- DESeqDataSetFromMatrix(sp$obj$counts[, idx], cd, design = des_form)
  dds <- DESeq(dds, quiet = TRUE)
  res_mle <- results(dds, name = "Treatment_NDMA_vs_Saline")

  # Match against published Table S5
  pub <- read.delim(file.path(t5_dir, sprintf("%s_NDMA_vs_%s_Saline_%s.tsv", sp$geno, sp$geno, sp$f)),
                    stringsAsFactors = FALSE)
  m <- intersect(rownames(res_mle), pub$Gene)
  pl <- pub$log2FoldChange[match(m, pub$Gene)]
  mle_l <- res_mle[m, "log2FoldChange"]
  ok_mle <- !is.na(mle_l) & !is.na(pl)

  n_replaced <- if ("replaceCounts" %in% assayNames(dds)) {
    sum(rowSums(counts(dds) != counts(dds, replaced = TRUE)) > 0)
  } else 0L

  # Run counterfactual apeglm (buggy ❌ vs fixed ✅) whenever n_replaceable > 0 (or to confirm 0)
  res_bug <- lfcShrink(dds, coef = "Treatment_NDMA_vs_Saline", type = "apeglm", quiet = TRUE)
  if (n_replaced > 0) {
    dds_rep <- dds
    if ("replaceCounts" %in% assayNames(dds_rep)) {
      counts(dds_rep) <- counts(dds, replaced = TRUE)
    }
    res_fix <- lfcShrink(dds_rep, coef = "Treatment_NDMA_vs_Saline", type = "apeglm", quiet = TRUE)
  } else {
    res_fix <- res_bug
  }

  ape_l <- res_bug[m, "log2FoldChange"]
  ok_ape <- !is.na(ape_l) & !is.na(pl)

  n_tested <- sum(!is.na(res_mle$padj))
  b_lfc <- res_bug$log2FoldChange
  f_lfc <- res_fix$log2FoldChange
  padj_v <- res_mle$padj
  valid <- !is.na(b_lfc) & !is.na(f_lfc) & !is.na(padj_v)
  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- flips_all & (padj_v < 0.05)
  delta_sig <- valid & (padj_v < 0.05) & (abs(b_lfc - f_lfc) >= 1)
  max_abs_delta_sig <- if (any(valid & padj_v < 0.05)) max(abs(b_lfc[valid & padj_v < 0.05] - f_lfc[valid & padj_v < 0.05])) else 0

  # limma-voom & Wilcoxon AUC on significant counterfactual flips
  voom_agree <- 0L; auc_agree <- 0L; flip_details <- list()
  if (sum(flips_sig) > 0) {
    keep_v <- rowSums(counts(dds) > 0) >= 2
    v <- voom(counts(dds)[keep_v, ], design = mm, plot = FALSE)
    fit <- eBayes(lmFit(v, mm))
    v_lfc <- fit$coefficients[, "TreatmentNDMA"]
    norm_cnt <- counts(dds, normalized = TRUE)
    g_ndma <- which(cd$Treatment == "NDMA")
    g_sal  <- which(cd$Treatment == "Saline")

    sig_genes <- rownames(res_mle)[which(flips_sig)]
    ord <- order(-abs(b_lfc[flips_sig] - f_lfc[flips_sig]))
    for (g in sig_genes[ord]) {
      vl <- if (g %in% names(v_lfc)) unname(v_lfc[g]) else NA_real_
      auc <- calc_wilcox_auc(norm_cnt[g, ], g_ndma, g_sal)
      va <- !is.na(vl) && sign(vl) == sign(f_lfc[match(g, rownames(res_mle))])
      aa <- sign(auc - 0.5) == sign(f_lfc[match(g, rownames(res_mle))])
      if (va) voom_agree <- voom_agree + 1L
      if (aa) auc_agree <- auc_agree + 1L
      pub_val <- if (g %in% pub$Gene) pub$log2FoldChange[pub$Gene == g][1] else NA_real_
      flip_details[[length(flip_details) + 1]] <- list(
        gene = g,
        padj = unname(res_mle[g, "padj"]),
        published_table_s5_lfc = pub_val,
        mle_lfc = unname(res_mle[g, "log2FoldChange"]),
        apeglm_buggy_lfc = unname(res_bug[g, "log2FoldChange"]),
        apeglm_fixed_lfc = unname(res_fix[g, "log2FoldChange"]),
        abs_delta = abs(unname(res_bug[g, "log2FoldChange"]) - unname(res_fix[g, "log2FoldChange"])),
        voom_lfc = vl,
        wilcoxon_auc = auc,
        voom_agrees_fixed = va,
        auc_agrees_fixed = aa
      )
    }
  }

  rec <- list(
    contrast = sp$id,
    design = paste(deparse(des_form), collapse = ""),
    n_ndma = sum(cd$Treatment == "NDMA"),
    n_saline = sum(cd$Treatment == "Saline"),
    n_replaceable_samples = n_replaceable,
    pub_degs = nrow(pub),
    pub_vs_mle_cor = cor(mle_l[ok_mle], pl[ok_mle]),
    pub_vs_mle_med_abs_diff = median(abs(mle_l[ok_mle] - pl[ok_mle])),
    pub_vs_mle_exact_1e4 = sum(abs(mle_l[ok_mle] - pl[ok_mle]) < 1e-4),
    pub_vs_apeglm_cor = cor(ape_l[ok_ape], pl[ok_ape]),
    pub_vs_apeglm_med_abs_diff = median(abs(ape_l[ok_ape] - pl[ok_ape])),
    counterfactual_apeglm = list(
      n_genes_tested = n_tested,
      n_replaced = n_replaced,
      n_total_flips = sum(flips_all),
      n_sig_flips = sum(flips_sig),
      n_sig_delta_ge_1 = sum(delta_sig),
      max_abs_delta_sig = max_abs_delta_sig,
      voom_agree_fixed = sprintf("%d/%d", voom_agree, sum(flips_sig)),
      wilcox_auc_agree_fixed = sprintf("%d/%d", auc_agree, sum(flips_sig)),
      top_sig_flips = head(flip_details, 10)
    )
  )
  summary_list[[sp$id]] <- rec

  cat(sprintf("%-13s %-16s rep_samp=%2d | MLE_cor=%.6f med|d|=%.2e exact=%4d/%4d | ape_cor=%.4f | CF_apeglm: replaced=%3d tot_flips=%3d sig05_flips=%2d d>=1=%2d max|d|_sig=%.4f voom=%d/%d auc=%d/%d\n",
    sp$id, rec$design, n_replaceable,
    rec$pub_vs_mle_cor, rec$pub_vs_mle_med_abs_diff, rec$pub_vs_mle_exact_1e4, sum(ok_mle),
    rec$pub_vs_apeglm_cor,
    n_replaced, sum(flips_all), sum(flips_sig), sum(delta_sig), max_abs_delta_sig,
    voom_agree, sum(flips_sig), auc_agree, sum(flips_sig)))
  flush.console()
}

out_json <- file.path(data_dir, "replay_PMC13288108_summary.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(summary_list, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote detailed summary to:", out_json, "\n")
