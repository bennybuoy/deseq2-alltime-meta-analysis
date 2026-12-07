#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12018505)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12018505
# ---------------------------------------------------------------------------
# Standalone replay script for PMC12018505
# (Gloder et al., Microbial Ecology 2025, doi:10.1007/s00248-025-02535-y;
#  Springer supplement 248_2025_2535_MOESM1_ESM.xlsx Table S2: 624 zOTUs x 240 samples)
#
# Forensic finding:
#   Adding the standard phyloseq-to-DESeq2 +1 pseudocount (mat_all + 1) and filtering
#   rowMeans(mat_all + 1) >= 5 retains EXACTLY the 18 zOTUs plotted in published Fig. 4
#   in the exact same row order (zOTU1,2,4,5,3,7,8,10,13,12,15,11,16,14,19,20,9,21).
#   Methods verbatim: "a model incorporating all factors (injection treatments and
#   caterpillar tissues and fluids) was executed. The model was adjusted so that the
#   control treatment served as the reference level for each injection treatment, in
#   each tissue type... FDR < 0.05 and log2FC > 1.0, utilising the apeGLM shrinkage estimator."
#
# Compares default buggy lfcShrink (❌) vs fixed replaced-counts lfcShrink (✅) across:
#   1. Primary_Full20cell_18zOTUs_plus1_ratio  (exact 18 Fig. 4 zOTUs + 1, ~ Group, default sfType="ratio")
#   2. SensA_Full20cell_all624_plus1_ratio     (all 624 zOTUs + 1, ~ Group, default sfType="ratio" Cook's check)
#   3. SensB_Full20cell_18zOTUs_raw_poscounts  (18 Fig. 4 zOTUs raw counts, ~ Group, sfType="poscounts")
#   4. SensC_Full20cell_15zOTUs_raw_poscounts  (rowMeans(raw)>=5 -> 15 zOTUs, ~ Group, sfType="poscounts")
#   5. SensD_PerTissue_18zOTUs_plus1_mean      (per-tissue ~ Inj, N=60/tissue, 18 zOTUs + 1, fitType="mean")

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

local_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12018505")
remote_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12018505")
data_dir <- if (file.exists(file.path(local_dir, "counts.tsv"))) local_dir else remote_dir
cat("Using data_dir:", data_dir, "\n")

cnt_df <- read.delim(file.path(data_dir, "counts.tsv"), row.names = 1, check.names = FALSE)
meta   <- read.delim(file.path(data_dir, "metadata.tsv"), stringsAsFactors = FALSE)
stopifnot(ncol(cnt_df) == nrow(meta), all(colnames(cnt_df) == meta$SampleID))
uniq_ids <- make.unique(meta$SampleID)
colnames(cnt_df) <- uniq_ids
rownames(meta) <- uniq_ids

inj_map <- c(
  "Control (PBS)" = "CTRL",
  "Polydnavirus (PDV)" = "CF",
  "Venom" = "VNM",
  "Venom + Polydnavirus" = "CF_VNM",
  "Parasitized by Cotesia glomerata (positive control) and injected with PBS" = "CG"
)
meta$Inj <- factor(unname(inj_map[meta$Injection]), levels = c("CTRL", "CF", "VNM", "CF_VNM", "CG"))
meta$Tis <- factor(meta$Tissue, levels = c("Gut", "Regurgitate", "Haemolymph", "Saliva"))
meta$Group <- factor(paste0(meta$Tis, "_", meta$Inj))

mat_all <- as.matrix(cnt_df)
storage.mode(mat_all) <- "integer"

mat_plus1 <- mat_all + 1L
keep18 <- rowMeans(mat_plus1) >= 5
keep15 <- rowMeans(mat_all) >= 5
fig4_zotus <- rownames(mat_all)[keep18]

cat(sprintf("Total zOTUs=%d, samples=%d, cells=%d (cell n range: %d..%d)\n",
            nrow(mat_all), ncol(mat_all), nlevels(meta$Group),
            min(table(meta$Group)), max(table(meta$Group))))
cat(sprintf("rowMeans(raw+1)>=5 retains %d zOTUs (exact Fig. 4 order): %s\n",
            sum(keep18), paste(fig4_zotus, collapse = ", ")))
cat(sprintf("rowMeans(raw)>=5 retains %d zOTUs\n", sum(keep15)))

calc_wilcox_auc <- function(norm_vec, idx_num, idx_den) {
  x <- norm_vec[idx_num]; y <- norm_vec[idx_den]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_full_20cell <- function(count_mat, sf_type, label, fit_type = "parametric", print_degs = FALSE) {
  cat(sprintf("\n================ %s (rows=%d, N=%d, sfType=%s) ================\n",
              label, nrow(count_mat), ncol(count_mat), sf_type))
  tissues <- levels(meta$Tis)
  trts <- c("CF", "VNM", "CF_VNM", "CG")
  cooks_cutoff <- qf(0.99, df1 = 20, df2 = ncol(count_mat) - 20)

  all_contrasts <- list()
  deg_calls <- list()
  tot_deg_bug <- 0L; tot_deg_fix <- 0L
  tot_flips_all <- 0L; tot_flips_sig <- 0L; tot_sig_d1 <- 0L
  max_d_sig_overall <- 0; max_d_all_overall <- 0
  n_rep_overall <- 0L; max_cooks_overall <- 0

  for (tis in tissues) {
    ref_lvl <- paste0(tis, "_CTRL")
    cd <- meta
    cd$Group <- relevel(cd$Group, ref = ref_lvl)
    dds <- DESeqDataSetFromMatrix(countData = count_mat, colData = cd, design = ~ Group)
    dds <- DESeq(dds, sfType = sf_type, fitType = fit_type, quiet = TRUE)

    has_rep <- "replaceCounts" %in% assayNames(dds)
    n_rep <- if (has_rep) sum(rowSums(counts(dds) != counts(dds, replaced = TRUE)) > 0) else 0L
    n_rep_overall <- max(n_rep_overall, n_rep)
    ck_mat <- assays(dds)[["cooks"]]
    mc <- if (!is.null(ck_mat)) max(ck_mat, na.rm = TRUE) else NA_real_
    if (!is.na(mc)) max_cooks_overall <- max(max_cooks_overall, mc)

    dds_rep <- dds
    if (n_rep > 0) counts(dds_rep) <- counts(dds, replaced = TRUE)

    mm <- model.matrix(~ Group, data = cd)
    v <- voom(counts(dds), design = mm, plot = FALSE)
    fit <- eBayes(lmFit(v, mm))
    norm_cnt <- counts(dds, normalized = TRUE)

    for (tr in trts) {
      cname <- paste0("Group_", tis, "_", tr, "_vs_", ref_lvl)
      res_mle <- results(dds, name = cname)
      res_bug <- lfcShrink(dds, coef = cname, type = "apeglm", quiet = TRUE)
      res_fix <- lfcShrink(dds_rep, coef = cname, type = "apeglm", quiet = TRUE)

      padj_v <- res_mle$padj
      b_lfc  <- res_bug$log2FoldChange
      f_lfc  <- res_fix$log2FoldChange
      rnames <- rownames(res_mle)
      valid  <- !is.na(padj_v) & !is.na(b_lfc) & !is.na(f_lfc)

      flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
      flips_sig <- flips_all & (padj_v < 0.05)
      sig_d1    <- valid & (padj_v < 0.05) & (abs(b_lfc - f_lfc) >= 1)
      max_d_sig <- if (any(valid & padj_v < 0.05)) max(abs(b_lfc[valid & padj_v < 0.05] - f_lfc[valid & padj_v < 0.05])) else 0
      max_d_all <- if (any(valid)) max(abs(b_lfc[valid] - f_lfc[valid])) else 0

      deg_b_idx <- which(valid & padj_v < 0.05 & abs(b_lfc) > 1)
      deg_b <- length(deg_b_idx)
      deg_f <- sum(valid & padj_v < 0.05 & abs(f_lfc) > 1)

      tot_deg_bug <- tot_deg_bug + deg_b
      tot_deg_fix <- tot_deg_fix + deg_f
      tot_flips_all <- tot_flips_all + sum(flips_all)
      tot_flips_sig <- tot_flips_sig + sum(flips_sig)
      tot_sig_d1 <- tot_sig_d1 + sum(sig_d1)
      max_d_sig_overall <- max(max_d_sig_overall, max_d_sig)
      max_d_all_overall <- max(max_d_all_overall, max_d_all)

      v_col <- paste0("Group", tis, "_", tr)
      v_lfc <- fit$coefficients[, v_col]
      idx_num <- which(cd$Group == paste0(tis, "_", tr))
      idx_den <- which(cd$Group == ref_lvl)

      voom_ok <- 0L; auc_ok <- 0L; flip_rows <- list()
      if (sum(flips_sig) > 0) {
        for (k in which(flips_sig)) {
          g <- rnames[k]
          vl <- unname(v_lfc[g])
          auc <- calc_wilcox_auc(norm_cnt[g, ], idx_num, idx_den)
          va <- !is.na(vl) && sign(vl) == sign(f_lfc[k])
          aa <- sign(auc - 0.5) == sign(f_lfc[k])
          if (va) voom_ok <- voom_ok + 1L
          if (aa) auc_ok <- auc_ok + 1L
          flip_rows[[length(flip_rows) + 1]] <- list(
            zotu = g, padj = unname(padj_v[k]),
            mle_lfc = unname(res_mle$log2FoldChange[k]),
            buggy_lfc = unname(b_lfc[k]), fixed_lfc = unname(f_lfc[k]),
            abs_delta = abs(unname(b_lfc[k] - f_lfc[k])),
            voom_lfc = vl, wilcoxon_auc = auc,
            voom_agrees_fixed = va, auc_agrees_fixed = aa
          )
        }
      }

      cid <- paste0(tis, "_", tr, "_vs_CTRL")
      cat(sprintf("  %-24s tested=%2d repl=%2d | DEGs(|LFC|>1,fdr<.05): bug=%2d fix=%2d | flips=%2d sig05=%2d d>=1=%2d max|d|_sig=%.4f\n",
                  cid, sum(!is.na(padj_v)), n_rep, deg_b, deg_f,
                  sum(flips_all), sum(flips_sig), sum(sig_d1), max_d_sig))
      if (print_degs && deg_b > 0) {
        for (k in deg_b_idx) {
          cat(sprintf("      DEG  %-8s padj=%.2e | lfc=%+.3f\n", rnames[k], padj_v[k], b_lfc[k]))
          deg_calls[[length(deg_calls) + 1]] <- list(contrast = cid, zotu = rnames[k], padj = unname(padj_v[k]), lfc = unname(b_lfc[k]))
        }
      }

      all_contrasts[[cid]] <- list(
        tissue = tis, treatment = tr,
        n_tested = sum(!is.na(padj_v)), n_replaced = n_rep,
        deg_buggy = deg_b, deg_fixed = deg_f,
        n_total_flips = sum(flips_all), n_sig_flips = sum(flips_sig),
        n_sig_delta_ge_1 = sum(sig_d1), max_abs_delta_sig = max_d_sig,
        max_abs_delta_all = max_d_all,
        voom_agree_fixed = sprintf("%d/%d", voom_ok, sum(flips_sig)),
        wilcox_auc_agree_fixed = sprintf("%d/%d", auc_ok, sum(flips_sig)),
        sig_flips = flip_rows
      )
    }
  }
  cat(sprintf("SUMMARY %s: n_replaced=%d (max_cooks=%.4f vs cutoff=%.4f), DEGs(pub=26): bug=%d fix=%d | total_flips=%d sig05_flips=%d sig_d>=1=%d max|d|_sig=%.4f\n",
              label, n_rep_overall, max_cooks_overall, cooks_cutoff,
              tot_deg_bug, tot_deg_fix, tot_flips_all, tot_flips_sig, tot_sig_d1, max_d_sig_overall))
  list(
    label = label, sfType = sf_type, fitType = fit_type,
    n_genes_input = nrow(count_mat),
    n_replaced = n_rep_overall,
    max_cooks = max_cooks_overall, cooks_cutoff_f99 = cooks_cutoff,
    total_deg_buggy = tot_deg_bug, total_deg_fixed = tot_deg_fix,
    total_flips = tot_flips_all, total_sig05_flips = tot_flips_sig,
    total_sig_delta_ge_1 = tot_sig_d1,
    max_abs_delta_sig = max_d_sig_overall, max_abs_delta_all = max_d_all_overall,
    deg_calls = deg_calls,
    contrasts = all_contrasts
  )
}

# 1. Primary faithful model: exact 18 Fig. 4 zOTUs (rowMeans(raw+1)>=5), +1 pseudocount, full 20-cell ~ Group, default sfType="ratio"
res_primary <- run_full_20cell(mat_plus1[keep18, , drop = FALSE], "ratio", "Primary_Full20cell_18zOTUs_plus1_ratio", print_degs = TRUE)

# 2. Sensitivity A: all 624 zOTUs + 1, full 20-cell ~ Group, default sfType="ratio" (Cook's replacement check)
cat("\n================ SensA_Full20cell_all624_plus1_ratio (rows=624, N=240, sfType=ratio) ================\n")
dds624 <- DESeqDataSetFromMatrix(countData = mat_plus1, colData = meta, design = ~ Group)
dds624 <- DESeq(dds624, sfType = "ratio", quiet = TRUE)
has_rep624 <- "replaceCounts" %in% assayNames(dds624)
n_rep624 <- if (has_rep624) sum(rowSums(counts(dds624) != counts(dds624, replaced = TRUE)) > 0) else 0L
mc624 <- max(assays(dds624)[["cooks"]], na.rm = TRUE)
ck_cut <- qf(0.99, df1 = 20, df2 = ncol(mat_plus1) - 20)
cat(sprintf("SUMMARY SensA_Full20cell_all624_plus1_ratio: replaceCounts_present=%s, n_replaced=%d (max_cooks=%.4f vs cutoff=%.4f)\n",
            has_rep624, n_rep624, mc624, ck_cut))
res_sensA <- list(label = "SensA_Full20cell_all624_plus1_ratio", n_genes_input = nrow(mat_plus1),
                  replaceCounts_present = has_rep624, n_replaced = n_rep624,
                  max_cooks = mc624, cooks_cutoff_f99 = ck_cut)

# 3. Sensitivity B: exact 18 Fig. 4 zOTUs raw counts (no +1), full 20-cell ~ Group, sfType="poscounts"
res_sensB <- run_full_20cell(mat_all[keep18, , drop = FALSE], "poscounts", "SensB_Full20cell_18zOTUs_raw_poscounts")

# 4. Sensitivity C: 15 zOTUs (rowMeans(raw)>=5) raw counts, full 20-cell ~ Group, sfType="poscounts"
res_sensC <- run_full_20cell(mat_all[keep15, , drop = FALSE], "poscounts", "SensC_Full20cell_15zOTUs_raw_poscounts")

# 5. Sensitivity D: per-tissue ~ Inj (N=60/tissue), 18 zOTUs + 1, fitType="mean" (avoids locfit vertex error on 18 rows)
cat("\n================ SensD_PerTissue_18zOTUs_plus1_mean (~ Inj, N=60/tissue) ================\n")
pt_list <- list()
pt_deg_b <- 0L; pt_deg_f <- 0L; pt_rep_tot <- 0L; pt_flips_all <- 0L; pt_flips_sig <- 0L; pt_max_d_sig <- 0
for (tis in levels(meta$Tis)) {
  idx_t <- meta$Tis == tis
  cd <- droplevels(meta[idx_t, ])
  cd$Inj <- relevel(cd$Inj, ref = "CTRL")
  dds <- DESeqDataSetFromMatrix(countData = mat_plus1[keep18, idx_t, drop = FALSE], colData = cd, design = ~ Inj)
  dds <- DESeq(dds, fitType = "mean", quiet = TRUE)
  n_rep <- if ("replaceCounts" %in% assayNames(dds)) sum(rowSums(counts(dds) != counts(dds, replaced = TRUE)) > 0) else 0L
  pt_rep_tot <- pt_rep_tot + n_rep
  dds_rep <- dds
  if (n_rep > 0) counts(dds_rep) <- counts(dds, replaced = TRUE)
  for (tr in c("CF", "VNM", "CF_VNM", "CG")) {
    cname <- paste0("Inj_", tr, "_vs_CTRL")
    res_mle <- results(dds, name = cname)
    res_bug <- lfcShrink(dds, coef = cname, type = "apeglm", quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = cname, type = "apeglm", quiet = TRUE)
    valid <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
    flips_a <- valid & sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange) & res_bug$log2FoldChange != 0 & res_fix$log2FoldChange != 0
    flips_s <- flips_a & res_mle$padj < 0.05
    md_s <- if (any(valid & res_mle$padj < 0.05)) max(abs(res_bug$log2FoldChange[valid & res_mle$padj < 0.05] - res_fix$log2FoldChange[valid & res_mle$padj < 0.05])) else 0
    deg_b <- sum(valid & res_mle$padj < 0.05 & abs(res_bug$log2FoldChange) > 1)
    deg_f <- sum(valid & res_mle$padj < 0.05 & abs(res_fix$log2FoldChange) > 1)
    pt_deg_b <- pt_deg_b + deg_b; pt_deg_f <- pt_deg_f + deg_f
    pt_flips_all <- pt_flips_all + sum(flips_a); pt_flips_sig <- pt_flips_sig + sum(flips_s)
    pt_max_d_sig <- max(pt_max_d_sig, md_s)
    cid <- paste0(tis, "_", tr, "_vs_CTRL")
    cat(sprintf("  %-24s repl=%2d | DEGs: bug=%2d fix=%2d | flips=%2d sig05=%2d max|d|_sig=%.4f\n",
                cid, n_rep, deg_b, deg_f, sum(flips_a), sum(flips_s), md_s))
    pt_list[[cid]] <- list(n_replaced = n_rep, deg_buggy = deg_b, deg_fixed = deg_f,
                           n_total_flips = sum(flips_a), n_sig_flips = sum(flips_s), max_abs_delta_sig = md_s)
  }
}
cat(sprintf("SUMMARY SensD_PerTissue: sum_n_replaced=%d, DEGs(pub=26): bug=%d fix=%d | total_flips=%d sig05_flips=%d max|d|_sig=%.4f\n",
            pt_rep_tot, pt_deg_b, pt_deg_f, pt_flips_all, pt_flips_sig, pt_max_d_sig))

out_list <- list(
  primary_full20_18zotus_plus1 = res_primary,
  sensA_full20_all624_plus1 = res_sensA,
  sensB_full20_18zotus_raw_poscounts = res_sensB,
  sensC_full20_15zotus_raw_poscounts = res_sensC,
  sensD_pertissue_18zotus_plus1_mean = list(
    sum_n_replaced = pt_rep_tot, total_deg_buggy = pt_deg_b, total_deg_fixed = pt_deg_f,
    total_flips = pt_flips_all, total_sig05_flips = pt_flips_sig, max_abs_delta_sig = pt_max_d_sig,
    contrasts = pt_list
  )
)
out_json <- file.path(data_dir, "replay_PMC12018505_summary.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_list, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nSaved summary to:", out_json, "\n")
