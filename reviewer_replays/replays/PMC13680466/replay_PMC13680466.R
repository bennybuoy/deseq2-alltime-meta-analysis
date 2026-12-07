#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13680466)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13680466
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13680466")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

run_apeglm_audit <- function(dds, coef_name, case_mask, ctrl_mask, label, pub_csv = NULL) {
  cat("\n====================================================\n")
  cat("Contrast:", label, "| n_genes:", nrow(dds), "| n_samples:", ncol(dds), "\n")
  cat("sum(dds$replaceable):", sum(dds$replaceable), "\n")
  replaced_genes <- rownames(dds)[!is.na(mcols(dds)$replace) & mcols(dds)$replace]
  cat("n_replaced:", length(replaced_genes), "\n")

  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", lfcThreshold = 0, quiet = TRUE))
  res_mle <- results(dds, name = coef_name)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", lfcThreshold = 0, quiet = TRUE))

  mm <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  col_idx <- which(colnames(mm) == coef_name)
  if (length(col_idx) == 0) col_idx <- 2
  voom_tt <- topTable(fit, coef = col_idx, number = Inf, sort.by = "none")
  norm_counts <- counts(dds, normalized = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_bug$baseMean,
    mle_lfc = res_mle$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    is_replaced = rownames(dds) %in% replaced_genes,
    voom_lfc = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$sign_flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) &
    (sign(df$buggy_lfc) != sign(df$fixed_lfc)) &
    (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$sig_pub <- df$sig05 & (abs(df$buggy_lfc) > 0.25 | abs(df$fixed_lfc) > 0.25)

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_pub_flips <- sum(df$sign_flip & df$sig_pub)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  n_sig_delta_ge_05 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 0.5)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | pub_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              n_tested, n_replaced, n_total_flips, n_sig_flips, n_pub_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene, function(g) {
      calc_wilcox_auc(norm_counts[g, case_mask], norm_counts[g, ctrl_mask])
    })
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$auc_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    raw_c <- counts(dds, replaced = FALSE)
    rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
    sub_df$n_samples_replaced <- sapply(sub_df$gene, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- add_details(df[df$sign_flip & df$sig05, ][order(-df$abs_delta[df$sign_flip & df$sig05]), ])
  top_shifts_df <- add_details(head(df[df$sig05 & df$is_replaced, ][order(-df$abs_delta[df$sig05 & df$is_replaced]), ], 15))

  if (nrow(sig_flips_df) > 0) {
    cat("--- SIGNIFICANT (padj < 0.05) SIGN FLIPS ---\n")
    print(sig_flips_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed")])
  } else if (nrow(top_shifts_df) > 0) {
    cat("--- TOP SIGNIFICANT REPLACED SHIFTS ---\n")
    print(head(top_shifts_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc")], 8))
  }

  # Match against published CSV if provided
  pub_match <- NULL
  if (!is.null(pub_csv) && file.exists(pub_csv)) {
    pub <- read.csv(pub_csv, stringsAsFactors = FALSE)
    gcol <- intersect(c("gene", "gene_id", "X", "Gene"), colnames(pub))[1]
    lcol <- intersect(c("log2FoldChange", "lfc"), colnames(pub))[1]
    if (!is.na(gcol) && !is.na(lcol)) {
      m <- merge(df, pub, by.x = "gene", by.y = gcol, suffixes = c("", "_pub"))
      pub_lfc <- m[[paste0(lcol, "_pub")]]
      if (is.null(pub_lfc)) pub_lfc <- m[[lcol]]
      max_diff_bug <- max(abs(m$buggy_lfc - pub_lfc), na.rm = TRUE)
      med_diff_bug <- median(abs(m$buggy_lfc - pub_lfc), na.rm = TRUE)
      max_diff_fix <- max(abs(m$fixed_lfc - pub_lfc), na.rm = TRUE)
      cat(sprintf("Published match (%s): n_overlap=%d | median|bug-pub|=%.6f | max|bug-pub|=%.6f | max|fix-pub|=%.6f\n",
                  basename(pub_csv), nrow(m), med_diff_bug, max_diff_bug, max_diff_fix))
      flips_in_pub <- intersect(sig_flips_df$gene, pub[[gcol]])
      shifts_in_pub <- intersect(top_shifts_df$gene[top_shifts_df$abs_delta >= 0.5], pub[[gcol]])
      cat("Sig flips in published table:", length(flips_in_pub), paste(flips_in_pub, collapse=", "), "\n")
      pub_match <- list(
        file = basename(pub_csv),
        n_overlap = nrow(m),
        median_abs_diff_bug = med_diff_bug,
        max_abs_diff_bug = max_diff_bug,
        max_abs_diff_fix = max_diff_fix,
        sig_flips_in_pub = flips_in_pub,
        sig_shifts_ge05_in_pub = shifts_in_pub
      )
    }
  }

  list(
    label = label,
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_pub_flips = n_pub_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    n_sig_delta_ge_05 = n_sig_delta_ge_05,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$voom_agrees_fixed) else NA,
    auc_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$auc_agrees_fixed) else NA,
    pub_match = pub_match,
    sig_flips = sig_flips_df,
    top_sig_shifts = top_shifts_df
  )
}

results_all <- list()

# ==========================================================
# PART A: Life stages (Agambiae_Brain_Atlas_life_stages.Rmd)
# ==========================================================
countData_ls <- read.csv(file.path(data_dir, "Ag_bulk_mating_matrix.csv"), header = TRUE, sep = ",", row.names = 1, check.names = FALSE)
metaData_ls <- read.csv(file.path(data_dir, "Ag_bulk_mating_meta.csv"), header = TRUE, sep = ",")
cat("Life stages meta table:\n")
print(table(metaData_ls$mating.status, metaData_ls$blood.feeding.status))

# 1. Mating: mated vs virgin (Non_blood.fed)
countData_m <- countData_ls[, c(grep("virgin", names(countData_ls)), grep("mated", names(countData_ls)))]
metaData_m <- subset(metaData_ls, blood.feeding.status %in% "Non_blood.fed")
metaData_m <- metaData_m[order(metaData_m$mating.status, decreasing = TRUE), ]
# verify alignment
stopifnot(all(rownames(metaData_m) == colnames(countData_m)))

dds.m <- DESeqDataSetFromMatrix(countData = countData_m, colData = metaData_m, design = ~ mating.status)
dds.m <- dds.m[rowSums(counts(dds.m) >= 10) >= 3, ]
dds.m$group <- factor(paste0(dds.m$mating.status, dds.m$blood.feeding.status))
design(dds.m) <- ~ group
dds.m$group <- relevel(dds.m$group, "virginNon_blood.fed")
dds.m <- DESeq(dds.m)

results_all[["life_stages_Mated_vs_Virgin"]] <- run_apeglm_audit(
  dds.m, "group_matedNon_blood.fed_vs_virginNon_blood.fed",
  dds.m$group == "matedNon_blood.fed", dds.m$group == "virginNon_blood.fed",
  "LifeStages_Mated_vs_Virgin",
  pub_csv = file.path(data_dir, "DE_MVall.csv")
)

# 2. Blood-feeding: Blood.fed vs Non_blood.fed (mated)
countData_bf <- countData_ls[, c(grep("mated", names(countData_ls)), grep("BF", names(countData_ls)))]
metaData_bf <- subset(metaData_ls, mating.status %in% "mated")
metaData_bf <- metaData_bf[order(metaData_bf$blood.feeding.status, decreasing = TRUE), ]
stopifnot(all(rownames(metaData_bf) == colnames(countData_bf)))

dds.bf <- DESeqDataSetFromMatrix(countData = countData_bf, colData = metaData_bf, design = ~ blood.feeding.status)
dds.bf <- dds.bf[rowSums(counts(dds.bf) >= 10) >= 3, ]
dds.bf$group <- factor(paste0(dds.bf$mating.status, dds.bf$blood.feeding.status))
design(dds.bf) <- ~ group
dds.bf$group <- relevel(dds.bf$group, "matedNon_blood.fed")
dds.bf <- DESeq(dds.bf)

results_all[["life_stages_BloodFed_vs_Mated"]] <- run_apeglm_audit(
  dds.bf, "group_matedBlood.fed_vs_matedNon_blood.fed",
  dds.bf$group == "matedBlood.fed", dds.bf$group == "matedNon_blood.fed",
  "LifeStages_BloodFed_vs_Mated",
  pub_csv = file.path(data_dir, "DE_BFMall.csv")
)

# ==========================================================
# PART B: Infection & Aging (Agambiae_Brain_Atlas_infection_age.Rmd)
# ==========================================================
countData_inf <- read.table(file.path(data_dir, "Ag_bulk_infections_matrix_corrected.csv"), sep = ",", row.names = 1, header = TRUE)
metaData_inf <- read.table(file.path(data_dir, "Ag_infections_phenofile_corrected.csv"), sep = ",", header = TRUE)
cat("\nInfection meta table (sample_type x infection_stage x batch):\n")
print(table(metaData_inf$sample_type, metaData_inf$infection_stage, metaData_inf$batch))
stopifnot(all(metaData_inf$sample_name == colnames(countData_inf)))

# 3. Aging (all samples, ~ infection_stage: sporozoite vs oocyst)
dds.aging <- DESeqDataSetFromMatrix(countData = countData_inf, colData = metaData_inf, design = ~ infection_stage)
dds.aging <- dds.aging[rowSums(counts(dds.aging) >= 10) >= 3, ]
dds.aging$infection_stage <- relevel(factor(dds.aging$infection_stage), ref = "oocyst")
dds.aging <- DESeq(dds.aging)

results_all[["infection_Aging_Sporozoite_vs_Oocyst"]] <- run_apeglm_audit(
  dds.aging, "infection_stage_sporozoite_vs_oocyst",
  dds.aging$infection_stage == "sporozoite", dds.aging$infection_stage == "oocyst",
  "Infection_Aging_Sporozoite_vs_Oocyst",
  pub_csv = file.path(data_dir, "aging_genes.csv")
)

# 4. All samples pooled: ~ group (testoocyst vs controloocyst)
dds.ooall <- DESeqDataSetFromMatrix(countData = countData_inf, colData = metaData_inf, design = ~ sample_type)
dds.ooall$sample_type <- relevel(factor(dds.ooall$sample_type), ref = "control")
dds.ooall$group <- relevel(factor(paste0(dds.ooall$sample_type, dds.ooall$infection_stage)), ref = "controloocyst")
design(dds.ooall) <- ~ group
dds.ooall <- dds.ooall[rowSums(counts(dds.ooall) >= 10) >= 3, ]
dds.ooall <- DESeq(dds.ooall)

results_all[["infection_Oocyst_AllBatches_Pooled"]] <- run_apeglm_audit(
  dds.ooall, "group_testoocyst_vs_controloocyst",
  dds.ooall$group == "testoocyst", dds.ooall$group == "controloocyst",
  "Infection_Oocyst_AllBatches_Pooled"
)

# 5. All samples pooled: ~ group (testsporozoite vs controlsporozoite)
dds.spzref <- DESeqDataSetFromMatrix(countData = countData_inf, colData = metaData_inf, design = ~ sample_type)
dds.spzref$sample_type <- relevel(factor(dds.spzref$sample_type), ref = "control")
dds.spzref$group <- relevel(factor(paste0(dds.spzref$sample_type, dds.spzref$infection_stage)), ref = "controlsporozoite")
design(dds.spzref) <- ~ group
dds.spzref <- dds.spzref[rowSums(counts(dds.spzref) >= 10) >= 3, ]
dds.spzref <- DESeq(dds.spzref)

results_all[["infection_Sporozoite_AllBatches_Pooled"]] <- run_apeglm_audit(
  dds.spzref, "group_testsporozoite_vs_controlsporozoite",
  dds.spzref$group == "testsporozoite", dds.spzref$group == "controlsporozoite",
  "Infection_Sporozoite_AllBatches_Pooled"
)

# 6. Per-stage: Oocyst solo & Sporozoite solo
for (stg in c("oocy", "sporo")) {
  sub_c <- countData_inf[, grep(stg, colnames(countData_inf))]
  sub_m <- metaData_inf[metaData_inf$sample_name %in% colnames(sub_c), ]
  dds_s <- DESeqDataSetFromMatrix(countData = sub_c, colData = sub_m, design = ~ sample_type)
  dds_s$sample_type <- relevel(factor(dds_s$sample_type), ref = "control")
  dds_s <- dds_s[rowSums(counts(dds_s) >= 10) >= 3, ]
  dds_s <- DESeq(dds_s)
  lbl <- ifelse(stg == "oocy", "infection_Oocyst_Solo", "infection_Sporozoite_Solo")
  results_all[[lbl]] <- run_apeglm_audit(
    dds_s, "sample_type_test_vs_control",
    dds_s$sample_type == "test", dds_s$sample_type == "control",
    lbl
  )
}

# 7. Per-batch: oocy1, oocy2, sporo1, sporo2
for (b in c("oocy1", "oocy2", "sporo1", "sporo2")) {
  sub_c <- countData_inf[, grep(b, colnames(countData_inf))]
  sub_m <- metaData_inf[metaData_inf$sample_name %in% colnames(sub_c), ]
  dds_b <- DESeqDataSetFromMatrix(countData = sub_c, colData = sub_m, design = ~ sample_type)
  dds_b$sample_type <- relevel(factor(dds_b$sample_type), ref = "control")
  dds_b <- dds_b[rowSums(counts(dds_b) >= 10) >= 3, ]
  dds_b <- DESeq(dds_b)
  lbl <- paste0("infection_Batch_", b)
  results_all[[lbl]] <- run_apeglm_audit(
    dds_b, "sample_type_test_vs_control",
    dds_b$sample_type == "test", dds_b$sample_type == "control",
    lbl
  )
}

write_json(list(pmcid = "PMC13680466", contrasts = results_all),
           file.path(data_dir, "replay_PMC13680466_results.json"),
           auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC13680466_results.json\n")
