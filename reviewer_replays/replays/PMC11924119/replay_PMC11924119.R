#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11924119)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11924119
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11924119")

calc_wilcox_auc <- function(vals_case, vals_ctrl) {
  n1 <- length(vals_case)
  n0 <- length(vals_ctrl)
  r <- rank(c(vals_case, vals_ctrl))
  u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
  u / (n1 * n0)
}

# Load TCGA-COAD miRNA counts from GDC
mir_df <- read.delim(file.path(data_dir, "tcga_coad_mirna_counts.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
mir_ids <- mir_df[[1]]
mir_mat <- as.matrix(mir_df[, -1])
rownames(mir_mat) <- mir_ids
storage.mode(mir_mat) <- "integer"
mir_meta <- fromJSON(file.path(data_dir, "gdc_coad_mirna_meta.json"))
mir_meta$col_id <- paste0(mir_meta$sample_id, "__", substr(mir_meta$file_id, 1, 8))
mir_meta <- mir_meta[match(colnames(mir_mat), mir_meta$col_id), ]

cat("miRNA sample_type counts:\n")
print(table(mir_meta$sample_type))

# Keep Primary Tumor only (01A/01B), deduplicate by patient_id (case_id) keeping first/01A
pt_idx <- which(mir_meta$sample_type == "Primary Tumor")
mir_meta_pt <- mir_meta[pt_idx, ]
mir_meta_pt <- mir_meta_pt[order(mir_meta_pt$sample_id), ]
mir_meta_pt <- mir_meta_pt[!duplicated(mir_meta_pt$case_id), ]
mir_mat_pt <- mir_mat[, mir_meta_pt$col_id]
colnames(mir_mat_pt) <- mir_meta_pt$case_id
cat("Unique Primary Tumor miRNA patients:", ncol(mir_mat_pt), "\n")

# Load local TCGA-COAD RNA-seq (COAD_clean.rds) to compute voom-normalized CD8A
coad <- readRDS(file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "COAD_clean.rds"))
rna_meta <- coad$sample_meta
rna_pt_mask <- rna_meta$sample_type_code == "01"
rna_meta_pt <- rna_meta[rna_pt_mask, ]
rna_mat_pt <- coad$counts[, rna_pt_mask]
# Deduplicate by patient_id
keep_u <- !duplicated(rna_meta_pt$patient_id)
rna_meta_pt <- rna_meta_pt[keep_u, ]
rna_mat_pt <- rna_mat_pt[, keep_u]
colnames(rna_mat_pt) <- rna_meta_pt$patient_id

# Intersect patients present in both RNA-seq and miRNA-seq
common_pts <- intersect(colnames(rna_mat_pt), colnames(mir_mat_pt))
cat("Matched Primary Tumor patients (RNA-seq & miRNA-seq):", length(common_pts), "\n")

rna_sub <- rna_mat_pt[, common_pts]
mir_sub <- mir_mat_pt[, common_pts]

# Compute voom-normalized RNA-seq as specified in Methods:
# "TCGA-COAD tumor samples were categorized into CD8A-high and CD8A-low subgroups
#  at the median expression value of CD8A within the voom-normalized RNAseq data."
cd8a_row <- which(coad$gene_info$gene_name == "CD8A")[1]
cat("CD8A row index:", cd8a_row, "ID:", coad$gene_info$gene_id[cd8a_row], "\n")
dge <- DGEList(counts = rna_sub)
dge <- calcNormFactors(dge)
v_rna <- voom(dge, plot = FALSE)
cd8a_expr <- v_rna$E[cd8a_row, ]
cd8a_med <- median(cd8a_expr)
cd8a_grp <- factor(ifelse(cd8a_expr >= cd8a_med, "CD8A_high", "CD8A_low"), levels = c("CD8A_low", "CD8A_high"))
cat("CD8A median (voom):", cd8a_med, "\n")
print(table(cd8a_grp))

coldata <- data.frame(patient = common_pts, group = cd8a_grp, row.names = common_pts)

run_mirna_audit <- function(counts_m, cd, label, min_samples_expr = 10) {
  cat("\n====================================================\n")
  cat("Audit:", label, "\n")
  # Paper Methods: "after removing miRNAs that were expressed in less than 10 samples"
  keep <- rowSums(counts_m > 0) >= min_samples_expr
  counts_f <- counts_m[keep, ]
  cat("Features after filter (expressed in >=", min_samples_expr, "samples):", nrow(counts_f), "of", nrow(counts_m), "\n")

  dds <- DESeqDataSetFromMatrix(countData = counts_f, colData = cd, design = ~ group)
  dds <- DESeq(dds)
  cat("sum(dds$replaceable):", sum(dds$replaceable), "\n")
  replaced_genes <- rownames(dds)[!is.na(mcols(dds)$replace) & mcols(dds)$replace]
  cat("n_replaced:", length(replaced_genes), "\n")

  coef_name <- "group_CD8A_high_vs_CD8A_low"
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE))
  res_mle <- results(dds, name = coef_name)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE))

  mm <- model.matrix(~ group, data = cd)
  v <- voom(counts(dds), mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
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

  n_tested <- sum(!is.na(df$padj))
  n_replaced <- sum(df$is_replaced)
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig05)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1.0)
  n_sig_delta_ge_05 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 0.5)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  cat(sprintf("n_tested=%d | n_sig05=%d | n_replaced=%d | total_flips=%d | sig05_flips=%d | sig_delta>=1=%d | max_delta_sig=%.4f | max_delta_all=%.4f\n",
              n_tested, sum(df$sig05), n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))

  # Check headline miR-155
  cat("\nHeadline hsa-mir-155:\n")
  print(df[grep("mir-155", df$gene, ignore.case = TRUE), c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "is_replaced")])

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    case_mask <- cd$group == "CD8A_high"
    ctrl_mask <- cd$group == "CD8A_low"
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
    cat("\n--- SIGNIFICANT (padj < 0.05) SIGN FLIPS ---\n")
    print(sig_flips_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc", "voom_agrees_fixed", "auc_agrees_fixed", "n_samples_replaced")])
  } else if (nrow(top_shifts_df) > 0) {
    cat("\n--- TOP SIGNIFICANT REPLACED SHIFTS ---\n")
    print(head(top_shifts_df[, c("gene", "buggy_lfc", "fixed_lfc", "mle_lfc", "padj", "delta_lfc", "voom_lfc", "wilcox_auc")], 10))
  }

  list(
    label = label,
    n_patients = nrow(cd),
    n_high = sum(cd$group == "CD8A_high"),
    n_low = sum(cd$group == "CD8A_low"),
    n_genes_tested = n_tested,
    n_sig05 = sum(df$sig05),
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    n_sig_delta_ge_05 = n_sig_delta_ge_05,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$voom_agrees_fixed) else NA,
    auc_agreement_sig_flips = if (nrow(sig_flips_df) > 0) mean(sig_flips_df$auc_agrees_fixed) else NA,
    sig_flips = sig_flips_df,
    top_sig_shifts = top_shifts_df
  )
}

res_mirna <- run_mirna_audit(mir_sub, coldata, "TCGA_COAD_miRNA_CD8A_high_vs_low_COAD_clean", min_samples_expr = 10)

# Also check raw TCGA_COAD_counts.rds if present for sensitivity (all GDC primary tumors)
raw_rds <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "TCGA_COAD_counts.rds")
res_mirna_raw <- NULL
if (file.exists(raw_rds)) {
  se <- readRDS(raw_rds)
  if (is.list(se) && "counts" %in% names(se)) {
    bc <- colnames(se$counts)
    st <- substr(bc, 14, 15)
    pt_mask <- st == "01"
    bc_pt <- bc[pt_mask]
    pts <- substr(bc_pt, 1, 12)
    keep_u2 <- !duplicated(pts)
    bc_pt <- bc_pt[keep_u2]; pts <- pts[keep_u2]
    mat2 <- se$counts[, bc_pt]
    colnames(mat2) <- pts
    common2 <- intersect(pts, colnames(mir_mat_pt))
    cat("\nRaw TCGA_COAD_counts.rds matched Primary Tumor patients:", length(common2), "\n")
    rd <- as.data.frame(se$gene_info)
    gcol <- intersect(c("gene_name", "external_gene_name", "symbol"), colnames(rd))[1]
    cd8a_r2 <- which(rd[[gcol]] == "CD8A")[1]
    dge2 <- calcNormFactors(DGEList(counts = mat2[, common2]))
    v2 <- voom(dge2, plot = FALSE)
    c2_expr <- v2$E[cd8a_r2, ]
    c2_grp <- factor(ifelse(c2_expr >= median(c2_expr), "CD8A_high", "CD8A_low"), levels = c("CD8A_low", "CD8A_high"))
    cd2 <- data.frame(patient = common2, group = c2_grp, row.names = common2)
    res_mirna_raw <- run_mirna_audit(mir_mat_pt[, common2], cd2, "TCGA_COAD_miRNA_CD8A_high_vs_low_TCGA_raw", min_samples_expr = 10)
  }
}

write_json(list(pmcid = "PMC11924119", mirna_clean = res_mirna, mirna_raw = res_mirna_raw),
           file.path(data_dir, "replay_PMC11924119_results.json"),
           auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC11924119_results.json\n")
