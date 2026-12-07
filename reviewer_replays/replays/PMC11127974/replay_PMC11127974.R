#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11127974)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11127974
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(readxl)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11127974")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11127974", "replay_PMC11127974.json")

cat("=== PMC11127974 Replay (Wang et al. GSE115650 FSHD groups vs Control) ===\n")

# Load biopsy.dds for exact Wang et al. group assignments
rda_path <- file.path(data_dir, "GSE115650_biopsy.dds.rda")
if (!file.exists(rda_path)) {
  system(paste("gunzip -c", shQuote(file.path(data_dir, "GSE115650_biopsy.dds.rda.gz")), ">", shQuote(rda_path)))
}
objs <- load(rda_path)
dds_orig <- get(objs[1])
cd_orig <- as.data.frame(colData(dds_orig))
cat("Loaded biopsy.dds:", nrow(dds_orig), "x", ncol(dds_orig), "\n")
print(table(cd_orig$group))

# Load raw integer counts CSV from GEO
cts_df <- read.csv(gzfile(file.path(data_dir, "GSE115650_biopsy_genecounts.csv.gz")), row.names = 1, check.names = FALSE)
cts_mat <- as.matrix(cts_df)
storage.mode(cts_mat) <- "integer"
cat("Loaded genecounts CSV:", nrow(cts_mat), "x", ncol(cts_mat), "\n")
stopifnot(all(rownames(cd_orig) %in% colnames(cts_mat)))
cts_mat <- cts_mat[, rownames(cd_orig)]
# Strip Ensembl version suffix for matching with published Supplementary Data 1 Sheet 8_a/b/c
ens_clean <- sub("\\..*$", "", rownames(cts_mat))
# Check uniqueness
if (any(duplicated(ens_clean))) {
  cat("Duplicate clean ENSEMBL IDs:", sum(duplicated(ens_clean)), "— summing duplicates\n")
  cts_mat <- rowsum(cts_mat, group = ens_clean)
  storage.mode(cts_mat) <- "integer"
} else {
  rownames(cts_mat) <- ens_clean
}

# Load published Sheet 8_a (group2), Sheet 8_b (group3), Sheet 8_c (group4)
xl_path <- file.path(data_dir, "42003_2024_6325_MOESM4_ESM.xlsx")
read_pub_sheet <- function(sh_name) {
  df <- as.data.frame(read_excel(xl_path, sheet = sh_name, skip = 1))
  colnames(df) <- c("gene_name", "ensembl", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")[seq_len(ncol(df))]
  df$baseMean <- suppressWarnings(as.numeric(df$baseMean))
  df$log2FoldChange <- suppressWarnings(as.numeric(df$log2FoldChange))
  df$lfcSE <- suppressWarnings(as.numeric(df$lfcSE))
  df$pvalue <- suppressWarnings(as.numeric(df$pvalue))
  df$padj <- suppressWarnings(as.numeric(df$padj))
  df$ensembl_clean <- sub("\\..*$", "", as.character(df$ensembl))
  df
}

pub_sheets <- list(
  Group2_vs_Control = read_pub_sheet("Sheet 8_a"),
  Group3_vs_Control = read_pub_sheet("Sheet 8_b"),
  Group4_vs_Control = read_pub_sheet("Sheet 8_c")
)
for (nm in names(pub_sheets)) {
  cat(sprintf("Published %s: %d rows, %d with padj<0.05\n", nm, nrow(pub_sheets[[nm]]), sum(pub_sheets[[nm]]$padj < 0.05, na.rm = TRUE)))
}

wilcox_auc_sign <- function(norm_mat, grp_vec, case_lvl, ctrl_lvl, genes) {
  idx_case <- which(grp_vec == case_lvl)
  idx_ctrl <- which(grp_vec == ctrl_lvl)
  n1 <- length(idx_case); n0 <- length(idx_ctrl)
  aucs <- sapply(genes, function(g) {
    x <- norm_mat[g, idx_case]
    y <- norm_mat[g, idx_ctrl]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
  list(auc = aucs, sign = ifelse(aucs > 0.5, 1, ifelse(aucs < 0.5, -1, 0)))
}

run_contrast <- function(label, sub_cts, sub_cd, case_lvl, ctrl_lvl, pub_df = NULL, filter_mode = "rowSums>=10") {
  cat("\n--- Running:", label, "(", case_lvl, "vs", ctrl_lvl, ") [", filter_mode, "] ---\n")
  sub_cd$group_bin <- factor(sub_cd$group, levels = c(ctrl_lvl, case_lvl))
  if (filter_mode == "rowSums>=10") {
    keep <- rowSums(sub_cts) >= 10
  } else if (filter_mode == "rowSums>0") {
    keep <- rowSums(sub_cts) > 0
  } else if (filter_mode == "pub_genes" && !is.null(pub_df)) {
    keep <- rownames(sub_cts) %in% pub_df$ensembl_clean & rowSums(sub_cts) > 0
  } else {
    keep <- rowSums(sub_cts) >= 10
  }
  sub_cts <- sub_cts[keep, , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = sub_cts, colData = sub_cd, design = ~ group_bin)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- resultsNames(dds)[2]
  res_unshrunk <- results(dds, name = coef_name)

  # Buggy default lfcShrink (reads original unreplaced counts(dds))
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Fixed lfcShrink (replaces counts with Cook's-replaced counts)
  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- if (!is.null(mcols(dds)$replace)) mcols(dds)$replace else rep(FALSE, nrow(dds))
  n_tested <- sum(!is.na(res_unshrunk$pvalue))
  n_replaced <- sum(replaced_flag, na.rm = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    baseMean = res_unshrunk$baseMean,
    wald_lfc = res_unshrunk$log2FoldChange,
    wald_stat = res_unshrunk$stat,
    pvalue = res_unshrunk$pvalue,
    padj = res_unshrunk$padj,
    buggy_lfc = res_buggy$log2FoldChange,
    fixed_lfc = res_fixed$log2FoldChange,
    replaced = replaced_flag,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc) & (sign(df$buggy_lfc) != sign(df$fixed_lfc)) & (df$buggy_lfc != 0) & (df$fixed_lfc != 0)
  df$sig05 <- !is.na(df$padj) & df$padj < 0.05
  df$sig_flip <- df$sig05 & df$flip

  n_total_flips <- sum(df$flip)
  n_sig_flips <- sum(df$sig_flip)
  n_sig_delta_ge_1 <- sum(df$sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1)
  max_abs_delta_sig <- if (any(df$sig05 & !is.na(df$abs_delta))) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(!is.na(df$abs_delta))) max(df$abs_delta, na.rm = TRUE) else 0

  # Orthogonal validation: limma-voom + Wilcoxon AUC on counts(dds, normalized=TRUE)
  voom_agree_fixed <- NA_integer_; voom_agree_buggy <- NA_integer_; voom_n <- 0L
  wilcox_agree_fixed <- NA_integer_; wilcox_agree_buggy <- NA_integer_; wilcox_n <- 0L
  top_flips <- list()

  dge <- DGEList(counts = sub_cts)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(~ group_bin, data = sub_cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, des_mat))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  df$voom_lfc <- tt[df$gene, "logFC"]

  norm_mat <- counts(dds, normalized = TRUE)

  if (n_sig_flips > 0) {
    sf <- df[df$sig_flip, , drop = FALSE]
    sf <- sf[order(-sf$abs_delta), , drop = FALSE]
    w <- wilcox_auc_sign(norm_mat, as.character(sub_cd$group), case_lvl, ctrl_lvl, sf$gene)
    sf$wilcox_auc <- w$auc
    sf$wilcox_sign <- w$sign
    voom_n <- nrow(sf)
    voom_agree_fixed <- sum(sign(sf$voom_lfc) == sign(sf$fixed_lfc), na.rm = TRUE)
    voom_agree_buggy <- sum(sign(sf$voom_lfc) == sign(sf$buggy_lfc), na.rm = TRUE)
    wilcox_n <- nrow(sf)
    wilcox_agree_fixed <- sum(sf$wilcox_sign == sign(sf$fixed_lfc), na.rm = TRUE)
    wilcox_agree_buggy <- sum(sf$wilcox_sign == sign(sf$buggy_lfc), na.rm = TRUE)

    # Merge published values if available
    if (!is.null(pub_df)) {
      m_idx <- match(sf$gene, pub_df$ensembl_clean)
      sf$pub_gene_name <- pub_df$gene_name[m_idx]
      sf$pub_lfc <- pub_df$log2FoldChange[m_idx]
      sf$pub_padj <- pub_df$padj[m_idx]
    }
    top_n <- min(15, nrow(sf))
    for (k in seq_len(top_n)) {
      row_k <- sf[k, ]
      entry <- list(
        gene = row_k$gene,
        gene_name = if (!is.null(pub_df)) row_k$pub_gene_name else NA_character_,
        baseMean = round(row_k$baseMean, 2),
        wald_lfc = round(row_k$wald_lfc, 4),
        wald_stat = round(row_k$wald_stat, 4),
        padj = signif(row_k$padj, 6),
        buggy_lfc = signif(row_k$buggy_lfc, 6),
        fixed_lfc = signif(row_k$fixed_lfc, 6),
        abs_delta = signif(row_k$abs_delta, 6),
        voom_lfc = round(row_k$voom_lfc, 4),
        wilcox_auc = round(row_k$wilcox_auc, 4)
      )
      if (!is.null(pub_df)) {
        entry$pub_lfc <- round(row_k$pub_lfc, 4)
        entry$pub_padj <- signif(row_k$pub_padj, 4)
      }
      top_flips[[k]] <- entry
    }
  }

  # Published comparison summary
  pub_comp <- NULL
  if (!is.null(pub_df)) {
    common <- intersect(df$gene, pub_df$ensembl_clean)
    d1 <- df[match(common, df$gene), ]
    p1 <- pub_df[match(common, pub_df$ensembl_clean), ]
    ok <- !is.na(d1$buggy_lfc) & !is.na(d1$fixed_lfc) & !is.na(p1$log2FoldChange)
    rep_ok <- ok & d1$replaced
    sf_ok <- ok & d1$sig_flip
    pub_comp <- list(
      n_pub_rows = nrow(pub_df),
      n_overlap_genes = length(common),
      spearman_all_buggy = if (sum(ok) > 10) round(cor(p1$log2FoldChange[ok], d1$buggy_lfc[ok], method = "spearman"), 5) else NA,
      spearman_all_fixed = if (sum(ok) > 10) round(cor(p1$log2FoldChange[ok], d1$fixed_lfc[ok], method = "spearman"), 5) else NA,
      spearman_replaced_buggy = if (sum(rep_ok) >= 5) round(cor(p1$log2FoldChange[rep_ok], d1$buggy_lfc[rep_ok], method = "spearman"), 5) else NA,
      spearman_replaced_fixed = if (sum(rep_ok) >= 5) round(cor(p1$log2FoldChange[rep_ok], d1$fixed_lfc[rep_ok], method = "spearman"), 5) else NA,
      median_abs_diff_replaced_buggy = if (sum(rep_ok) >= 1) round(median(abs(p1$log2FoldChange[rep_ok] - d1$buggy_lfc[rep_ok])), 4) else NA,
      median_abs_diff_replaced_fixed = if (sum(rep_ok) >= 1) round(median(abs(p1$log2FoldChange[rep_ok] - d1$fixed_lfc[rep_ok])), 4) else NA,
      n_sig_flips_in_pub = sum(sf_ok),
      pub_matches_buggy_sign_on_sig_flips = if (sum(sf_ok) > 0) sum(sign(p1$log2FoldChange[sf_ok]) == sign(d1$buggy_lfc[sf_ok])) else 0L,
      pub_matches_fixed_sign_on_sig_flips = if (sum(sf_ok) > 0) sum(sign(p1$log2FoldChange[sf_ok]) == sign(d1$fixed_lfc[sf_ok])) else 0L
    )
    cat(sprintf("  Pub overlap=%d | Replaced Spearman: buggy=%.4f vs fixed=%.4f | sig_flips in pub=%d (pub matches buggy=%d, fixed=%d)\n",
                pub_comp$n_overlap_genes,
                ifelse(is.na(pub_comp$spearman_replaced_buggy), NA, pub_comp$spearman_replaced_buggy),
                ifelse(is.na(pub_comp$spearman_replaced_fixed), NA, pub_comp$spearman_replaced_fixed),
                pub_comp$n_sig_flips_in_pub,
                pub_comp$pub_matches_buggy_sign_on_sig_flips,
                pub_comp$pub_matches_fixed_sign_on_sig_flips))
  }

  cat(sprintf("  tested=%d, replaced=%d, total_flips=%d, sig05_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%s/%d, wilcox=%s/%d\n",
              n_tested, n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig,
              as.character(voom_agree_fixed), voom_n, as.character(wilcox_agree_fixed), wilcox_n))

  list(
    label = label,
    case_group = case_lvl,
    ctrl_group = ctrl_lvl,
    n_case = sum(sub_cd$group == case_lvl),
    n_ctrl = sum(sub_cd$group == ctrl_lvl),
    filter_mode = filter_mode,
    n_genes_input = nrow(sub_cts),
    n_genes_tested = n_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = round(max_abs_delta_sig, 4),
    max_abs_delta_all = round(max_abs_delta_all, 4),
    voom_agree_fixed = voom_agree_fixed,
    voom_agree_buggy = voom_agree_buggy,
    voom_n = voom_n,
    wilcox_agree_fixed = wilcox_agree_fixed,
    wilcox_agree_buggy = wilcox_agree_buggy,
    wilcox_n = wilcox_n,
    published_comparison = pub_comp,
    top_sig_flips = top_flips
  )
}

results_list <- list()

# Primary pairwise contrasts matching Sheet 8_a (Group 2), Sheet 8_b (Group 3), Sheet 8_c (Group 4)
for (spec in list(
  list(nm = "Group2_vs_Control", case = "Groupg2_FSHD", ctrl = "Groupg1_Control"),
  list(nm = "Group3_vs_Control", case = "Groupg3_FSHD", ctrl = "Groupg1_Control"),
  list(nm = "Group4_vs_Control", case = "Groupg4_FSHD", ctrl = "Groupg1_Control")
)) {
  sel <- cd_orig$group %in% c(spec$ctrl, spec$case)
  results_list[[spec$nm]] <- run_contrast(
    spec$nm,
    cts_mat[, sel, drop = FALSE],
    cd_orig[sel, , drop = FALSE],
    spec$case, spec$ctrl,
    pub_df = pub_sheets[[spec$nm]],
    filter_mode = "rowSums>=10"
  )
}

# Also test Group1_vs_Control (10 vs 9) and sensitivity on all-FSHD vs Control (34 vs 9)
sel_g1 <- cd_orig$group %in% c("Groupg1_Control", "Groupg1_FSHD")
results_list[["Group1_vs_Control"]] <- run_contrast(
  "Group1_vs_Control", cts_mat[, sel_g1, drop = FALSE], cd_orig[sel_g1, , drop = FALSE],
  "Groupg1_FSHD", "Groupg1_Control", pub_df = NULL, filter_mode = "rowSums>=10"
)

# Joint 5-group model (~ group, all 43 samples) sensitivity check for Group3_vs_Control and Group4_vs_Control
cat("\n--- Joint 5-group model (~ group, 43 samples) sensitivity ---\n")
keep_all <- rowSums(cts_mat) >= 10
cd_all <- cd_orig
cd_all$group <- relevel(factor(cd_all$group), ref = "Groupg1_Control")
dds_all <- DESeqDataSetFromMatrix(countData = cts_mat[keep_all, ], colData = cd_all, design = ~ group)
dds_all <- DESeq(dds_all, quiet = TRUE)
dds_all_rep <- dds_all
if ("replaceCounts" %in% assayNames(dds_all_rep)) {
  counts(dds_all_rep) <- counts(dds_all, replaced = TRUE)
}
joint_res <- list()
for (g_nm in c("Groupg2_FSHD", "Groupg3_FSHD", "Groupg4_FSHD")) {
  cname <- paste0("group_", g_nm, "_vs_Groupg1_Control")
  ru <- results(dds_all, name = cname)
  rb <- lfcShrink(dds_all, coef = cname, type = "apeglm", quiet = TRUE)
  rf <- lfcShrink(dds_all_rep, coef = cname, type = "apeglm", quiet = TRUE)
  fl <- !is.na(rb$log2FoldChange) & !is.na(rf$log2FoldChange) & (sign(rb$log2FoldChange) != sign(rf$log2FoldChange)) & rb$log2FoldChange != 0 & rf$log2FoldChange != 0
  sf <- fl & !is.na(ru$padj) & ru$padj < 0.05
  ad <- abs(rf$log2FoldChange - rb$log2FoldChange)
  joint_res[[g_nm]] <- list(
    n_replaced = sum(mcols(dds_all)$replace, na.rm = TRUE),
    n_total_flips = sum(fl),
    n_sig_flips = sum(sf),
    n_sig_delta_ge_1 = sum(!is.na(ru$padj) & ru$padj < 0.05 & !is.na(ad) & ad >= 1),
    max_abs_delta_sig = round(max(ad[!is.na(ru$padj) & ru$padj < 0.05], na.rm = TRUE), 4)
  )
  cat(sprintf("  Joint %s: replaced=%d, total_flips=%d, sig05_flips=%d, max_abs_delta_sig=%.4f\n",
              g_nm, joint_res[[g_nm]]$n_replaced, joint_res[[g_nm]]$n_total_flips, joint_res[[g_nm]]$n_sig_flips, joint_res[[g_nm]]$max_abs_delta_sig))
}

out_obj <- list(
  pmcid = "PMC11127974",
  dataset = "GSE115650 (Wang et al. MRI-informed FSHD skeletal muscle RNA-seq)",
  pairwise_contrasts = results_list,
  joint_5group_sensitivity = joint_res
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, na = "null", digits = 8)
cat("\nWrote JSON:", out_json, "\n")
