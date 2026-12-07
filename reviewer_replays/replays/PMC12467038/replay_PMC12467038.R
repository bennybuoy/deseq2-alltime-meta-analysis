#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12467038)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12467038
# ---------------------------------------------------------------------------
# Standalone replay for PMC12467038 (Biology, 2025; DOI: 10.3390/biology14091280)
# Paper: "Ferroptosis-Linked Six-Gene Panel Enables Machine Learning-Assisted Diagnosis and Therapeutic Guidance in Lung Adenocarcinoma"
# Cohort: TCGA-LUAD (primary tumor [01] vs adjacent normal [11])
# Methods:
#   - Filter: "genes with fewer than 10 reads in >=10% of samples were excluded"
#     * Standard RNA-seq interpretation (PRIMARY): retain genes with >=10 reads in >=10% of samples
#       (`rowSums(cnt >= 10) >= 0.10 * ncol(cnt)` -> 26,155 genes; protein-coding DEGs match published 4,686 [2,597 up, 2,089 down],
#       whereas strict literal >90% filter yields only 3,206 total DEGs even before HGNC mapping).
#     * Strict literal wording (SENSITIVITY): retain genes with >=10 reads in >90% of samples (`rowSums(cnt < 10) < 0.10 * ncol(cnt)`).
#   - Design 1 (unpaired, primary vulnerable): ~ condition (Tumor vs Normal)
#   - Design 2 (paired, immune check): ~ patient_id + condition (matched pairs -> n=1/cell -> 0 replaceable samples)
#   - Shrinkage: DESeq2 + apeglm
#   - Paper DEG cutoff: padj < 0.05 & |log2FC| > 1.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

t0 <- proc.time()
rds_path <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "LUAD_clean.rds")
out_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12467038")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_json <- file.path(out_dir, "replay_result.json")

obj <- readRDS(rds_path)
meta <- obj$sample_meta
keep_samp <- meta$sample_type_code %in% c("01", "11")
meta <- meta[keep_samp, , drop = FALSE]
cnt  <- obj$counts[, keep_samp, drop = FALSE]
storage.mode(cnt) <- "integer"

meta$condition <- factor(ifelse(meta$sample_type_code == "01", "Tumor", "Normal"),
                         levels = c("Normal", "Tumor"))
rownames(meta) <- colnames(cnt)

cat(sprintf("PMC12467038 TCGA-LUAD loaded: %d genes x %d samples (Normal=%d, Tumor=%d)\n",
            nrow(cnt), ncol(cnt), sum(meta$condition == "Normal"), sum(meta$condition == "Tumor")))

BPPARAM <- MulticoreParam(workers = 2)

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

paper_genes <- c("FAM83A","TOP2A","B3GNT3","PECAM1","EPAS1","FABP4","ITLN2","SLC6A4",
                 "AQP4","CDCA3","HJURP","KIF20A","PLK1","UHRF1")

run_luad_analysis <- function(cnt_sub, meta_sub, design_formula, label, filter_desc) {
  cat(sprintf("\n--- Running %s (%d genes x %d samples) ---\n", label, nrow(cnt_sub), ncol(cnt_sub)))
  gene_info <- obj$gene_info[match(rownames(cnt_sub), obj$gene_info$gene_id), , drop = FALSE]

  dds <- DESeqDataSetFromMatrix(countData = cnt_sub, colData = meta_sub, design = design_formula)
  dds <- DESeq(dds, parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE)

  coef_name <- "condition_Tumor_vs_Normal"
  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm",
                                         parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm",
                                         parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  mm <- model.matrix(design_formula, data = meta_sub)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "conditionTumor", number = Inf, sort.by = "none")

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(meta_sub$condition == "Tumor")
  idx_neg <- which(meta_sub$condition == "Normal")

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  df <- data.frame(
    gene_id   = rownames(dds),
    gene_name = gene_info$gene_name,
    gene_type = gene_info$gene_type,
    baseMean  = res_wald$baseMean,
    mle_lfc   = res_wald$log2FoldChange,
    buggy_lfc = res_bug$log2FoldChange,
    fixed_lfc = res_fix$log2FoldChange,
    pvalue    = res_wald$pvalue,
    padj      = res_wald$padj,
    is_replaced = is_rep,
    voom_lfc  = voom_tt[rownames(dds), "logFC"],
    voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$deg_bug   <- df$sig05 & abs(df$buggy_lfc) > 1.0
  df$deg_fix   <- df$sig05 & abs(df$fixed_lfc) > 1.0

  n_genes_tested   <- sum(df$tested)
  n_sig05          <- sum(df$sig05)
  n_replaced       <- sum(df$is_replaced)
  n_total_flips    <- sum(df$sign_flip)
  n_sig_flips      <- sum(df$sig_flip)
  n_sig_delta_ge_1 <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- df[df$sig_flip, , drop = FALSE]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
  sig_flips_df <- add_details(sig_flips_df)

  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  paper_sub <- add_details(df[df$gene_name %in% paper_genes, , drop = FALSE])
  paper_sub <- paper_sub[order(-paper_sub$abs_delta), , drop = FALSE]

  n_up_bug <- sum(df$sig05 & df$buggy_lfc > 1.0)
  n_dn_bug <- sum(df$sig05 & df$buggy_lfc < -1.0)
  n_up_fix <- sum(df$sig05 & df$fixed_lfc > 1.0)
  n_dn_fix <- sum(df$sig05 & df$fixed_lfc < -1.0)
  pc_mask  <- !is.na(df$gene_type) & df$gene_type == "protein_coding"
  n_pc_up_bug <- sum(pc_mask & df$sig05 & df$buggy_lfc > 1.0)
  n_pc_dn_bug <- sum(pc_mask & df$sig05 & df$buggy_lfc < -1.0)

  cat(sprintf("  replaceable=%d | tested=%d | sig05=%d | replaced=%d | tot_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f\n",
              sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("  DEGs (padj<0.05 & |lfc|>1): all buggy=%d (%d up, %d down), fixed=%d (%d up, %d down); protein_coding buggy=%d (%d up, %d down) [published: 4686 (2597 up, 2089 down)]\n",
              n_up_bug + n_dn_bug, n_up_bug, n_dn_bug, n_up_fix + n_dn_fix, n_up_fix, n_dn_fix,
              n_pc_up_bug + n_pc_dn_bug, n_pc_up_bug, n_pc_dn_bug))
  if (n_sig_flips > 0) {
    cat(sprintf("  limma-voom agrees: %d/%d | Wilcoxon AUC agrees: %d/%d\n",
                voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))
    print(head(sig_flips_df[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 15))
  }

  list(
    label = label,
    design = paste(deparse(design_formula), collapse = " "),
    filter = filter_desc,
    n_samples = ncol(cnt_sub),
    group_sizes = list(Normal = sum(meta_sub$condition == "Normal"), Tumor = sum(meta_sub$condition == "Tumor")),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(cnt_sub)),
    n_genes_tested = as.integer(n_genes_tested),
    n_sig05 = as.integer(n_sig05),
    n_replaced = as.integer(n_replaced),
    n_total_flips = as.integer(n_total_flips),
    n_sig_flips = as.integer(n_sig_flips),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    limma_voom_agree_sig_flips = sprintf("%d/%d", voom_agree_n, n_sig_flips),
    wilcoxon_auc_agree_sig_flips = sprintf("%d/%d", wilcox_agree_n, n_sig_flips),
    paper_cutoff_check = list(
      cutoff = "padj < 0.05 & |log2FC| > 1.0",
      published_unpaired = list(total = 4686L, up = 2597L, down = 2089L),
      n_deg_buggy = as.integer(n_up_bug + n_dn_bug),
      n_up_buggy = as.integer(n_up_bug),
      n_down_buggy = as.integer(n_dn_bug),
      n_deg_fixed = as.integer(n_up_fix + n_dn_fix),
      n_up_fixed = as.integer(n_up_fix),
      n_down_fixed = as.integer(n_dn_fix),
      n_protein_coding_deg_buggy = as.integer(n_pc_up_bug + n_pc_dn_bug),
      n_protein_coding_up_buggy = as.integer(n_pc_up_bug),
      n_protein_coding_down_buggy = as.integer(n_pc_dn_bug),
      n_only_buggy = as.integer(sum(df$deg_bug & !df$deg_fix)),
      n_only_fixed = as.integer(sum(!df$deg_bug & df$deg_fix)),
      n_sign_flips_at_cutoff = as.integer(sum(df$sig_flip & (df$deg_bug | df$deg_fix)))
    ),
    paper_named_genes_check = paper_sub[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","is_replaced","sig_flip","voom_lfc","wilcox_auc","n_samples_replaced","direction_label")],
    top_sig_flips = head(sig_flips_df[, c("gene_id","gene_name","gene_type","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced","direction_label")], 25)
  )
}

keep_10pct  <- rowSums(cnt >= 10L) >= (0.10 * ncol(cnt))
keep_strict <- rowSums(cnt < 10L) < (0.10 * ncol(cnt))
cat(sprintf("Filter comparison: standard (>=10 in >=10%% samples)=%d genes | strict (>=10 in >90%% samples)=%d genes\n",
            sum(keep_10pct), sum(keep_strict)))

res_unpaired_10pct  <- run_luad_analysis(cnt[keep_10pct, , drop = FALSE], meta, ~ condition,
                                         "unpaired_standard_ge10pct", "rowSums(counts >= 10) >= 0.10 * ncol(counts)")
res_unpaired_strict <- run_luad_analysis(cnt[keep_strict, , drop = FALSE], meta, ~ condition,
                                         "unpaired_strict_gt90pct", "rowSums(counts < 10) < 0.10 * ncol(counts)")

# Paired design (~ patient_id + condition): verify live that 0 samples are replaceable and replaceCounts assay is absent
pts_t <- unique(meta$patient_id[meta$sample_type_code == "01"])
pts_n <- unique(meta$patient_id[meta$sample_type_code == "11"])
paired_pts <- intersect(pts_t, pts_n)
meta_p <- meta[meta$patient_id %in% paired_pts, , drop = FALSE]
meta_p <- meta_p[order(meta_p$patient_id, meta_p$sample_type_code), , drop = FALSE]
meta_p <- meta_p[!duplicated(paste(meta_p$patient_id, meta_p$sample_type_code)), , drop = FALSE]
meta_p$patient_id <- factor(gsub("-", "_", meta_p$patient_id))
cnt_p <- cnt[, rownames(meta_p), drop = FALSE]
keep_p <- rowSums(cnt_p >= 10L) >= (0.10 * ncol(cnt_p))
dds_p <- DESeqDataSetFromMatrix(countData = cnt_p[keep_p, , drop = FALSE], colData = meta_p, design = ~ patient_id + condition)
dds_p <- DESeq(dds_p, parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE)
has_rep_assay_p <- "replaceCounts" %in% assayNames(dds_p)
n_rep_p <- if ("replace" %in% colnames(mcols(dds_p))) sum(mcols(dds_p)$replace, na.rm = TRUE) else 0L
cat(sprintf("\n--- Paired immune check (~ patient_id + condition, %d pairs = %d samples, %d genes) ---\n",
            length(paired_pts), ncol(cnt_p), sum(keep_p)))
cat(sprintf("  n_replaceable_samples=%d | has_replaceCounts_assay=%s | n_replaced=%d (exact immunity confirmed)\n",
            sum(dds_p$replaceable), has_rep_assay_p, n_rep_p))
stopifnot(sum(dds_p$replaceable) == 0L, !has_rep_assay_p, n_rep_p == 0L)

res_paired <- list(
  label = "paired_matched_immune_check",
  design = "~ patient_id + condition",
  filter = "rowSums(counts >= 10) >= 0.10 * ncol(counts)",
  n_pairs = length(paired_pts),
  n_samples = ncol(cnt_p),
  n_genes_input = as.integer(sum(keep_p)),
  n_replaceable_samples = as.integer(sum(dds_p$replaceable)),
  has_replaceCounts_assay = has_rep_assay_p,
  n_replaced = as.integer(n_rep_p),
  note = "Each patient_id x condition cell has n=1 < 7; DESeq() confirms 0 replaceable samples and no replaceCounts assay, so buggy and fixed lfcShrink inputs are bit-for-bit identical."
)

primary <- res_unpaired_10pct
classification <- if (primary$n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (primary$n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (primary$n_sig_delta_ge_1 > 0L || primary$max_abs_delta_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

out_obj <- list(
  pmcid = "PMC12467038",
  doi = "10.3390/biology14091280",
  classification = classification,
  dataset = rds_path,
  primary_analysis = primary,
  sensitivity_strict_literal_filter = res_unpaired_strict,
  paired_immune_check = res_paired,
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("DONE PMC12467038 ->", classification, "| Wrote:", out_json, "\n")
