#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8759566)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8759566
# ---------------------------------------------------------------------------
# Standalone replay for PMC8759566 (Hoye et al., NAR Cancer 2022, DOI: 10.1093/narcan/zcab051)
# Reproduces Supplementary_file_4_figures.Rmd exact pipeline:
#   - 7 miRge3.0 count tables (miR.Counts1..7.csv) inner-joined + sample_info_v9.csv (qc_report == "keep")
#   - design = ~ type.tissue, DESeq(..., modelMatrixType = "standard")
#   - ref_pCRC & ref_nCR across all 9 published contrasts
#   - Compares buggy lfcShrink(dds, coef=coef, res=res, type="apeglm") [default in DESeq2 >=1.26]
#     vs fixed lfcShrink(dds_rep, coef=coef, res=res, type="apeglm") with counts(dds_rep) <- counts(dds, replaced=TRUE)
#   - Cross-checks against limma-voom, Wilcoxon AUC on normalized counts, and published Table 1 values.

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8759566", "repo/Supplementary_Files")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC8759566", "replay_summary.json")

# 1. Load sample_info_v9.csv exactly as in Supplementary_file_4_figures.Rmd
sampleinfo <- read.delim(file.path(data_dir, "sample_info_v9.csv"), sep = ";", stringsAsFactors = FALSE, check.names = FALSE)
sampleinfo <- sampleinfo[sampleinfo$qc_report == "keep", , drop = FALSE]
sampleinfo$filename <- sub("\\.fasta\\.fas\\.gz\\.bam$", "", sampleinfo$filename)
sampleinfo$filename <- sub("\\.fasta\\.bam$", "", sampleinfo$filename)
sampleinfo$filename <- gsub("\\.", "_", sampleinfo$filename)
sampleinfo$filename <- gsub("-", "_", sampleinfo$filename)

# 2. Inner-join all 7 miR.Counts CSVs exactly as in Supplementary_file_4_figures.Rmd
seq_list <- lapply(1:7, function(i) {
  df <- read.csv(file.path(data_dir, paste0("miR.Counts", i, ".csv")), check.names = FALSE, stringsAsFactors = FALSE)
  colnames(df) <- gsub("-", "_", colnames(df))
  df
})
seqdata <- Reduce(function(a, b) merge(a, b, by = "miRNA", sort = FALSE), seq_list)
seqdata <- seqdata[!grepl("\\*", seqdata$miRNA), , drop = FALSE]
seqdata <- seqdata[!grepl("chr", seqdata$miRNA), , drop = FALSE]
rownames(seqdata) <- seqdata$miRNA

missing_cols <- setdiff(sampleinfo$filename, colnames(seqdata))
if (length(missing_cols) > 0) {
  stop("Missing sample columns in merged miR.Counts: ", paste(head(missing_cols, 5), collapse = ", "))
}
countdata <- as.matrix(seqdata[, sampleinfo$filename, drop = FALSE])
storage.mode(countdata) <- "integer"
rownames(sampleinfo) <- sampleinfo$filename

cat("Loaded PMC8759566 matrix:", nrow(countdata), "miRNAs x", ncol(countdata), "samples\n")
cat("type.tissue cell counts:\n")
print(table(sampleinfo$type.tissue))

# 3. Fit ref_pCRC and ref_nCR exactly as in Rmd
fit_ref <- function(ref_level) {
  si <- sampleinfo
  si$type.tissue <- relevel(factor(si$type.tissue), ref = ref_level)
  dds <- DESeqDataSetFromMatrix(countData = countdata, colData = si, design = ~ type.tissue)
  dds <- DESeq(dds, modelMatrixType = "standard", quiet = TRUE)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  list(dds = dds, dds_rep = dds_rep)
}

fits <- list(
  ref_pCRC = fit_ref("pCRC"),
  ref_nCR  = fit_ref("nCR")
)

# 4. limma-voom on full design (~ type.tissue) for each ref
voom_for_ref <- function(ref_level) {
  si <- sampleinfo
  si$type.tissue <- relevel(factor(si$type.tissue), ref = ref_level)
  design_mat <- model.matrix(~ type.tissue, data = si)
  dge <- DGEList(counts = countdata)
  dge <- calcNormFactors(dge)
  v <- voom(dge, design_mat, plot = FALSE)
  eBayes(lmFit(v, design_mat))
}
voom_fits <- list(
  ref_pCRC = voom_for_ref("pCRC"),
  ref_nCR  = voom_for_ref("nCR")
)

# 5. All 9 published contrasts from Supplementary_file_4_figures.Rmd
contrasts_df <- data.frame(
  experiment = c("mLi.vs.pCRC", "mLu.vs.pCRC", "PM.vs.pCRC", "nCR.vs.pCRC", "nLi.vs.pCRC", "nLu.vs.pCRC",
                 "pCRC.vs.nCR", "nLi.vs.nCR", "nLu.vs.nCR"),
  group_1    = c("mLi", "mLu", "PM", "nCR", "nLi", "nLu", "pCRC", "nLi", "nLu"),
  group_2    = c("pCRC", "pCRC", "pCRC", "pCRC", "pCRC", "pCRC", "nCR", "nCR", "nCR"),
  ref        = c("ref_pCRC", "ref_pCRC", "ref_pCRC", "ref_pCRC", "ref_pCRC", "ref_pCRC",
                 "ref_nCR", "ref_nCR", "ref_nCR"),
  stringsAsFactors = FALSE
)

wilcox_auc_dir <- function(norm_mat, g1_idx, g2_idx, genes) {
  sapply(genes, function(g) {
    x <- norm_mat[g, g1_idx]
    y <- norm_mat[g, g2_idx]
    # Mann-Whitney U -> AUC > 0.5 means g1 > g2 (+1), < 0.5 means g1 < g2 (-1)
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    auc <- u / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  })
}

evaluate_contrast <- function(row, shrink_type = "apeglm") {
  ref_name <- row$ref
  dds <- fits[[ref_name]]$dds
  dds_rep <- fits[[ref_name]]$dds_rep
  vfit <- voom_fits[[ref_name]]
  coef_name <- paste0("type.tissue_", row$group_1, "_vs_", row$group_2)
  vcoef_name <- paste0("type.tissue", row$group_1)

  res_unshrunk <- results(dds, name = coef_name, alpha = 0.05)
  res_bug <- lfcShrink(dds, coef = coef_name, res = res_unshrunk, type = shrink_type, quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_unshrunk, type = shrink_type, quiet = TRUE)

  replaced_flag <- if (!is.null(mcols(dds)$replace)) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))
  names(replaced_flag) <- rownames(dds)

  df <- data.frame(
    gene = rownames(res_unshrunk),
    baseMean = res_unshrunk$baseMean,
    lfc_unshrunk = res_unshrunk$log2FoldChange,
    lfc_buggy = res_bug$log2FoldChange,
    lfcSE_buggy = res_bug$lfcSE,
    lfc_fixed = res_fix$log2FoldChange,
    lfcSE_fixed = res_fix$lfcSE,
    pvalue = res_unshrunk$pvalue,
    padj = res_unshrunk$padj,
    replaced = replaced_flag[rownames(res_unshrunk)],
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_fixed - df$lfc_buggy
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) & (sign(df$lfc_buggy) != sign(df$lfc_fixed)) & (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$sig_flip <- df$sig & df$flip

  tested <- df[!is.na(df$padj), , drop = FALSE]
  sig_flips <- df[df$sig_flip, , drop = FALSE]
  sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]

  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L

  top_list <- list()
  if (nrow(sig_flips) > 0) {
    v_lfc <- vfit$coefficients[sig_flips$gene, vcoef_name]
    v_dir <- sign(v_lfc)
    voom_total <- sum(v_dir != 0 & !is.na(v_dir))
    voom_fixed <- sum(v_dir == sign(sig_flips$lfc_fixed) & v_dir != 0, na.rm = TRUE)

    norm_mat <- counts(dds, normalized = TRUE)
    g1_idx <- which(colData(dds)$type.tissue == row$group_1)
    g2_idx <- which(colData(dds)$type.tissue == row$group_2)
    w_dir <- wilcox_auc_dir(norm_mat, g1_idx, g2_idx, sig_flips$gene)
    wilcox_total <- sum(w_dir != 0)
    wilcox_fixed <- sum(w_dir == sign(sig_flips$lfc_fixed) & w_dir != 0)

    sig_flips$voom_lfc <- as.numeric(v_lfc)
    sig_flips$wilcox_dir <- as.integer(w_dir)

    n_top <- min(nrow(sig_flips), 15)
    for (k in seq_len(n_top)) {
      r <- sig_flips[k, ]
      top_list[[k]] <- list(
        gene = r$gene,
        lfc_unshrunk = round(r$lfc_unshrunk, 4),
        lfc_buggy = round(r$lfc_buggy, 4),
        lfc_fixed = round(r$lfc_fixed, 4),
        delta = round(r$delta, 4),
        padj = signif(r$padj, 4),
        voom_lfc = round(r$voom_lfc, 4),
        wilcox_dir = r$wilcox_dir
      )
    }
  }

  sig_rep <- df[df$sig & df$replaced, , drop = FALSE]
  max_abs_delta_sig <- if (nrow(df[df$sig, ]) > 0) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  n_sig_delta_ge_1 <- sum(df$sig & !is.na(df$abs_delta) & df$abs_delta >= 1.0)

  list(
    experiment = row$experiment,
    coef = coef_name,
    shrink_type = shrink_type,
    n_g1 = sum(colData(dds)$type.tissue == row$group_1),
    n_g2 = sum(colData(dds)$type.tissue == row$group_2),
    n_genes_total = nrow(df),
    n_genes_tested = nrow(tested),
    n_replaced = sum(df$replaced, na.rm = TRUE),
    n_sig = sum(df$sig),
    n_total_flips = sum(df$flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = round(max_abs_delta_sig, 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_list,
    table_df = df
  )
}

cat("\n=== Running all 9 contrasts with type='apeglm' (exact DESeq2 >=1.26 default) ===\n")
apeglm_res <- lapply(seq_len(nrow(contrasts_df)), function(i) evaluate_contrast(contrasts_df[i, ], "apeglm"))
names(apeglm_res) <- contrasts_df$experiment

for (nm in names(apeglm_res)) {
  x <- apeglm_res[[nm]]
  cat(sprintf("%-14s (n=%2d vs %2d): tested=%3d, repl=%3d, tot_flips=%2d, sig_flips=%2d, sig_|d|>=1=%2d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
      nm, x$n_g1, x$n_g2, x$n_genes_tested, x$n_replaced, x$n_total_flips, x$n_sig_flips,
      x$n_sig_delta_ge_1, x$max_abs_delta_sig, x$voom_fixed, x$voom_total, x$wilcox_fixed, x$wilcox_total))
}

cat("\n=== Table 1 published cross-check (mLi.vs.pCRC, mLu.vs.pCRC, PM.vs.pCRC) ===\n")
pub_t1 <- data.frame(
  miRNA = c("Hsa-Mir-191_5p", "Hsa-Mir-210_3p", "Hsa-Mir-1307_5p", "Hsa-Mir-8-P1b_3p", "Hsa-Mir-155_5p", "Hsa-Mir-486_5p"),
  pub_mLi_lfc = c(0.74, 1.26, 0.85, 0.64, NA, -0.66),
  pub_mLu_lfc = c(0.74, 1.15, NA, 0.75, 0.76, NA),
  pub_PM_lfc  = c(0.61, 0.71, 0.62, NA, 0.70, NA),
  stringsAsFactors = FALSE
)
for (i in seq_len(nrow(pub_t1))) {
  g <- pub_t1$miRNA[i]
  r_mLi <- apeglm_res$mLi.vs.pCRC$table_df[apeglm_res$mLi.vs.pCRC$table_df$gene == g, ]
  r_mLu <- apeglm_res$mLu.vs.pCRC$table_df[apeglm_res$mLu.vs.pCRC$table_df$gene == g, ]
  r_PM  <- apeglm_res$PM.vs.pCRC$table_df[apeglm_res$PM.vs.pCRC$table_df$gene == g, ]
  cat(sprintf("%-18s | mLi pub=%5s bug=%+.3f fix=%+.3f | mLu pub=%5s bug=%+.3f fix=%+.3f | PM pub=%5s bug=%+.3f fix=%+.3f\n",
      g,
      ifelse(is.na(pub_t1$pub_mLi_lfc[i]), "  NA ", sprintf("%+.2f", pub_t1$pub_mLi_lfc[i])), ifelse(nrow(r_mLi)>0, r_mLi$lfc_buggy, NA), ifelse(nrow(r_mLi)>0, r_mLi$lfc_fixed, NA),
      ifelse(is.na(pub_t1$pub_mLu_lfc[i]), "  NA ", sprintf("%+.2f", pub_t1$pub_mLu_lfc[i])), ifelse(nrow(r_mLu)>0, r_mLu$lfc_buggy, NA), ifelse(nrow(r_mLu)>0, r_mLu$lfc_fixed, NA),
      ifelse(is.na(pub_t1$pub_PM_lfc[i]), "  NA ", sprintf("%+.2f", pub_t1$pub_PM_lfc[i])), ifelse(nrow(r_PM)>0, r_PM$lfc_buggy, NA), ifelse(nrow(r_PM)>0, r_PM$lfc_fixed, NA)))
}

cat("\n=== Replaced miRNAs (n=6) across mLi.vs.pCRC, mLu.vs.pCRC, PM.vs.pCRC ===\n")
for (nm in c("mLi.vs.pCRC", "mLu.vs.pCRC", "PM.vs.pCRC", "nLi.vs.pCRC")) {
  df <- apeglm_res[[nm]]$table_df
  rep_df <- df[df$replaced, c("gene", "lfc_unshrunk", "lfc_buggy", "lfc_fixed", "delta", "padj")]
  cat("---", nm, "---\n")
  print(rep_df, row.names = FALSE)
}

# Print top sig flips across all contrasts
cat("\n=== All significant sign flips (padj < 0.05) across 9 contrasts ===\n")
for (nm in names(apeglm_res)) {
  if (length(apeglm_res[[nm]]$top_sig_flips) > 0) {
    cat("---", nm, "---\n")
    for (fl in apeglm_res[[nm]]$top_sig_flips) {
      cat(sprintf("  %-22s unshrunk=%+.3f buggy=%+.3f fixed=%+.3f delta=%+.3f padj=%.2e voom=%+.3f wilcox=%+d\n",
          fl$gene, fl$lfc_unshrunk, fl$lfc_buggy, fl$lfc_fixed, fl$delta, fl$padj, fl$voom_lfc, fl$wilcox_dir))
    }
  }
}

# Also run sensitivity check on primary contrasts with type="normal"
cat("\n=== Sensitivity check: type='normal' on mLi.vs.pCRC, mLu.vs.pCRC, PM.vs.pCRC, nCR.vs.pCRC ===\n")
norm_res <- lapply(1:4, function(i) evaluate_contrast(contrasts_df[i, ], "normal"))
names(norm_res) <- contrasts_df$experiment[1:4]
for (nm in names(norm_res)) {
  x <- norm_res[[nm]]
  cat(sprintf("[normal] %-14s: tot_flips=%2d, sig_flips=%2d, sig_|d|>=1=%2d, max|d|_sig=%.4f\n",
      nm, x$n_total_flips, x$n_sig_flips, x$n_sig_delta_ge_1, x$max_abs_delta_sig))
}

# Strip data frames before writing JSON
clean_out <- list(
  pmcid = "PMC8759566",
  n_mirnas = nrow(countdata),
  n_samples = ncol(countdata),
  cell_counts = as.list(table(sampleinfo$type.tissue)),
  apeglm = lapply(apeglm_res, function(x) x[setdiff(names(x), "table_df")]),
  normal_sensitivity = lapply(norm_res, function(x) x[setdiff(names(x), "table_df")])
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(clean_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote summary JSON to:", out_json, "\n")
