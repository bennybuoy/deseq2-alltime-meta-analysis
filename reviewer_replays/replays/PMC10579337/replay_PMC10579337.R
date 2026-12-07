#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10579337)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10579337
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 Cook's-Replacement Split-Brain Audit — Standalone Replay
# PMCID:      PMC10579337
# DOI:        10.1038/s41467-023-41840-3
# Journal:    Nature Communications (2023-10-16)
# Title:      Molecular landscape and functional characterization of centrosome
#             amplification in ovarian cancer (Sauer et al., 2023)
# Accession:  ENA PRJEB60280; GitHub https://github.com/cmsauer/CAOV2023
#             (data/cell_line_RNAseq_data/salmon_gene_txi.rda + metadata CSVs +
#              source_data_figures/source_data_figure7a.csv & 7b.csv)
# Design:     ~ CA_group + subtype (Fig 7a/c) and ~ MN_group + subtype (Fig 7b/d),
#             n = 65 ovarian cancer cell lines, DESeq(dds, fitType = "local")
# Shrinkage:  Author script calls lfcShrink(ddsObj, coef = "CA_group_high_vs_low")
#             (and "MN_group_high_vs_low") without `type=`; under DESeq2 v1.26.0
#             (author sessionInfo.txt) default was type = "normal" (retaining `stat`
#             column as confirmed verbatim in published source_data_figure7a/7b.csv).
#             Under modern DESeq2 v1.46.0 default is type = "apeglm". We replay BOTH
#             type = "normal" (author verbatim) and type = "apeglm" (current default).
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("R %s | DESeq2 %s | apeglm %s | limma %s\n",
            R.version.string,
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10579337")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10579337.json")

load(file.path(data_dir, "salmon_gene_txi.rda"))
anns <- read.delim(file.path(data_dir, "Annotation_EnsDb.Hsapiens.v99_CMS20210420.tsv"),
                   stringsAsFactors = FALSE)
meta_raw <- read.csv(file.path(data_dir, "CellLines_RNAextract_all.csv"), stringsAsFactors = FALSE)
meta_raw <- meta_raw[meta_raw$RNAJBLABnumber != "JBLAB-25681", ]
sample_order <- colnames(txi$counts)
meta_raw <- meta_raw[match(sample_order, meta_raw$RNAJBLABnumber), ]
meta_raw$SampleID <- meta_raw$RNAJBLABnumber

idjoin <- read.csv(file.path(data_dir, "cellCharac_metaData_forRNAseqAnalysis.csv"),
                   stringsAsFactors = FALSE)[, c("Cell.Type", "SampleID", "subtype", "subtype2")]
if_data <- read.csv(file.path(data_dir, "CellLine_summary_data_stain1-4_V2_CMS20220523.csv"),
                    stringsAsFactors = FALSE)
if_data$CA_group <- ifelse(if_data$X..CA.cells > median(if_data$X..CA.cells), "high", "low")
if_data$MN_group <- ifelse(if_data$X..MN.cells > median(if_data$X..MN.cells), "high", "low")
if_data <- merge(if_data, idjoin, by = "Cell.Type", all.x = TRUE, sort = FALSE)

cl_info <- merge(meta_raw[, c("cell_line", "SampleID", "passage", "Media", "OxygenConditions", "Type")],
                 if_data, by = "SampleID", all.x = TRUE, sort = FALSE)
cl_info <- cl_info[match(sample_order, cl_info$SampleID), ]
cl_info_s <- cl_info[cl_info$SampleID != "JBLAB-25876" & !is.na(cl_info$Cell.Type), ]
rownames(cl_info_s) <- cl_info_s$SampleID
cl_info_s$CA_group <- factor(cl_info_s$CA_group, levels = c("low", "high"))
cl_info_s$MN_group <- factor(cl_info_s$MN_group, levels = c("low", "high"))
cl_info_s$subtype <- factor(cl_info_s$subtype, levels = c("HGSOC", "other", "normal", "unknown"))

cat("Sample size n =", nrow(cl_info_s), "\n")
cat("Table CA_group x subtype:\n")
print(table(cl_info_s$CA_group, cl_info_s$subtype))
cat("Table MN_group x subtype:\n")
print(table(cl_info_s$MN_group, cl_info_s$subtype))

txi_sub <- txi
txi_sub[[1]] <- txi[[1]][, cl_info_s$SampleID]
txi_sub[[2]] <- txi[[2]][, cl_info_s$SampleID]
txi_sub[[3]] <- txi[[3]][, cl_info_s$SampleID]

run_model <- function(group_col, coef_name, pub_csv) {
  cat(sprintf("\n================ FIT MODEL: ~ %s + subtype ================\n", group_col))
  form <- as.formula(paste0("~ ", group_col, " + subtype"))
  dds <- DESeqDataSetFromTximport(txi_sub, cl_info_s, design = form)
  cnts <- counts(dds)
  keep <- rowSums(cnts > 25) > 1
  dds <- dds[keep, ]
  dds <- DESeq(dds, fitType = "local", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  res_unshrunk <- results(dds, alpha = 0.05, name = coef_name)
  replaced_flag <- mcols(dds)$replace
  if (is.null(replaced_flag)) replaced_flag <- rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # Independent comparators: limma-voom and Wilcoxon AUC on counts(dds, normalized=TRUE)
  norm_cnt <- counts(dds, normalized = TRUE)
  design_mat <- model.matrix(form, data = as.data.frame(colData(dds)))
  v <- voom(counts(dds), design = design_mat, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat))
  voom_col <- paste0(group_col, "high")
  voom_lfc <- fit$coefficients[, voom_col]

  grp_vec <- colData(dds)[[group_col]]
  idx_hi <- which(grp_vec == "high")
  idx_lo <- which(grp_vec == "low")
  calc_auc_sign <- function(g) {
    x <- norm_cnt[g, idx_hi]
    y <- norm_cnt[g, idx_lo]
    w <- suppressWarnings(wilcox.test(x, y)$statistic)
    auc <- as.numeric(w) / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  }

  pub <- read.csv(file.path(data_dir, pub_csv), stringsAsFactors = FALSE)
  pub_map <- setNames(pub$log2FoldChange, pub$gene_id)
  pub_padj_map <- setNames(pub$padj, pub$gene_id)
  common_ids <- intersect(rownames(dds), pub$gene_id)
  sym_map <- setNames(anns$symbol, anns$gene_id)

  eval_shrink <- function(shrink_type) {
    cat(sprintf("\n--- %s | type=%s ---\n", coef_name, shrink_type))
    res_buggy <- lfcShrink(dds, coef = coef_name, type = shrink_type, quiet = TRUE)
    res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = shrink_type, quiet = TRUE)

    lfc_bug <- res_buggy$log2FoldChange
    lfc_fix <- res_fixed$log2FoldChange
    lfc_unsh <- res_unshrunk$log2FoldChange
    padj <- res_unshrunk$padj
    delta <- abs(lfc_bug - lfc_fix)

    valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
    flip_all <- valid & (sign(lfc_bug) != sign(lfc_fix)) & (lfc_bug != 0) & (lfc_fix != 0)
    sig_mask <- valid & !is.na(padj) & (padj < 0.05)
    flip_sig <- flip_all & sig_mask
    delta_ge1_sig <- sig_mask & (delta >= 1.0)
    max_abs_delta_sig <- if (any(sig_mask)) max(delta[sig_mask], na.rm = TRUE) else 0

    cor_bug <- cor(lfc_bug[match(common_ids, rownames(dds))], pub_map[common_ids], use = "complete.obs")
    cor_fix <- cor(lfc_fix[match(common_ids, rownames(dds))], pub_map[common_ids], use = "complete.obs")
    cor_unsh <- cor(lfc_unsh[match(common_ids, rownames(dds))], pub_map[common_ids], use = "complete.obs")
    max_diff_bug_pub <- max(abs(lfc_bug[match(common_ids, rownames(dds))] - pub_map[common_ids]), na.rm = TRUE)
    cat(sprintf("Published %s match (n=%d): cor(bug,pub)=%.6f, cor(fix,pub)=%.6f, cor(unsh,pub)=%.6f, max|bug-pub|=%.4g\n",
                pub_csv, length(common_ids), cor_bug, cor_fix, cor_unsh, max_diff_bug_pub))

    sig_flip_idx <- which(flip_sig)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
    top_sig_flips <- list()

    if (length(sig_flip_idx) > 0) {
      ord <- sig_flip_idx[order(delta[sig_flip_idx], decreasing = TRUE)]
      for (ii in ord) {
        g <- rownames(dds)[ii]
        vs <- sign(voom_lfc[g])
        if (!is.na(vs) && vs != 0) {
          voom_total <- voom_total + 1L
          if (vs == sign(lfc_fix[ii])) voom_fixed <- voom_fixed + 1L
        }
        ws <- calc_auc_sign(g)
        if (!is.na(ws) && ws != 0) {
          wilcox_total <- wilcox_total + 1L
          if (ws == sign(lfc_fix[ii])) wilcox_fixed <- wilcox_fixed + 1L
        }
        top_sig_flips[[length(top_sig_flips) + 1]] <- list(
          gene_id = g,
          symbol = if (g %in% names(sym_map)) as.character(sym_map[[g]]) else g,
          baseMean = round(res_unshrunk$baseMean[ii], 2),
          padj = signif(padj[ii], 4),
          lfc_unshrunk = round(lfc_unsh[ii], 4),
          lfc_buggy = round(lfc_bug[ii], 4),
          lfc_fixed = round(lfc_fix[ii], 4),
          lfc_published = if (g %in% names(pub_map)) round(as.numeric(pub_map[[g]]), 4) else NA,
          padj_published = if (g %in% names(pub_padj_map)) signif(as.numeric(pub_padj_map[[g]]), 4) else NA,
          abs_delta = round(delta[ii], 4),
          voom_lfc = round(as.numeric(voom_lfc[g]), 4),
          wilcox_sign = ws,
          replaced = isTRUE(replaced_flag[ii])
        )
      }
    }

    sig10_mask <- valid & !is.na(padj) & (padj < 0.1)
    n_sig10_flips <- sum(flip_all & sig10_mask)

    cat(sprintf("n_genes_tested=%d | n_replaced=%d | n_total_flips=%d | n_sig_flips(padj<0.05)=%d | n_sig10_flips(padj<0.1)=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
                sum(valid), sum(replaced_flag), sum(flip_all), sum(flip_sig), n_sig10_flips,
                sum(delta_ge1_sig), max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))
    if (length(top_sig_flips) > 0) {
      cat("Top sig flips (padj<0.05):\n")
      for (x in head(top_sig_flips, 10)) {
        cat(sprintf("  %s (%s): baseMean=%.1f padj=%.3g unsh=%.3f bug=%.3f fix=%.3f pub=%.3f |d|=%.3f voom=%.3f wilcox=%d\n",
                    x$gene_id, x$symbol, x$baseMean, x$padj, x$lfc_unshrunk, x$lfc_buggy, x$lfc_fixed,
                    ifelse(is.na(x$lfc_published), NaN, x$lfc_published), x$abs_delta, x$voom_lfc, x$wilcox_sign))
      }
    }

    list(
      primary_contrast = coef_name,
      shrinkage_type = shrink_type,
      n_genes_tested = as.integer(sum(valid)),
      n_replaced = as.integer(sum(replaced_flag)),
      n_total_flips = as.integer(sum(flip_all)),
      n_sig_flips = as.integer(sum(flip_sig)),
      n_sig10_flips = as.integer(n_sig10_flips),
      n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
      max_abs_delta_sig = round(max_abs_delta_sig, 4),
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      pub_cor_buggy = round(cor_bug, 6),
      pub_cor_fixed = round(cor_fix, 6),
      pub_cor_unshrunk = round(cor_unsh, 6),
      pub_max_abs_diff_buggy = round(max_diff_bug_pub, 6),
      top_sig_flips = head(top_sig_flips, 15)
    )
  }

  list(normal = eval_shrink("normal"), apeglm = eval_shrink("apeglm"))
}

ca_res <- run_model("CA_group", "CA_group_high_vs_low", "source_data_figure7a.csv")
mn_res <- run_model("MN_group", "MN_group_high_vs_low", "source_data_figure7b.csv")

res_list <- list(
  pmcid = "PMC10579337",
  CA_normal = ca_res$normal,
  CA_apeglm = ca_res$apeglm,
  MN_normal = mn_res$normal,
  MN_apeglm = mn_res$apeglm
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(res_list, out_json, pretty = TRUE, auto_unbox = TRUE)
cat("\nSaved JSON:", out_json, "\n")
