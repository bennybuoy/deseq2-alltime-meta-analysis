#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9902330)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9902330
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9902330 (Münch et al., Stem Cell Rev Rep 2022)
# ==============================================================================
# PMCID:        PMC9902330
# DOI:          10.1007/s12015-022-10433-w
# Journal:      Stem Cell Reviews and Reports (2022-08-15)
# Accession:    GEO GSE178846 (82 samples: 9 iPSdMiG, 39 primary human microglia
#               [GSE99074], 16 cortex [GSE99074], 9 iMGL [GSE89189], 6 THP1,
#               3 iPSC).
#               Counts: GSE178846_RUVSeq_normalized_gene_counts.csv.gz (integer
#               RUVSeq batch-corrected counts, identical to DESeq2_normalized
#               GEO table, proving direct integer input into categorical DESeq2).
# Design:       ~ celltype (pure categorical; primary contrasts from Methods:
#                 1. iPSdMiG [n=9] vs Primary_Microglia [n=39] (direct comparison)
#                 2. Primary_Microglia [n=39] vs iPSC [n=3] (core TF signature)
#                 3. iPSdMiG [n=9] vs iPSC [n=3] (core TF signature))
# Shrinkage:    lfcShrink(dds, coef = ..., type = "apeglm")
# Bug Audited:  DESeq2 Cook's-replacement split-brain in lfcShrink(type="apeglm")
#               Default (buggy ❌) vs Fixed (fixed ✅):
#                 dds_rep <- dds
#                 if ("replaceCounts" %in% assayNames(dds_rep))
#                   counts(dds_rep) <- counts(dds, replaced = TRUE)
#                 lfcShrink(dds_rep, ...)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9902330", "geo"))
out_json <- Sys.getenv("OUT_JSON", file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9902330", "replay_PMC9902330.json"))

ruv_file   <- file.path(data_dir, "GSE178846_RUVSeq_normalized_gene_counts.csv.gz")
deseq_file <- file.path(data_dir, "GSE178846_DESeq2_normalized_gene_counts.csv.gz")
stopifnot(file.exists(ruv_file))

dt <- fread(ruv_file, data.table = FALSE)
genes <- dt[[1]]
cnt_ruv <- as.matrix(dt[, -1, drop = FALSE])
rownames(cnt_ruv) <- genes
storage.mode(cnt_ruv) <- "integer"

hgnc_map <- NULL
if (file.exists(deseq_file)) {
  hdr <- fread(deseq_file, nrows = 1)
  dt_d <- fread(deseq_file, select = c(1, ncol(hdr)), data.table = FALSE)
  hgnc_map <- setNames(dt_d[[2]], dt_d[[1]])
}

infer_celltype <- function(s) {
  if (grepl("^(31F|C133S4|C14)_", s)) return("iPSdMiG")
  if (grepl("^Microglia_Galatro_", s)) return("Primary_Microglia")
  if (grepl("^Cortex_Galatro_", s)) return("Cortex")
  if (grepl("^iMGL_Abud_", s)) return("iMGL")
  if (grepl("^THP1_", s)) return("THP1")
  if (grepl("^iPSC_", s)) return("iPSC")
  stop("Unknown sample prefix: ", s)
}

cd_all <- data.frame(
  sample = colnames(cnt_ruv),
  celltype = factor(vapply(colnames(cnt_ruv), infer_celltype, character(1))),
  stringsAsFactors = FALSE
)
rownames(cd_all) <- cd_all$sample
cat("Sample counts by celltype:\n")
print(table(cd_all$celltype))

# Fit ONE full DESeq2 model (ref = Primary_Microglia), then relevel + nbinomWaldTest for iPSC contrasts
cd_all$celltype <- relevel(cd_all$celltype, ref = "Primary_Microglia")
dds_pmg <- DESeqDataSetFromMatrix(countData = cnt_ruv, colData = cd_all, design = ~ celltype)
dds_pmg <- dds_pmg[rowSums(counts(dds_pmg)) > 0, ]
cat(sprintf("Fitting DESeq2 on %d non-zero genes x %d samples...\n", nrow(dds_pmg), ncol(dds_pmg)))
dds_pmg <- DESeq(dds_pmg, quiet = TRUE)

audit_coef <- function(dds, ref_level, target_level, label, paper_padj, paper_lfc) {
  coef_name <- paste0("celltype_", target_level, "_vs_", ref_level)
  stopifnot(coef_name %in% resultsNames(dds))

  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
    as.logical(mcols(dds)$replace)
  } else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # Limma-voom orthogonal check
  mm <- model.matrix(~ celltype, data = as.data.frame(colData(dds)))
  v_coef <- paste0("celltype", target_level)
  dge <- DGEList(counts = counts(dds))
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  tt <- topTable(fit, coef = v_coef, number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (raw)
  norm_cnt <- counts(dds, normalized = TRUE)
  pos_idx <- which(colData(dds)$celltype == target_level)
  neg_idx <- which(colData(dds)$celltype == ref_level)
  calc_auc <- function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    n1 <- length(pos_idx); n0 <- length(neg_idx)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  genes_vec <- rownames(dds)
  syms <- if (!is.null(hgnc_map)) unname(hgnc_map[genes_vec]) else rep(NA_character_, length(genes_vec))
  df <- data.frame(
    gene         = genes_vec,
    symbol       = ifelse(is.na(syms) | syms == "", genes_vec, syms),
    baseMean     = res_buggy$baseMean,
    lfc_unshrunk = res_unshrunk$log2FoldChange,
    lfc_buggy    = res_buggy$log2FoldChange,
    lfc_fixed    = res_fixed$log2FoldChange,
    padj         = res_buggy$padj,
    pvalue       = res_buggy$pvalue,
    replaced     = replaced_flag,
    max_cooks    = if ("maxCooks" %in% colnames(mcols(dds))) mcols(dds)$maxCooks else NA_real_,
    voom_lfc     = voom_lfc[genes_vec],
    stringsAsFactors = FALSE
  )
  df$abs_delta <- abs(df$lfc_buggy - df$lfc_fixed)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)

  tested <- !is.na(df$pvalue)
  sig05 <- !is.na(df$padj) & df$padj < 0.05
  sig_paper <- !is.na(df$padj) & df$padj <= paper_padj
  sig_flips <- df[sig05 & df$sign_flip, , drop = FALSE]
  sig_delta1 <- df[sig05 & !is.na(df$abs_delta) & df$abs_delta >= 1, , drop = FALSE]
  sig_flips_paper <- df[sig_paper & df$sign_flip, , drop = FALSE]
  sig_flips_paper_lfc <- df[sig_paper & df$sign_flip &
                            (abs(df$lfc_buggy) >= paper_lfc | abs(df$lfc_fixed) >= paper_lfc), , drop = FALSE]

  if (nrow(sig_flips) > 0) {
    sig_flips$wilcox_auc <- vapply(sig_flips$gene, function(g) calc_auc(norm_cnt[g, ]), numeric(1))
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
    v_ok <- !is.na(sig_flips$voom_lfc) & sig_flips$voom_lfc != 0
    voom_fixed <- sum(sign(sig_flips$voom_lfc[v_ok]) == sign(sig_flips$lfc_fixed[v_ok]))
    voom_total <- sum(v_ok)
    w_dir <- sign(sig_flips$wilcox_auc - 0.5)
    w_ok <- !is.na(w_dir) & w_dir != 0
    wilcox_fixed <- sum(w_dir[w_ok] == sign(sig_flips$lfc_fixed[w_ok]))
    wilcox_total <- sum(w_ok)
  } else {
    sig_flips$wilcox_auc <- numeric(0)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
  }

  sig_df <- df[sig05 & !is.na(df$abs_delta), , drop = FALSE]
  max_abs_delta_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta) else 0

  top_flips_list <- if (nrow(sig_flips) > 0) {
    h <- head(sig_flips, 20)
    lapply(seq_len(nrow(h)), function(i) {
      r <- h[i, ]
      list(
        gene = r$gene, symbol = r$symbol, padj = r$padj,
        lfc_unshrunk = r$lfc_unshrunk, lfc_buggy = r$lfc_buggy,
        lfc_fixed = r$lfc_fixed, abs_delta = r$abs_delta,
        voom_lfc = r$voom_lfc, wilcox_auc = r$wilcox_auc,
        baseMean = r$baseMean, max_cooks = r$max_cooks
      )
    })
  } else list()

  cat(sprintf("\n=== %s (%s) ===\n", label, coef_name))
  cat(sprintf("n_tested=%d | n_replaced=%d | n_sig05=%d | n_total_flips=%d | n_sig_flips=%d | n_sig_delta>=1=%d | max_abs_delta_sig=%.4f\n",
              sum(tested), sum(replaced_flag), sum(sig05), sum(df$sign_flip),
              nrow(sig_flips), nrow(sig_delta1), max_abs_delta_sig))
  cat(sprintf("paper_thresh (padj<=%.3f): sig_flips=%d (with |LFC|>=%.1f: %d) | voom=%d/%d | wilcox=%d/%d\n",
              paper_padj, nrow(sig_flips_paper), paper_lfc, nrow(sig_flips_paper_lfc),
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  if (length(top_flips_list) > 0) {
    for (x in head(top_flips_list, 10)) {
      cat(sprintf("  %-18s (%-12s) padj=%.3e buggy=%+.3f fixed=%+.3f |d|=%.3f voom=%+.3f auc=%.3f\n",
                  x$gene, x$symbol, x$padj, x$lfc_buggy, x$lfc_fixed, x$abs_delta, x$voom_lfc, x$wilcox_auc))
    }
  }

  list(
    label = label,
    contrast = coef_name,
    n_samples = ncol(dds),
    n_target = length(pos_idx),
    n_ref = length(neg_idx),
    n_genes_tested = sum(tested),
    n_replaced = sum(replaced_flag),
    n_sig_padj05 = sum(sig05),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_flips_paper_padj = nrow(sig_flips_paper),
    n_sig_flips_paper_lfc = nrow(sig_flips_paper_lfc),
    n_sig_delta_ge_1 = nrow(sig_delta1),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips_list
  )
}

res_ipsdmig_vs_pmg <- audit_coef(dds_pmg, "Primary_Microglia", "iPSdMiG",
                                 "RUVSeq_all82: iPSdMiG vs Primary_Microglia", 0.01, 1.0)

# Relevel to iPSC (reusing size factors & dispersions cleanly via DESeq refit of Wald test only)
dds_ipsc <- dds_pmg
dds_ipsc$celltype <- relevel(dds_ipsc$celltype, ref = "iPSC")
dds_ipsc <- nbinomWaldTest(dds_ipsc, quiet = TRUE)

res_pmg_vs_ipsc     <- audit_coef(dds_ipsc, "iPSC", "Primary_Microglia",
                                  "RUVSeq_all82: Primary_Microglia vs iPSC", 0.001, 3.0)
res_ipsdmig_vs_ipsc <- audit_coef(dds_ipsc, "iPSC", "iPSdMiG",
                                  "RUVSeq_all82: iPSdMiG vs iPSC", 0.001, 3.0)

out <- list(
  pmcid = "PMC9902330",
  doi = "10.1007/s12015-022-10433-w",
  accession = "GSE178846",
  packages = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  group_counts = as.list(table(cd_all$celltype)),
  ruv_all82_ipsdmig_vs_pmg = res_ipsdmig_vs_pmg,
  ruv_all82_pmg_vs_ipsc = res_pmg_vs_ipsc,
  ruv_all82_ipsdmig_vs_ipsc = res_ipsdmig_vs_ipsc
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
cat("Saved JSON to:", out_json, "\n")
