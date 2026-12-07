#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9304985)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9304985
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9304985 (Gorelick et al., Nature Metabolism 2021)
# ==============================================================================
# PMCID:        PMC9304985
# DOI:          10.1038/s42255-021-00378-8
# Journal:      Nature Metabolism (2021-04-08)
# Accession:    GitHub reznik-lab/mtdna-mutations (r/do/run_diffexp.R +
#                 data/processed_data/sample_hotspot_status_tcga_precalculated.txt +
#                 data/original_data/data_samples_tcga.txt.gz)
#               GDC PanCanAtlas RSEM counts:
#                 https://api.gdc.cancer.gov/data/3586c0da-64d0-4b74-a449-5ff4d9136611
#                 (EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv)
# Design:       ~ affected (exact author formula in r/do/run_diffexp.R L56, L78)
#               Tested across all 15 TCGA cancer types with >=5 wt & >=5 truncating
#               mtDNA variants (all 15 have at least one arm >= 7; 12/15 have both
#               arms >= 7; up to N=345 Breast, N=279 Colorectal, N=247 RCC), plus
#               Colorectal Cancer VUS (N=377) and MT-ND1 R25Q (Fig. 2j).
# Shrinkage:    lfcShrink(dds, coef = "affectedTRUE", type = "apeglm")
#               Authors also compute GSEA ranking stat = -log10(padj) * sign(LFC).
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

base_dir  <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9304985"))
repo_dir  <- file.path(base_dir, "repo")
rsem_file <- file.path(base_dir, "gdc", "EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv")
out_json  <- Sys.getenv("OUT_JSON", file.path(base_dir, "replay_PMC9304985.json"))

hotspot_file <- file.path(repo_dir, "data/processed_data/sample_hotspot_status_tcga_precalculated.txt")
clin_file    <- file.path(repo_dir, "data/original_data/data_samples_tcga.txt.gz")
stopifnot(file.exists(rsem_file), file.exists(hotspot_file), file.exists(clin_file))

# --- 1. Exact author preprocessing from r/do/run_diffexp.R (L30-48) ---
cat("Loading author TCGA mtDNA genotype & sample metadata...\n")
sample_hotspot_status_data <- fread(hotspot_file)
clin_data <- fread(clin_file, select = c("PATIENT_ID", "rna_available"))

cat("Loading PanCanAtlas RSEM matrix (exact author filtering)...\n")
cnt_dt <- fread(rsem_file)
cnt_dt <- cnt_dt[!grepl("[?]", gene_id), ]
genes  <- cnt_dt$gene_id
cnt_mat <- as.matrix(round(cnt_dt[, 2:ncol(cnt_dt), with = FALSE]))
rm(cnt_dt); gc(verbose = FALSE)
rownames(cnt_mat) <- genes
colnames(cnt_mat) <- strtrim(colnames(cnt_mat), 12)
cnt_mat[cnt_mat < 0] <- NA
rowmeans <- rowMeans(cnt_mat)
keep_non_na <- !is.na(rowmeans)
cnt_mat <- cnt_mat[keep_non_na, , drop = FALSE]
cnt_zeros <- rowSums(cnt_mat == 0)
cnt_mat <- cnt_mat[cnt_zeros == 0, , drop = FALSE]
storage.mode(cnt_mat) <- "integer"
cat(sprintf("Filtered RSEM matrix (exact run_diffexp.R): %d genes x %d cols\n",
            nrow(cnt_mat), ncol(cnt_mat)))

# --- Helper: audit a single cancer type + variant class ---
audit_cohort <- function(cancer_type, coldata_df, cnt_sub, label) {
  coldata2 <- coldata_df
  coldata2$affected <- factor(coldata2$status == "affected", levels = c(FALSE, TRUE))
  n_aff <- sum(coldata2$affected == TRUE)
  n_wt  <- sum(coldata2$affected == FALSE)

  dds <- DESeqDataSetFromMatrix(countData = cnt_sub[, rownames(coldata2), drop = FALSE],
                                colData = coldata2, design = ~ affected)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "affected_TRUE_vs_FALSE"
  if (!coef_name %in% resultsNames(dds)) {
    coef_name <- grep("^affected", resultsNames(dds), value = TRUE)[1]
  }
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
  mm <- model.matrix(~ affected, data = coldata2)
  dge <- DGEList(counts = counts(dds))
  dge <- calcNormFactors(dge)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (raw)
  norm_cnt <- counts(dds, normalized = TRUE)
  pos_idx <- which(coldata2$affected == TRUE)
  neg_idx <- which(coldata2$affected == FALSE)
  calc_auc <- function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    n1 <- length(pos_idx); n0 <- length(neg_idx)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  # Authors' recomputed BH padj (run_diffexp.R L84-85: padj <- p.adjust(pvalue, 'BH'))
  padj_author <- rep(NA_real_, nrow(dds))
  ok_p <- !is.na(res_buggy$pvalue)
  padj_author[ok_p] <- p.adjust(res_buggy$pvalue[ok_p], method = "BH")

  syms <- vapply(strsplit(rownames(dds), "|", fixed = TRUE), `[[`, character(1), 1)
  df <- data.frame(
    gene         = rownames(dds),
    symbol       = syms,
    baseMean     = res_buggy$baseMean,
    lfc_unshrunk = res_unshrunk$log2FoldChange,
    lfc_buggy    = res_buggy$log2FoldChange,
    lfc_fixed    = res_fixed$log2FoldChange,
    padj         = res_buggy$padj,
    padj_author  = padj_author,
    pvalue       = res_buggy$pvalue,
    replaced     = replaced_flag,
    max_cooks    = if ("maxCooks" %in% colnames(mcols(dds))) mcols(dds)$maxCooks else NA_real_,
    voom_lfc     = voom_lfc[rownames(dds)],
    stringsAsFactors = FALSE
  )
  df$abs_delta <- abs(df$lfc_buggy - df$lfc_fixed)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)

  sig <- !is.na(df$padj) & df$padj < 0.05
  sig_auth <- !is.na(df$padj_author) & df$padj_author < 0.05
  sig_flips <- df[sig & df$sign_flip, , drop = FALSE]
  sig_delta1 <- df[sig & !is.na(df$abs_delta) & df$abs_delta >= 1, , drop = FALSE]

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

  sig_df <- df[sig & !is.na(df$abs_delta), , drop = FALSE]
  max_abs_delta_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta) else 0

  top_flips_list <- if (nrow(sig_flips) > 0) {
    h <- head(sig_flips, 15)
    lapply(seq_len(nrow(h)), function(i) {
      r <- h[i, ]
      list(
        gene = r$gene, symbol = r$symbol, padj = r$padj, padj_author = r$padj_author,
        lfc_unshrunk = r$lfc_unshrunk, lfc_buggy = r$lfc_buggy, lfc_fixed = r$lfc_fixed,
        abs_delta = r$abs_delta, voom_lfc = r$voom_lfc, wilcox_auc = r$wilcox_auc,
        baseMean = r$baseMean, max_cooks = r$max_cooks
      )
    })
  } else list()

  cat(sprintf("  %-34s N=%3d (wt=%3d, aff=%3d) | repl=%4d | sig05=%4d | flips=%3d | sig_flips=%2d (auth=%2d) | d>=1=%2d | max|d|=%.3f | voom=%d/%d | wilcox=%d/%d\n",
              label, nrow(coldata2), n_wt, n_aff, sum(replaced_flag), sum(sig),
              sum(df$sign_flip), nrow(sig_flips), sum(sig_auth & df$sign_flip),
              nrow(sig_delta1), max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    label = label,
    cancer_type = cancer_type,
    n_samples = nrow(coldata2),
    n_wt = n_wt,
    n_affected = n_aff,
    n_genes_tested = sum(ok_p),
    n_replaced = sum(replaced_flag),
    n_sig_padj05 = sum(sig),
    n_sig_padj05_author = sum(sig_auth),
    n_total_flips = sum(df$sign_flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_flips_author = sum(sig_auth & df$sign_flip),
    n_sig_delta_ge_1 = nrow(sig_delta1),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = voom_fixed,
    voom_total = voom_total,
    wilcox_fixed = wilcox_fixed,
    wilcox_total = wilcox_total,
    top_sig_flips = top_flips_list
  )
}

# --- 2. Build Truncating cohort table (exact run_diffexp.R L144-180) ---
build_coldata <- function(variant_mode) {
  info <- copy(sample_hotspot_status_data)
  info$PATIENT_ID <- strtrim(info$Tumor_Sample_Barcode, 12)
  info <- merge(copy(clin_data), info, by = "PATIENT_ID", all.x = TRUE)
  info <- info[rna_available == TRUE, ]
  info$status <- NA_character_
  info[annotation_postfilter == "Wildtype", status := "wildtype"]
  if (variant_mode == "Truncating") {
    info[annotation_postfilter == "Truncating", status := "affected"]
  } else if (variant_mode == "VUS") {
    info[annotation_postfilter == "VUS", status := "affected"]
  } else if (variant_mode == "R25Q") {
    info <- info[maintype == "Colorectal Cancer", ]
    info[truncating == FALSE & trna == FALSE & rrna == FALSE & `SNV MT-ND1 p.R25` == 1, status := "affected"]
  }
  cd <- info[status %in% c("wildtype", "affected"), .(PATIENT_ID, maintype, status)]
  cd <- cd[!duplicated(PATIENT_ID), ]
  valid <- sort(intersect(colnames(cnt_mat), cd$PATIENT_ID))
  cd <- as.data.frame(cd[PATIENT_ID %in% valid, ])
  rownames(cd) <- cd$PATIENT_ID
  cd$PATIENT_ID <- NULL
  cd
}

cd_trunc <- build_coldata("Truncating")
tbl_trunc <- as.data.frame.matrix(xtabs(~ maintype + status, data = cd_trunc))
tbl_trunc <- tbl_trunc[tbl_trunc$affected >= 5 & tbl_trunc$wildtype >= 5, , drop = FALSE]
tbl_trunc$N <- tbl_trunc$wildtype + tbl_trunc$affected
tbl_trunc <- tbl_trunc[order(-tbl_trunc$N), , drop = FALSE]

cat("\n=== Running ALL 15 Truncating vs Wildtype TCGA cohorts ===\n")
trunc_results <- list()
for (ct in rownames(tbl_trunc)) {
  sub_cd <- cd_trunc[cd_trunc$maintype == ct, , drop = FALSE]
  idx <- match(rownames(sub_cd), colnames(cnt_mat))
  sub_cnt <- cnt_mat[, idx, drop = FALSE]
  colnames(sub_cnt) <- rownames(sub_cd)
  trunc_results[[ct]] <- audit_cohort(ct, sub_cd, sub_cnt, paste0("Truncating: ", ct))
}

cat("\n=== Running Colorectal Cancer VUS & MT-ND1 R25Q (Fig 2j / Fig 4) ===\n")
cd_vus <- build_coldata("VUS")
sub_cd_crc_vus <- cd_vus[cd_vus$maintype == "Colorectal Cancer", , drop = FALSE]
idx_v <- match(rownames(sub_cd_crc_vus), colnames(cnt_mat))
sub_cnt_v <- cnt_mat[, idx_v, drop = FALSE]; colnames(sub_cnt_v) <- rownames(sub_cd_crc_vus)
res_crc_vus <- audit_cohort("Colorectal Cancer", sub_cd_crc_vus, sub_cnt_v, "VUS: Colorectal Cancer")

cd_r25q <- build_coldata("R25Q")
idx_r <- match(rownames(cd_r25q), colnames(cnt_mat))
sub_cnt_r <- cnt_mat[, idx_r, drop = FALSE]; colnames(sub_cnt_r) <- rownames(cd_r25q)
res_crc_r25q <- audit_cohort("Colorectal Cancer", cd_r25q, sub_cnt_r, "R25Q: Colorectal Cancer")

# Pick primary cohort = Truncating cohort with largest n_sig_flips (ties by max_abs_delta_sig, then N)
sf_vec <- vapply(trunc_results, function(x) x$n_sig_flips, integer(1))
md_vec <- vapply(trunc_results, function(x) x$max_abs_delta_sig, numeric(1))
best_ct <- names(trunc_results)[order(-sf_vec, -md_vec)][1]
cat(sprintf("\nSummary across 15 Truncating cohorts: total_sig_flips=%d, cohorts_with_sig_flips=%d/15, top_cohort=%s (%d sig_flips)\n",
            sum(sf_vec), sum(sf_vec > 0), best_ct, sf_vec[best_ct]))

out <- list(
  pmcid = "PMC9304985",
  doi = "10.1038/s42255-021-00378-8",
  accession = "GitHub reznik-lab/mtdna-mutations + GDC PanCanAtlas RSEM (3586c0da-64d0-4b74-a449-5ff4d9136611)",
  packages = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  n_genes_filtered = nrow(cnt_mat),
  truncating_summary = list(
    n_cohorts = length(trunc_results),
    cohorts_with_sig_flips = sum(sf_vec > 0),
    total_sig_flips_sum = sum(sf_vec),
    primary_cohort = best_ct
  ),
  truncating_cohorts = trunc_results,
  colorectal_vus = res_crc_vus,
  colorectal_r25q = res_crc_r25q
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
cat("Saved JSON to:", out_json, "\n")
