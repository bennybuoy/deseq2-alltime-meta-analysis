#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7431518)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7431518
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC7431518 (Desai et al., Frontiers in Oncology 2020)
# ==============================================================================
# PMCID:        PMC7431518
# DOI:          10.3389/fonc.2020.01383
# Journal:      Frontiers in Oncology (2020-08-11)
# Accession:    GEO GSE155210 (SuperSeries) -> GSE143630 (mRNA SubSeries, n = 44)
#               Raw HTSeq counts: GSE143630_RCC_htseq_counts.txt.gz
# Design:       ~ stage + gender + metastatic (exact author covariate model)
#               Cell sizes: Stage1_M_No=10, Stage1_M_Yes=10, Stage2_M_No=8,
#                           Stage2_M_Yes=8, Stage1_F_No=3, Stage1_F_Yes=1,
#                           Stage2_F_No=2, Stage2_F_Yes=2 (4 cells >= 7!)
# Shrinkage:    lfcShrink(dds, coef = "metastatic_Yes_vs_No", type = "apeglm")
# Bug Audited:  DESeq2 Cook's-replacement split-brain in lfcShrink(type="apeglm")
#               Default (buggy ❌): lfcShrink reads raw counts(dds) instead of
#               assays(dds)[["replaceCounts"]].
#               Fixed   (fixed ✅): dds_rep <- dds;
#                 if ("replaceCounts" %in% assayNames(dds_rep))
#                   counts(dds_rep) <- counts(dds, replaced = TRUE)
#                 lfcShrink(dds_rep, ...)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv("DATA_DIR", file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7431518"))
out_json <- Sys.getenv("OUT_JSON", file.path(data_dir, "replay_PMC7431518.json"))

counts_file <- file.path(data_dir, "GSE143630_RCC_htseq_counts.txt.gz")
matrix_file <- file.path(data_dir, "GSE143630_series_matrix.txt.gz")

stopifnot(file.exists(counts_file), file.exists(matrix_file))

# --- 1. Parse GSE143630 series matrix metadata ---
lines <- readLines(gzfile(matrix_file))
sample_lines <- lines[grepl("^!Sample_", lines)]
parse_geo_row <- function(prefix, idx = 1) {
  hits <- sample_lines[startsWith(sample_lines, prefix)]
  parts <- strsplit(hits[idx], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", parts)
}

titles <- parse_geo_row("!Sample_title")
gsms   <- parse_geo_row("!Sample_geo_accession")
char_lines <- sample_lines[startsWith(sample_lines, "!Sample_characteristics_ch1")]
parse_char <- function(key) {
  for (cl in char_lines) {
    vals <- gsub('^"|"$', "", strsplit(cl, "\t", fixed = TRUE)[[1]][-1])
    if (all(grepl(paste0("^", key, ": "), vals))) {
      return(sub(paste0("^", key, ": "), "", vals))
    }
  }
  stop("Characteristic not found: ", key)
}

coldata <- data.frame(
  gsm        = gsms,
  sample     = titles,
  metastatic = factor(parse_char("metastatic"), levels = c("No", "Yes")),
  stage      = factor(paste0("Stage", parse_char("tumor stage")), levels = c("Stage1", "Stage2")),
  gender     = factor(parse_char("gender"), levels = c("F", "M")),
  stringsAsFactors = FALSE
)
rownames(coldata) <- coldata$sample

# --- 2. Load raw HTSeq integer counts ---
raw_df <- read.table(gzfile(counts_file), header = TRUE, row.names = 1,
                     check.names = FALSE, quote = "\"")
# Strip HTSeq summary rows (__no_feature, __ambiguous, etc.)
raw_df <- raw_df[!grepl("^__", rownames(raw_df)), , drop = FALSE]
stopifnot(all(rownames(coldata) %in% colnames(raw_df)))
cnt <- as.matrix(raw_df[, rownames(coldata)])
storage.mode(cnt) <- "integer"

cat(sprintf("Loaded GSE143630: %d genes x %d samples\n", nrow(cnt), ncol(cnt)))
cat("Design cell counts (stage x gender x metastatic):\n")
print(table(coldata$stage, coldata$gender, coldata$metastatic))

# --- Helper: run paired buggy vs fixed audit on a DESeqDataSet + coef ---
audit_contrast <- function(dds, coef_name, group_var, pos_level, neg_level,
                           design_mat_voom, voom_coef, padj_alpha = 0.05) {
  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
    as.logical(mcols(dds)$replace)
  } else {
    rep(FALSE, nrow(dds))
  }
  replaced_flag[is.na(replaced_flag)] <- FALSE

  # Limma-voom orthogonal check on raw counts
  dge <- DGEList(counts = counts(dds))
  keep_v <- rowSums(counts(dds)) > 0
  dge_sub <- dge[keep_v, , keep.lib.sizes = FALSE]
  dge_sub <- calcNormFactors(dge_sub)
  v <- voom(dge_sub, design_mat_voom, plot = FALSE)
  fit <- eBayes(lmFit(v, design_mat_voom))
  tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
  voom_lfc[rownames(tt)] <- tt$logFC

  # Wilcoxon AUC on DESeq2 normalized counts (raw)
  norm_cnt <- counts(dds, normalized = TRUE)
  grp <- colData(dds)[[group_var]]
  pos_idx <- which(grp == pos_level)
  neg_idx <- which(grp == neg_level)
  calc_auc <- function(x) {
    r <- rank(c(x[pos_idx], x[neg_idx]))
    n1 <- length(pos_idx); n0 <- length(neg_idx)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }

  df <- data.frame(
    gene          = rownames(dds),
    baseMean      = res_buggy$baseMean,
    lfc_unshrunk  = res_unshrunk$log2FoldChange,
    lfc_buggy     = res_buggy$log2FoldChange,
    lfc_fixed     = res_fixed$log2FoldChange,
    padj          = res_buggy$padj,
    pvalue        = res_buggy$pvalue,
    replaced      = replaced_flag,
    max_cooks     = if ("maxCooks" %in% colnames(mcols(dds))) mcols(dds)$maxCooks else NA_real_,
    voom_lfc      = voom_lfc[rownames(dds)],
    stringsAsFactors = FALSE
  )
  df$abs_delta <- abs(df$lfc_buggy - df$lfc_fixed)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)

  tested <- !is.na(df$pvalue)
  sig <- !is.na(df$padj) & df$padj < padj_alpha
  sig_flips <- df[sig & df$sign_flip, , drop = FALSE]
  sig_delta1 <- df[sig & !is.na(df$abs_delta) & df$abs_delta >= 1, , drop = FALSE]

  # Compute Wilcoxon AUC for all sig_flips (and top shifted sig genes)
  if (nrow(sig_flips) > 0) {
    sig_flips$wilcox_auc <- vapply(sig_flips$gene, function(g) calc_auc(norm_cnt[g, ]), numeric(1))
    sig_flips <- sig_flips[order(-sig_flips$abs_delta), , drop = FALSE]
    voom_ok <- !is.na(sig_flips$voom_lfc) & sig_flips$voom_lfc != 0
    voom_fixed <- sum(sign(sig_flips$voom_lfc[voom_ok]) == sign(sig_flips$lfc_fixed[voom_ok]))
    voom_total <- sum(voom_ok)
    w_dir <- sign(sig_flips$wilcox_auc - 0.5)
    w_ok <- !is.na(w_dir) & w_dir != 0
    wilcox_fixed <- sum(w_dir[w_ok] == sign(sig_flips$lfc_fixed[w_ok]))
    wilcox_total <- sum(w_ok)
  } else {
    sig_flips$wilcox_auc <- numeric(0)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
  }

  # Published cross-check metrics (padj < 0.05 & |LFC| > 1)
  n_sig_buggy_lfc1 <- sum(sig & !is.na(df$lfc_buggy) & abs(df$lfc_buggy) > 1)
  n_sig_fixed_lfc1 <- sum(sig & !is.na(df$lfc_fixed) & abs(df$lfc_fixed) > 1)
  n_sig_up_buggy   <- sum(sig & !is.na(df$lfc_buggy) & df$lfc_buggy > 0)
  n_sig_down_buggy <- sum(sig & !is.na(df$lfc_buggy) & df$lfc_buggy < 0)
  n_sig_up_fixed   <- sum(sig & !is.na(df$lfc_fixed) & df$lfc_fixed > 0)
  n_sig_down_fixed <- sum(sig & !is.na(df$lfc_fixed) & df$lfc_fixed < 0)

  top_flips_list <- if (nrow(sig_flips) > 0) {
    head_df <- head(sig_flips, 20)
    lapply(seq_len(nrow(head_df)), function(i) {
      r <- head_df[i, ]
      list(
        gene         = r$gene,
        padj         = r$padj,
        lfc_unshrunk = r$lfc_unshrunk,
        lfc_buggy    = r$lfc_buggy,
        lfc_fixed    = r$lfc_fixed,
        abs_delta    = r$abs_delta,
        voom_lfc     = r$voom_lfc,
        wilcox_auc   = r$wilcox_auc,
        baseMean     = r$baseMean,
        max_cooks    = r$max_cooks
      )
    })
  } else list()

  # Also capture top shifted significant genes even if not sign-flipped
  sig_df <- df[sig & !is.na(df$abs_delta), , drop = FALSE]
  max_abs_delta_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta) else 0
  top_shifts <- head(sig_df[order(-sig_df$abs_delta), , drop = FALSE], 10)
  top_shifts_list <- if (nrow(top_shifts) > 0) {
    lapply(seq_len(nrow(top_shifts)), function(i) {
      r <- top_shifts[i, ]
      list(
        gene = r$gene, padj = r$padj, lfc_buggy = r$lfc_buggy,
        lfc_fixed = r$lfc_fixed, abs_delta = r$abs_delta,
        sign_flip = r$sign_flip, replaced = r$replaced,
        voom_lfc = r$voom_lfc, baseMean = r$baseMean
      )
    })
  } else list()

  list(
    contrast           = coef_name,
    n_genes_tested     = sum(tested),
    n_replaced         = sum(replaced_flag),
    n_sig_padj05       = sum(sig),
    n_sig_up_buggy     = n_sig_up_buggy,
    n_sig_down_buggy   = n_sig_down_buggy,
    n_sig_up_fixed     = n_sig_up_fixed,
    n_sig_down_fixed   = n_sig_down_fixed,
    n_sig_lfc1_buggy   = n_sig_buggy_lfc1,
    n_sig_lfc1_fixed   = n_sig_fixed_lfc1,
    n_total_flips      = sum(df$sign_flip),
    n_sig_flips        = nrow(sig_flips),
    n_sig_delta_ge_1   = nrow(sig_delta1),
    max_abs_delta_sig  = max_abs_delta_sig,
    voom_fixed         = voom_fixed,
    voom_total         = voom_total,
    wilcox_fixed       = wilcox_fixed,
    wilcox_total       = wilcox_total,
    top_sig_flips      = top_flips_list,
    top_sig_shifts     = top_shifts_list,
    df_sig_markers     = df[df$gene %in% c("MZB1", "IL1R2", "TGFBI", "SLC38A5", "XIST", "UTY", "DDX3Y", "USP9Y", "RPS4Y1"),
                            c("gene", "padj", "lfc_buggy", "lfc_fixed", "abs_delta", "replaced")]
  )
}

# --- 3. Primary model: ~ stage + gender + metastatic (exact paper model) ---
dds_main <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata,
                                   design = ~ stage + gender + metastatic)
# Keep genes with >0 total counts (DESeq2 default handles all-zero rows identically)
dds_main <- dds_main[rowSums(counts(dds_main)) > 0, ]
dds_main <- DESeq(dds_main, quiet = TRUE)

mm_main <- model.matrix(~ stage + gender + metastatic, data = coldata)
res_meta   <- audit_contrast(dds_main, "metastatic_Yes_vs_No", "metastatic", "Yes", "No", mm_main, "metastaticYes")
res_stage  <- audit_contrast(dds_main, "stage_Stage2_vs_Stage1", "stage", "Stage2", "Stage1", mm_main, "stageStage2")
res_gender <- audit_contrast(dds_main, "gender_M_vs_F", "gender", "M", "F", mm_main, "genderM")

# --- 4. Secondary sensitivity: univariate ~ metastatic (n=21 vs 23) ---
dds_uni <- DESeqDataSetFromMatrix(countData = cnt, colData = coldata, design = ~ metastatic)
dds_uni <- dds_uni[rowSums(counts(dds_uni)) > 0, ]
dds_uni <- DESeq(dds_uni, quiet = TRUE)
mm_uni  <- model.matrix(~ metastatic, data = coldata)
res_uni <- audit_contrast(dds_uni, "metastatic_Yes_vs_No", "metastatic", "Yes", "No", mm_uni, "metastaticYes")

# --- 5. Print summary and save JSON ---
cat("\n=== PRIMARY (~ stage + gender + metastatic): metastatic_Yes_vs_No ===\n")
cat(sprintf("n_tested=%d | n_replaced=%d | n_sig=%d (up=%d, down=%d; pub=131: 125 up, 6 down)\n",
            res_meta$n_genes_tested, res_meta$n_replaced, res_meta$n_sig_padj05,
            res_meta$n_sig_up_buggy, res_meta$n_sig_down_buggy))
cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f\n",
            res_meta$n_total_flips, res_meta$n_sig_flips, res_meta$n_sig_delta_ge_1, res_meta$max_abs_delta_sig))
cat(sprintf("voom=%d/%d | wilcox=%d/%d\n", res_meta$voom_fixed, res_meta$voom_total,
            res_meta$wilcox_fixed, res_meta$wilcox_total))
if (length(res_meta$top_sig_flips) > 0) {
  cat("Top sig flips:\n")
  for (x in head(res_meta$top_sig_flips, 10)) {
    cat(sprintf("  %-12s padj=%.3e  buggy=%+.3f  fixed=%+.3f  |d|=%.3f  voom=%+.3f  auc=%.3f\n",
                x$gene, x$padj, x$lfc_buggy, x$lfc_fixed, x$abs_delta, x$voom_lfc, x$wilcox_auc))
  }
}

cat("\n=== STAGE (stage_Stage2_vs_Stage1; pub: 267 with |LFC|>1, padj<0.05) ===\n")
cat(sprintf("n_sig=%d | n_sig_lfc1(buggy)=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
            res_stage$n_sig_padj05, res_stage$n_sig_lfc1_buggy, res_stage$n_sig_flips,
            res_stage$n_sig_delta_ge_1, res_stage$max_abs_delta_sig,
            res_stage$voom_fixed, res_stage$voom_total, res_stage$wilcox_fixed, res_stage$wilcox_total))

cat("\n=== GENDER (gender_M_vs_F; pub: 166 with |LFC|>1, padj<0.05) ===\n")
cat(sprintf("n_sig=%d | n_sig_lfc1(buggy)=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
            res_gender$n_sig_padj05, res_gender$n_sig_lfc1_buggy, res_gender$n_sig_flips,
            res_gender$n_sig_delta_ge_1, res_gender$max_abs_delta_sig,
            res_gender$voom_fixed, res_gender$voom_total, res_gender$wilcox_fixed, res_gender$wilcox_total))

cat("\n=== UNIVARIATE (~ metastatic) ===\n")
cat(sprintf("n_replaced=%d | n_sig=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
            res_uni$n_replaced, res_uni$n_sig_padj05, res_uni$n_sig_flips,
            res_uni$n_sig_delta_ge_1, res_uni$max_abs_delta_sig,
            res_uni$voom_fixed, res_uni$voom_total, res_uni$wilcox_fixed, res_uni$wilcox_total))

out <- list(
  pmcid = "PMC7431518",
  doi = "10.3389/fonc.2020.01383",
  accession = "GSE155210 / GSE143630",
  packages = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma")),
    edgeR = as.character(packageVersion("edgeR"))
  ),
  n_samples = ncol(cnt),
  n_genes_nonzero = nrow(dds_main),
  cell_counts = as.list(as.data.frame(table(stage = coldata$stage, gender = coldata$gender, metastatic = coldata$metastatic))),
  primary_metastatic = res_meta,
  secondary_stage = res_stage,
  secondary_gender = res_gender,
  sensitivity_univariate = res_uni
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null")
cat("Saved JSON to:", out_json, "\n")
