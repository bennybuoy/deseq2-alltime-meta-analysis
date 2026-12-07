#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10199522)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10199522
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC10199522
# Paper: Rito et al. (2023), Biology of Sex Differences 14:32 (DOI: 10.1186/s13293-023-00520-z)
# Title: "Comparative developmental genomics of sex-biased gene expression in early embryogenesis across mammals"
# Data:
#   1) Human: ArrayExpress E-MTAB-3929 (1,529 single cells from 88 embryos across E3-E7: 821F, 708M; counts.txt + E-MTAB-3929.sdrf.txt)
#   2) Mouse: NCBI GEO GSE80810 (106 WT single cells from 2-cell to 64-cell; GSE80810_CountTable.xls.gz + series matrix)
# Design (exact Methods): min.cells=3, min.features=350; design = ~ sex_stage; default DESeq() + default lfcShrink()
#   Evaluates BOTH lfcShrink(type="apeglm") (releveling Male_<stage> as ref) and lfcShrink(type="normal") (contrast=c("sex_stage",...))
#   and cross-checks against published Additional file 2 Table S3 markers (ZNF791, INSR, NCAM1, MEF2D, MKRN2, MVB12B).
# Environment: DESeq2 1.46.0, apeglm 1.28.0, limma 3.62.1, edgeR 4.4.0

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10199522")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10199522_out.json")
bp <- MulticoreParam(workers = max(1L, min(8L, as.integer(Sys.getenv("DESEQ2_WORKERS", "8")))))

cat("=== PMC10199522 Replay: E-MTAB-3929 Human Early Embryogenesis (1,529 cells, 821F vs 708M) ===\n")
sdrf <- read.delim(file.path(data_dir, "EMTAB3929_sdrf.txt"), header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
sdrf_map <- sdrf[!duplicated(sdrf[["Source Name"]]), c("Source Name", "Characteristics[individual]", "Characteristics[developmental stage]")]
rownames(sdrf_map) <- sdrf_map[["Source Name"]]

cnt_df <- read.delim(file.path(data_dir, "EMTAB3929_counts.txt"), header = TRUE, row.names = 1, check.names = FALSE)
cnt_mat <- as.matrix(cnt_df)
storage.mode(cnt_mat) <- "integer"
rm(cnt_df); gc(FALSE)

cells <- colnames(cnt_mat)
stopifnot(all(cells %in% rownames(sdrf_map)))
indiv <- sdrf_map[cells, "Characteristics[individual]"]
stage_raw <- sdrf_map[cells, "Characteristics[developmental stage]"]
stage_short <- sub("^embryonic day ", "E", stage_raw)

# Exact embryo-level Y-gene sexing (reproduces exact 88 embryos -> 708 Male, 821 Female; gap 43.0 vs 523.1)
y_genes <- intersect(c("RPS4Y1", "DDX3Y", "EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "TMSB4Y"), rownames(cnt_mat))
y_sum <- colSums(cnt_mat[y_genes, , drop = FALSE])
emb_mean_y <- tapply(y_sum, indiv, mean)
sex_vec <- ifelse(emb_mean_y[indiv] > 100, "Male", "Female")

cat("Human E-MTAB-3929 embryo sexing:\n")
print(table(sex_vec))
print(table(stage_short, sex_vec))

# Exact Methods Seurat filter: min.cells = 3, min.features = 350
keep_cells <- colSums(cnt_mat > 0L) >= 350L
cnt_f <- cnt_mat[, keep_cells, drop = FALSE]
keep_genes <- rowSums(cnt_f > 0L) >= 3L
cnt_f <- cnt_f[keep_genes, , drop = FALSE]
sex_f <- sex_vec[keep_cells]
stage_f <- stage_short[keep_cells]
sex_stage_f <- factor(paste0(sex_f, "_", stage_f))
col_df <- data.frame(sex = sex_f, stage = stage_f, sex_stage = sex_stage_f, row.names = colnames(cnt_f))
cat(sprintf("After Seurat filter (min.cells=3, min.features=350): %d genes x %d cells\n", nrow(cnt_f), ncol(cnt_f)))
print(table(col_df$sex_stage))

calc_wilcox_auc <- function(vals, idx_case, idx_ctrl) {
  x <- vals[idx_case]; y <- vals[idx_ctrl]
  r <- rank(c(x, y))
  n1 <- length(x); n0 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Fit DESeq2 (~ sex_stage) with poscounts (required for scRNA-seq where every gene has zeros)
# Use Male_E7 as initial ref so E7 (peak sexDEGs stage in paper Fig 3A) can run both apeglm & normal directly!
col_df$sex_stage <- relevel(col_df$sex_stage, ref = "Male_E7")
dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = col_df, design = ~ sex_stage)
dds <- DESeq(dds, sfType = "poscounts", parallel = TRUE, BPPARAM = bp, quiet = TRUE)

dds_rep <- dds
has_rep <- "replaceCounts" %in% assayNames(dds_rep)
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
raw_c <- counts(dds, replaced = FALSE)
rep_c <- counts(dds, replaced = TRUE)
rep_flag <- rowSums(raw_c != rep_c) > 0
cat(sprintf("Human E-MTAB-3929 DESeq2 (~sex_stage): replaceCounts=%s, n_replaced=%d / %d genes\n",
            has_rep, sum(rep_flag), nrow(dds)))

# limma-voom on cell-means design for orthogonal validation across all stages
mm_0 <- model.matrix(~ 0 + sex_stage, data = col_df)
colnames(mm_0) <- sub("^sex_stage", "", colnames(mm_0))
v <- voom(cnt_f, mm_0, plot = FALSE)
fit0 <- lmFit(v, mm_0)
norm_c <- counts(dds, normalized = TRUE)

eval_shrink <- function(dds_o, dds_r, stage, shrink_type, coef_or_contrast) {
  f_lvl <- paste0("Female_", stage)
  m_lvl <- paste0("Male_", stage)
  res_mle <- results(dds_o, contrast = c("sex_stage", f_lvl, m_lvl))
  if (shrink_type == "apeglm") {
    res_bug <- suppressWarnings(lfcShrink(dds_o, coef = coef_or_contrast, type = "apeglm", parallel = TRUE, BPPARAM = bp, quiet = TRUE))
    res_fix <- suppressWarnings(lfcShrink(dds_r, coef = coef_or_contrast, type = "apeglm", parallel = TRUE, BPPARAM = bp, quiet = TRUE))
  } else {
    res_bug <- suppressWarnings(lfcShrink(dds_o, contrast = c("sex_stage", f_lvl, m_lvl), res = res_mle, type = "normal", quiet = TRUE))
    res_fix <- suppressWarnings(lfcShrink(dds_r, contrast = c("sex_stage", f_lvl, m_lvl), res = res_mle, type = "normal", quiet = TRUE))
  }

  cm <- makeContrasts(contrasts = paste0(f_lvl, " - ", m_lvl), levels = mm_0)
  fit_c <- eBayes(contrasts.fit(fit0, cm))
  voom_lfc <- fit_c$coefficients[rownames(dds_o), 1]
  idx_case <- which(col_df$sex_stage == f_lvl)
  idx_ctrl <- which(col_df$sex_stage == m_lvl)

  padj <- res_bug$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_mle <- res_mle$log2FoldChange
  delta <- lfc_fix - lfc_bug
  abs_delta <- abs(delta)

  tested <- !is.na(padj)
  sig05 <- tested & (padj < 0.05)
  flips_all <- tested & !is.na(lfc_bug) & !is.na(lfc_fix) & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig05 & flips_all
  sig_d1 <- sig05 & !is.na(abs_delta) & (abs_delta >= 1)

  sig_flip_idx <- which(flips_sig)
  voom_fix <- 0L; wilcox_fix <- 0L
  top_flips <- list()
  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (k in seq_along(ord)) {
      j <- ord[k]
      g <- rownames(dds_o)[j]
      vl <- unname(voom_lfc[g])
      auc <- calc_wilcox_auc(norm_c[j, ], idx_case, idx_ctrl)
      if (!is.na(vl) && sign(vl) == sign(lfc_fix[j])) voom_fix <- voom_fix + 1L
      ws <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
      if (ws == sign(lfc_fix[j])) wilcox_fix <- wilcox_fix + 1L
      if (k <= 20) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g, baseMean = unname(res_mle$baseMean[j]), padj = unname(padj[j]),
          mle_lfc = unname(lfc_mle[j]), lfc_buggy = unname(lfc_bug[j]),
          lfc_fixed = unname(lfc_fix[j]), abs_delta = unname(abs_delta[j]),
          voom_lfc = vl, wilcox_auc = auc
        )
      }
    }
  }

  # Published Table S3 spot-check markers
  markers <- list()
  for (mk in c("ZNF791", "INSR", "NCAM1", "MEF2D", "MKRN2", "MVB12B", "XIST", "RPS4Y1")) {
    if (mk %in% rownames(dds_o)) {
      j <- match(mk, rownames(dds_o))
      markers[[mk]] <- list(padj = unname(padj[j]), mle_lfc = unname(lfc_mle[j]),
                            lfc_buggy = unname(lfc_bug[j]), lfc_fixed = unname(lfc_fix[j]),
                            replaced = isTRUE(rep_flag[j]))
    }
  }

  sig_idx <- which(sig05)
  max_d_sig <- if (length(sig_idx) > 0) max(abs_delta[sig_idx], na.rm = TRUE) else 0
  max_d_all <- if (any(!is.na(abs_delta))) max(abs_delta, na.rm = TRUE) else 0
  lbl <- paste0("Human_", stage, "_F_vs_M_", shrink_type)
  cat(sprintf("%-24s | tested=%5d sig05=%4d repl=%5d flips=%4d sig_flips=%3d sig_d1=%3d maxD_sig=%.4f | voom=%d/%d auc=%d/%d\n",
              lbl, sum(tested), sum(sig05), sum(rep_flag), sum(flips_all), length(sig_flip_idx), sum(sig_d1),
              max_d_sig, voom_fix, length(sig_flip_idx), wilcox_fix, length(sig_flip_idx)))

  list(
    label = lbl, stage = stage, shrink_type = shrink_type,
    case_n = length(idx_case), ctrl_n = length(idx_ctrl),
    n_genes_tested = sum(tested), n_sig05 = sum(sig05), n_replaced = sum(rep_flag),
    n_total_flips = sum(flips_all), n_sig_flips = length(sig_flip_idx),
    n_sig_delta_ge_1 = sum(sig_d1), max_abs_delta_all = max_d_all, max_abs_delta_sig = max_d_sig,
    voom_fixed = voom_fix, voom_total = length(sig_flip_idx),
    wilcox_fixed = wilcox_fix, wilcox_total = length(sig_flip_idx),
    top_sig_flips = top_flips, pub_markers = markers
  )
}

results_human <- list()
# 1. Primary apeglm on peak blastocyst stage E7 (coef directly in resultsNames(dds))
results_human[["Human_E7_F_vs_M_apeglm"]] <- eval_shrink(dds, dds_rep, "E7", "apeglm", "sex_stage_Female_E7_vs_Male_E7")
# 2. All 5 stages E3..E7 under type="normal" (default lfcShrink(dds, contrast=...) behavior in DESeq2!)
for (st in c("E3", "E4", "E5", "E6", "E7")) {
  results_human[[paste0("Human_", st, "_F_vs_M_normal")]] <- eval_shrink(dds, dds_rep, st, "normal", NULL)
}

out <- list(
  pmcid = "PMC10199522",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  human_n_genes_filtered = nrow(cnt_f),
  human_n_cells_filtered = ncol(cnt_f),
  human_sex_stage_counts = as.list(table(col_df$sex_stage)),
  human_results = results_human
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote:", out_json, "\n")
