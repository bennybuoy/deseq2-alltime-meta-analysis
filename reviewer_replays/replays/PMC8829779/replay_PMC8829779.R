#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8829779)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8829779
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC8829779
# Citation : Tran E et al., iScience (2022) 25(2):103780
# DOI      : 10.1016/j.isci.2022.103780
# Title    : Development of human alveolar epithelial cell models to study
#            distal lung biology and disease
# Accession: GEO GSE164513 (SuperSeries GSE164515)
#            File: GSE164513_AEC_lines-HLF-Primary_AECs_raw_counts_table.csv.gz
#            (exact Partek Flow / STAR hg38 GENCODE v29 rounded integer raw
#             counts for all 17 in-house samples: 8 established AEC lines
#             [exact published reference group, n=8 >= 7], 6 primary AT1-like,
#             2 primary AT2, 1 lung fibroblast HLF-133)
# Design   : ~ group (reference = AEC_lines, n = 8)
# Shrinkage: lfcShrink(dds, coef = ..., type = "normal")  [explicit in Methods]
# Fix      : dds_rep <- dds; if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(jsonlite)
})

cat(sprintf("Versions: DESeq2=%s, limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("PMC8829779_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8829779"))
count_file <- file.path(data_dir, "GSE164513_raw_counts.csv.gz")

df <- read.delim(count_file, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
cts <- as.matrix(df[, -1])
rownames(cts) <- make.unique(as.character(df[[1]]))
stopifnot(all(cts == floor(cts)))

# Exact sample groupings from PMC8829779 Methods & Fig. 2
group_map <- c(
  "AEC.FT_rep1"        = "AEC_lines",
  "AEC.FT_rep2"        = "AEC_lines",
  "AEC.hTERT"          = "AEC_lines",
  "AEC.CDK4R24C"       = "AEC_lines",
  "AEC.CDK4R24C.hTERT" = "AEC_lines",
  "AEC.FT.ROCKinh"     = "AEC_lines",
  "AEC.ON"             = "AEC_lines",
  "AEC.TN"             = "AEC_lines",
  "AEC.aAT2"           = "AT2",
  "AEC.fAT2"           = "AT2",
  "AEC.aAT1D2"         = "AT1_like",
  "AEC.aAT1D4"         = "AT1_like",
  "AEC.aAT1D6"         = "AT1_like",
  "AEC.fAT1D2"         = "AT1_like",
  "AEC.fAT1D4"         = "AT1_like",
  "AEC.fAT1D6"         = "AT1_like",
  "HLF.133"            = "HLF"
)

stopifnot(all(colnames(cts) %in% names(group_map)))
coldata <- data.frame(
  sample = colnames(cts),
  group  = factor(group_map[colnames(cts)], levels = c("AEC_lines", "AT1_like", "AT2", "HLF")),
  row.names = colnames(cts)
)
print(table(coldata$group))

# Paper filter verbatim: "Genes with zero reads across samples were first filtered out"
keep <- rowSums(cts) > 0
cts_f <- cts[keep, , drop = FALSE]
cat(sprintf("Genes retained (rowSums > 0): %d\n", nrow(cts_f)))

dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = coldata, design = ~ group)
dds <- DESeq(dds)

has_rep <- "replaceCounts" %in% assayNames(dds)
n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
cat(sprintf("has_replaceCounts=%s, n_replaced=%d\n", has_rep, n_rep))

dds_rep <- dds
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

# Orthogonal comparator 1: limma-voom on same filtered counts & design
design <- model.matrix(~ group, data = coldata)
v <- voom(cts_f, design = design, plot = FALSE)
fit <- eBayes(lmFit(v, design))

# Normalized counts for orthogonal comparator 2: Wilcoxon AUC
norm_cts <- counts(dds, normalized = TRUE)

audit_contrast <- function(cname, grp_num, grp_ref = "AEC_lines", voom_col) {
  cat(sprintf("\n--- Auditing %s (lfcShrink type='normal') ---\n", cname))
  res_raw <- results(dds, name = cname)
  res_bug <- lfcShrink(dds, coef = cname, type = "normal", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = cname, type = "normal", quiet = TRUE)

  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig <- ok & !is.na(res_raw$padj) & res_raw$padj < 0.05
  flips_all <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
               (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  flips_sig <- sig & flips_all
  delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
  sig_delta_ge_1 <- sum(sig & delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(sig)) max(delta[sig], na.rm = TRUE) else 0

  # Also check paper's published DEG threshold: |LFC| > 2 and padj < 0.05
  n_pub_bug <- sum(sig & abs(res_bug$log2FoldChange) > 2, na.rm = TRUE)
  n_pub_fix <- sum(sig & abs(res_fix$log2FoldChange) > 2, na.rm = TRUE)
  flips_pub <- sum(sig & flips_all & (abs(res_bug$log2FoldChange) > 2 | abs(res_fix$log2FoldChange) > 2), na.rm = TRUE)

  voom_lfc <- fit$coefficients[, voom_col]
  idx_num <- which(coldata$group == grp_num)
  idx_ref <- which(coldata$group == grp_ref)

  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  if (any(flips_sig)) {
    fidx <- which(flips_sig)
    fidx <- fidx[order(-delta[fidx])]
    for (k in seq_along(fidx)) {
      i <- fidx[k]
      gid <- rownames(res_bug)[i]
      f_sign <- sign(res_fix$log2FoldChange[i])
      v_sign <- sign(voom_lfc[gid])
      if (!is.na(v_sign) && v_sign != 0) {
        voom_total <- voom_total + 1L
        if (v_sign == f_sign) voom_fixed <- voom_fixed + 1L
      }
      x_num <- as.numeric(norm_cts[i, idx_num])
      x_ref <- as.numeric(norm_cts[i, idx_ref])
      rks <- rank(c(x_num, x_ref))
      u_stat <- sum(rks[seq_along(x_num)]) - length(x_num) * (length(x_num) + 1) / 2
      auc <- u_stat / (length(x_num) * length(x_ref))
      w_sign <- sign(auc - 0.5)
      if (!is.na(w_sign) && w_sign != 0) {
        wilcox_total <- wilcox_total + 1L
        if (w_sign == f_sign) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (k <= 15) {
        top_flips[[k]] <- list(
          gene = gid,
          baseMean = round(res_raw$baseMean[i], 2),
          unshrunk_lfc = round(res_raw$log2FoldChange[i], 4),
          buggy_lfc = round(res_bug$log2FoldChange[i], 4),
          fixed_lfc = round(res_fix$log2FoldChange[i], 4),
          abs_delta = round(delta[i], 4),
          padj = signif(res_raw$padj[i], 4),
          voom_lfc = round(unname(voom_lfc[gid]), 4),
          wilcox_auc = round(auc, 4)
        )
      }
    }
  }

  cat(sprintf("SUMMARY %s: tested=%d, sig05=%d, n_replaced=%d, total_flips=%d, sig_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%d/%d, wilcox=%d/%d, pub(|LFC|>2)_bug=%d, pub(|LFC|>2)_fix=%d, flips_at_pub=%d\n",
              cname, sum(ok), sum(sig), n_rep, sum(flips_all), sum(flips_sig),
              sig_delta_ge_1, max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total,
              n_pub_bug, n_pub_fix, flips_pub))
  if (length(top_flips) > 0) {
    print(do.call(rbind, lapply(top_flips, as.data.frame)))
  }

  list(
    primary_contrast = cname,
    n_genes_tested = as.integer(sum(ok)),
    n_sig05 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sig_delta_ge_1),
    max_abs_delta_sig = round(as.numeric(max_abs_delta_sig), 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    n_pub_lfc2_bug = as.integer(n_pub_bug),
    n_pub_lfc2_fix = as.integer(n_pub_fix),
    n_flips_at_pub_lfc2 = as.integer(flips_pub),
    top_sig_flips = top_flips
  )
}

res_at1 <- audit_contrast("group_AT1_like_vs_AEC_lines", "AT1_like", "AEC_lines", "groupAT1_like")
res_at2 <- audit_contrast("group_AT2_vs_AEC_lines",      "AT2",      "AEC_lines", "groupAT2")

out_json <- file.path(data_dir, "replay_PMC8829779_out.json")
write_json(list(
  pmcid = "PMC8829779",
  deseq2_version = as.character(packageVersion("DESeq2")),
  limma_version = as.character(packageVersion("limma")),
  AT1_like_vs_AEC_lines = res_at1,
  AT2_vs_AEC_lines = res_at2
), out_json, auto_unbox = TRUE, pretty = TRUE)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nWrote", out_json, "\n")
