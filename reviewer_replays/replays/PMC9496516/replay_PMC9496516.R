#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9496516)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9496516
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9496516
# Citation : Puente-Santamaria L et al., Biomedicines (2022) 10(9):2229
# DOI      : 10.3390/biomedicines10092229
# Title    : Formal Meta-Analysis of Hypoxic Gene Expression Profiles Reveals
#            a Universal Gene Signature
# Accessions: Constituent GEO datasets from Supplementary Table S4
#             (S4_StudiesMetadata.csv via EuropePMC biomedicines-10-02229-s001.zip):
#             - Primary large subset: GSE144424 (iPS_cardiomyocytes, 21 Normoxia vs 21 Hypoxia)
#             - Secondary large subset: GSE117192 (iPS_cardiomyocytes, 11 Normoxia vs 11 Hypoxia)
# Design   : ~ Treatment (hypoxia vs normoxia; fitType = "local")
# Shrinkage: lfcShrink(dds, coef = "Treatment_hypoxia_vs_normoxia", type = "apeglm")
# Fix      : dds_rep <- dds; if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("Versions: DESeq2=%s, apeglm=%s, limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

data_dir <- Sys.getenv("PMC9496516_DATA_DIR",
                       unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9496516"))

s4 <- read.delim(file.path(data_dir, "s001", "S4_StudiesMetadata.csv"),
                 sep = "\t", stringsAsFactors = FALSE)
s5 <- read.delim(file.path(data_dir, "s001", "S5_MetaAnRes.csv"),
                 sep = "\t", stringsAsFactors = FALSE)

# Helper: run exact paper pipeline (DESeq fitType="local" + apeglm) + fixed + voom + Wilcoxon
run_subset <- function(label, cts, trt_vec, gene_symbols = NULL) {
  cat(sprintf("\n================ %s ================\n", label))
  stopifnot(ncol(cts) == length(trt_vec))
  stopifnot(all(cts == floor(cts)))
  coldata <- data.frame(
    sample = colnames(cts),
    Treatment = factor(trt_vec, levels = c("normoxia", "hypoxia")),
    row.names = colnames(cts)
  )
  print(table(coldata$Treatment))

  # Standard minimal filter removing all-zero genes
  keep <- rowSums(cts) > 0
  cts_f <- cts[keep, , drop = FALSE]
  cat(sprintf("Genes retained (rowSums > 0): %d\n", nrow(cts_f)))

  dds <- DESeqDataSetFromMatrix(countData = cts_f, colData = coldata, design = ~ Treatment)
  dds <- DESeq(dds, fitType = "local")

  has_rep <- "replaceCounts" %in% assayNames(dds)
  n_rep <- if (has_rep) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  cat(sprintf("has_replaceCounts=%s, n_replaced=%d\n", has_rep, n_rep))

  dds_rep <- dds
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  cname <- "Treatment_hypoxia_vs_normoxia"
  res_raw <- results(dds, name = cname)
  res_bug <- lfcShrink(dds, coef = cname, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = cname, type = "apeglm", quiet = TRUE)

  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  sig <- ok & !is.na(res_raw$padj) & res_raw$padj < 0.05
  flips_all <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
               (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  flips_sig <- sig & flips_all
  delta <- abs(res_bug$log2FoldChange - res_fix$log2FoldChange)
  sig_delta_ge_1 <- sum(sig & delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(sig)) max(delta[sig], na.rm = TRUE) else 0

  # Orthogonal validation: limma-voom + Wilcoxon AUC on normalized counts
  design <- model.matrix(~ Treatment, data = coldata)
  v <- voom(cts_f, design = design, plot = FALSE)
  fit <- eBayes(lmFit(v, design))
  voom_lfc <- fit$coefficients[, 2]

  norm_cts <- counts(dds, normalized = TRUE)
  idx_nx <- which(coldata$Treatment == "normoxia")
  idx_hx <- which(coldata$Treatment == "hypoxia")

  voom_fixed <- 0L; voom_total <- 0L
  wilcox_fixed <- 0L; wilcox_total <- 0L
  top_flips <- list()

  if (any(flips_sig)) {
    fidx <- which(flips_sig)
    fidx <- fidx[order(-delta[fidx])]
    for (k in seq_along(fidx)) {
      i <- fidx[k]
      gid <- rownames(res_bug)[i]
      v_sign <- sign(voom_lfc[gid])
      f_sign <- sign(res_fix$log2FoldChange[i])
      if (!is.na(v_sign) && v_sign != 0) {
        voom_total <- voom_total + 1L
        if (v_sign == f_sign) voom_fixed <- voom_fixed + 1L
      }
      x_hx <- as.numeric(norm_cts[i, idx_hx])
      x_nx <- as.numeric(norm_cts[i, idx_nx])
      # Mann-Whitney U -> AUC = P(hx > nx) + 0.5*P(hx == nx)
      rks <- rank(c(x_hx, x_nx))
      u_stat <- sum(rks[seq_along(x_hx)]) - length(x_hx) * (length(x_hx) + 1) / 2
      auc <- u_stat / (length(x_hx) * length(x_nx))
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

  # Also capture top sig shifts even if no flips
  top_shifts <- list()
  if (any(sig & delta > 0.01)) {
    sidx <- which(sig & delta > 0.01)
    sidx <- sidx[order(-delta[sidx])]
    for (k in seq_len(min(10, length(sidx)))) {
      i <- sidx[k]
      top_shifts[[k]] <- list(
        gene = rownames(res_bug)[i],
        baseMean = round(res_raw$baseMean[i], 2),
        unshrunk_lfc = round(res_raw$log2FoldChange[i], 4),
        buggy_lfc = round(res_bug$log2FoldChange[i], 4),
        fixed_lfc = round(res_fix$log2FoldChange[i], 4),
        abs_delta = round(delta[i], 4),
        padj = signif(res_raw$padj[i], 4)
      )
    }
  }

  cat(sprintf("SUMMARY %s: tested=%d, sig05=%d, n_replaced=%d, total_flips=%d, sig_flips=%d, sig_delta>=1=%d, max_abs_delta_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
              label, sum(ok), sum(sig), n_rep, sum(flips_all), sum(flips_sig),
              sig_delta_ge_1, max_abs_delta_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))
  if (length(top_flips) > 0) {
    print(do.call(rbind, lapply(top_flips, as.data.frame)))
  } else if (length(top_shifts) > 0) {
    cat("Top significant shifts:\n")
    print(do.call(rbind, lapply(top_shifts, as.data.frame)))
  }

  list(
    primary_contrast = label,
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
    top_sig_flips = top_flips,
    top_sig_shifts = top_shifts
  )
}

# --- 1. GSE144424 (21 Normoxia vs 21 Hypoxia) ---
# Exact 42 S4 samples: GSM4287987.. -> _A (normoxia, 21) and _B (hypoxia, 21)
df144 <- read.delim(file.path(data_dir, "GSE144424_counts.txt.gz"),
                    sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
cts144_all <- as.matrix(df144[, -(1:6)])
rownames(cts144_all) <- make.unique(df144$Geneid)

# Match exact S4 42 samples via GEO mapping saved or exact _A/_B columns of the 21 lines
# Note: GSE144424_counts has 21 donor-batches x 4 conditions (_A=10%O2 6h, _B=1%O2 6h, _C=reox6h, _D=reox24h)
cols144_a <- grep("_A$", colnames(cts144_all), value = TRUE)
cols144_b <- grep("_B$", colnames(cts144_all), value = TRUE)
stopifnot(length(cols144_a) == 21, length(cols144_b) == 21)
cols144 <- c(cols144_a, cols144_b)
trt144 <- c(rep("normoxia", 21), rep("hypoxia", 21))
res144 <- run_subset("GSE144424_hypoxia_vs_normoxia (21v21, fitType=local, apeglm)",
                     cts144_all[, cols144], trt144)

# --- 2. GSE117192 (11 Human Normoxia vs 11 Human Hypoxia) ---
df117 <- read.delim(file.path(data_dir, "GSE117192_counts.txt.gz"),
                    sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
cts117_all <- as.matrix(df117[, -1])
rownames(cts117_all) <- make.unique(as.character(df117[[1]]))
cols117_a <- grep("^H.*_A$", colnames(cts117_all), value = TRUE)
cols117_b <- grep("^H.*_B$", colnames(cts117_all), value = TRUE)
stopifnot(length(cols117_a) == 11, length(cols117_b) == 11)
cols117 <- c(cols117_a, cols117_b)
trt117 <- c(rep("normoxia", 11), rep("hypoxia", 11))
res117 <- run_subset("GSE117192_hypoxia_vs_normoxia (11v11, fitType=local, apeglm)",
                     cts117_all[, cols117], trt117)

# Cross-check canonical hypoxia markers in S5_MetaAnRes.csv (EGLN3, PDK1, LDHA, VEGFA, BNIP3)
cat("\n=== Published S5_MetaAnRes.csv canonical hypoxia markers ===\n")
print(s5[s5$Gene_Symbol %in% c("EGLN3", "PDK1", "LDHA", "VEGFA", "BNIP3", "HMOX1"),
         c("Gene_Symbol", "N", "Beta", "SE", "adjP")])

out_json <- file.path(data_dir, "replay_PMC9496516_out.json")
write_json(list(
  pmcid = "PMC9496516",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  GSE144424 = res144,
  GSE117192 = res117
), out_json, auto_unbox = TRUE, pretty = TRUE)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
cat("\nWrote", out_json, "\n")
