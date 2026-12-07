#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9264760)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9264760
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay
# PMCID:      PMC9264760
# DOI:        10.3390/cancers14133134
# Journal:    Cancers (2022)
# Accession:  GEO GSE203174
#   - GSE203174_mRNA_raw_counts_matrix.txt.gz (81 MB + 5 CB = 86 poly(A) samples)
#   - GSE203174_circRNA_raw_counts_matrix.txt.gz (65 MB + 4 CB = 69 circRNA samples)
# Design:     ~ subgroup (CB [ref], SHH, WNT, Group3, Group4)
#             Primary circRNA filter per Methods 2.3: rowMeans(raw) >= 2
#             mRNA filter: rowSums(raw) > 0
# Shrinkage:  lfcShrink(..., type = "apeglm") [exact paper specification]
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

meta <- read.delim(file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9264760", "sample_metadata.tsv"),
                   stringsAsFactors = FALSE)

run_dataset <- function(label, mat, subg_vec, min_row_mean = NULL) {
  cat("\n============================================================\n")
  cat("Dataset:", label, "| raw dim:", nrow(mat), "x", ncol(mat), "\n")
  if (!is.null(min_row_mean)) {
    keep <- rowMeans(mat) >= min_row_mean
  } else {
    keep <- rowSums(mat) > 0
  }
  mat <- mat[keep, , drop = FALSE]
  cat("Filtered genes/features:", nrow(mat), "\n")

  subg <- factor(subg_vec, levels = c("CB", "SHH", "WNT", "Group3", "Group4"))
  colData <- data.frame(subgroup = subg, row.names = colnames(mat))
  print(table(subg))

  dds <- DESeqDataSetFromMatrix(countData = mat, colData = colData, design = ~ subgroup)
  dds <- DESeq(dds)
  n_rep <- sum(mcols(dds)$replace, na.rm = TRUE)
  cat("Cook's-replaced features (mcols(dds)$replace):", n_rep, "\n")

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  norm_cts <- counts(dds, normalized = TRUE)

  # limma-voom fit on full subgroup design
  dm <- model.matrix(~ 0 + subgroup, data = colData)
  colnames(dm) <- levels(subg)
  v <- voom(mat, dm, plot = FALSE)
  fit <- lmFit(v, dm)

  wilcox_auc <- function(g, idx1, idx0) {
    x <- norm_cts[g, idx1]
    y <- norm_cts[g, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2) / (length(x) * length(y))
  }

  contrasts_out <- list()
  deg_up_sets <- list()
  deg_dn_sets <- list()

  for (st in c("SHH", "WNT", "Group3", "Group4")) {
    coef_name <- paste0("subgroup_", st, "_vs_CB")
    res_unsh <- results(dds, name = coef_name)
    res_bug <- lfcShrink(dds, coef = coef_name, res = res_unsh, type = "apeglm", quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_unsh, type = "apeglm", quiet = TRUE)

    cm <- makeContrasts(contrasts = paste0(st, " - CB"), levels = dm)
    fit2 <- eBayes(contrasts.fit(fit, cm))
    voom_lfc <- fit2$coefficients[, 1]

    idx1 <- which(subg == st)
    idx0 <- which(subg == "CB")

    lfc_b <- res_bug$log2FoldChange
    lfc_f <- res_fix$log2FoldChange
    padj <- res_unsh$padj
    delta <- lfc_f - lfc_b
    valid <- !is.na(lfc_b) & !is.na(lfc_f)
    is_flip <- valid & (sign(lfc_b) != sign(lfc_f)) & (lfc_b != 0) & (lfc_f != 0)
    is_sig <- !is.na(padj) & padj < 0.05
    is_sig_flip <- is_flip & is_sig
    is_sig_d1 <- is_sig & valid & (abs(delta) >= 1)

    deg_up_sets[[st]] <- rownames(mat)[which(is_sig & !is.na(lfc_b) & lfc_b > 1)]
    deg_dn_sets[[st]] <- rownames(mat)[which(is_sig & !is.na(lfc_b) & lfc_b < -1)]

    sf_idx <- which(is_sig_flip)
    voom_fixed <- 0L; voom_total <- 0L
    wilcox_fixed <- 0L; wilcox_total <- 0L
    top_flips <- list()
    if (length(sf_idx) > 0) {
      ord <- sf_idx[order(-abs(delta[sf_idx]))]
      for (i in ord) {
        g <- rownames(mat)[i]
        vl <- unname(voom_lfc[g])
        auc <- wilcox_auc(g, idx1, idx0)
        if (!is.na(vl) && vl != 0) {
          voom_total <- voom_total + 1L
          if (sign(vl) == sign(lfc_f[i])) voom_fixed <- voom_fixed + 1L
        }
        if (!is.na(auc) && auc != 0.5) {
          wilcox_total <- wilcox_total + 1L
          if (sign(auc - 0.5) == sign(lfc_f[i])) wilcox_fixed <- wilcox_fixed + 1L
        }
        if (length(top_flips) < 15) {
          top_flips[[length(top_flips) + 1]] <- list(
            gene_id = g,
            padj = padj[i],
            lfc_unshrunk = res_unsh$log2FoldChange[i],
            lfc_buggy = lfc_b[i],
            lfc_fixed = lfc_f[i],
            delta = delta[i],
            voom_lfc = vl,
            wilcox_auc = auc
          )
        }
      }
    }

    sig_valid <- which(is_sig & valid)
    max_d_sig <- if (length(sig_valid) > 0) max(abs(delta[sig_valid])) else 0

    cat(sprintf("  [%s] %s: tested=%d | rep=%d | tot_flips=%d | sig05_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
                label, coef_name, sum(!is.na(padj)), n_rep, sum(is_flip), sum(is_sig_flip), sum(is_sig_d1),
                max_d_sig, voom_fixed, voom_total, wilcox_fixed, wilcox_total))
    if (length(top_flips) > 0) {
      for (tf in head(top_flips, 5)) {
        cat(sprintf("    %s: padj=%.3e | unsh=%.3f | bug=%.3f -> fix=%.3f (d=%.3f) | voom=%.3f | auc=%.3f\n",
                    tf$gene_id, tf$padj, tf$lfc_unshrunk, tf$lfc_buggy, tf$lfc_fixed, tf$delta, tf$voom_lfc, tf$wilcox_auc))
      }
    }

    contrasts_out[[coef_name]] <- list(
      contrast = coef_name,
      n_genes_tested = as.integer(sum(!is.na(padj))),
      n_replaced = as.integer(n_rep),
      n_total_flips = as.integer(sum(is_flip)),
      n_sig_flips = as.integer(sum(is_sig_flip)),
      n_sig_delta_ge_1 = as.integer(sum(is_sig_d1)),
      max_abs_delta_sig = max_d_sig,
      voom_fixed = as.integer(voom_fixed),
      voom_total = as.integer(voom_total),
      wilcox_fixed = as.integer(wilcox_fixed),
      wilcox_total = as.integer(wilcox_total),
      n_deg_up_gt1 = length(deg_up_sets[[st]]),
      n_deg_dn_ltm1 = length(deg_dn_sets[[st]]),
      top_sig_flips = top_flips
    )
  }

  # Published Fig 1B check: uniquely up/down per subtype (padj<0.05 & |LFC|>1)
  uniq_counts <- list()
  for (st in c("SHH", "WNT", "Group3", "Group4")) {
    others <- setdiff(c("SHH", "WNT", "Group3", "Group4"), st)
    u_up <- setdiff(deg_up_sets[[st]], unique(unlist(deg_up_sets[others])))
    u_dn <- setdiff(deg_dn_sets[[st]], unique(unlist(deg_dn_sets[others])))
    uniq_counts[[st]] <- list(unique_up = length(u_up), unique_down = length(u_dn))
  }
  cat("  Uniquely DE per subtype (padj<0.05 & |LFC|>1):", toJSON(uniq_counts, auto_unbox = TRUE), "\n")

  list(
    label = label,
    n_features_filtered = nrow(mat),
    n_samples = ncol(mat),
    n_replaced = as.integer(n_rep),
    unique_deg_check = uniq_counts,
    contrasts = contrasts_out
  )
}

# 1. circRNA (69 circRNA-enriched samples, mean >= 2 filter per Methods 2.3)
circ_df <- read.delim(gzfile(file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9264760", "GSE203174_circRNA_raw_counts_matrix.txt.gz")),
                      check.names = FALSE, stringsAsFactors = FALSE)
meta_c <- meta[meta$mol_type == "c", ]
circ_mat <- as.matrix(circ_df[, meta_c$col_name])
rownames(circ_mat) <- make.unique(paste0(circ_df$id, "|", circ_df$Gene.ID))
storage.mode(circ_mat) <- "integer"
res_circ <- run_dataset("circRNA_69", circ_mat, meta_c$subgroup, min_row_mean = 2)

# 2. mRNA (86 poly(A) samples)
mrna_df <- read.delim(gzfile(file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9264760", "GSE203174_mRNA_raw_counts_matrix.txt.gz")),
                      check.names = FALSE, stringsAsFactors = FALSE)
meta_m <- meta[meta$mol_type == "m", ]
mrna_mat <- as.matrix(mrna_df[, meta_m$col_name])
rownames(mrna_mat) <- make.unique(mrna_df$id)
storage.mode(mrna_mat) <- "integer"
res_mrna <- run_dataset("mRNA_86", mrna_mat, meta_m$subgroup, min_row_mean = NULL)

out <- list(
  pmcid = "PMC9264760",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  circRNA = res_circ,
  mRNA = res_mrna
)
write_json(out, file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9264760", "out_PMC9264760.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("\nSaved ./results/PMC9264760/out_PMC9264760.json\n")
