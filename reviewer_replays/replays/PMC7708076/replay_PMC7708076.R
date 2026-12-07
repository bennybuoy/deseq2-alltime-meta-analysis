#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7708076)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7708076
# ---------------------------------------------------------------------------
# Standalone replay for PMC7708076 (Santoso et al., Nucleic Acids Res 2020, DOI: 10.1093/nar/gkaa1055)
# Dataset: GSE126848 (human liver biopsies: healthy n=14, obese n=12, NAFLD n=15, NASH n=16; N=57)
# Exact Methods filter: exclude genes with total read counts < 10 or sd == 0.
# Exact DE method: DESeq2 + lfcShrink(..., type = "apeglm") on ~ disease (ref = "healthy").
# Evaluates NASH vs healthy, NAFLD vs healthy, and obese vs healthy:
#   - buggy lfcShrink(dds, coef=..., type="apeglm")
#   - fixed lfcShrink(dds_rep, coef=..., type="apeglm") with counts(dds_rep) <- counts(dds, replaced=TRUE)
#   - Cross-checks limma-voom, Wilcoxon AUC on normalized counts, and published Fig 3D-E genes (SPIC, CCL23, CCL24).

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7708076")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_summary.json")

# 1. Parse GSE126848_series_matrix.txt.gz for sample metadata
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE126848_series_matrix.txt.gz")))
parse_sm <- function(prefix) {
  hits <- grep(paste0("^", prefix, "\t"), sm_lines, value = TRUE)
  lapply(hits, function(x) gsub('^"|"$', "", strsplit(x, "\t", fixed = TRUE)[[1]][-1]))
}
gsms   <- parse_sm("!Sample_geo_accession")[[1]]
titles <- parse_sm("!Sample_title")[[1]]
descs  <- parse_sm("!Sample_description")[[1]]
chars  <- parse_sm("!Sample_characteristics_ch1")
disease_raw <- chars[[which(sapply(chars, function(v) any(grepl("^disease:", v))))[1]]]
gender_raw  <- chars[[which(sapply(chars, function(v) any(grepl("^gender:", v))))[1]]]

meta <- data.frame(
  gsm = gsms,
  title = titles,
  sample_id = sprintf("%04d", as.integer(descs)),
  disease = sub("^disease:\\s*", "", disease_raw),
  gender = sub("^gender:\\s*", "", gender_raw),
  stringsAsFactors = FALSE
)

# 2. Load raw integer count matrix
raw_df <- read.delim(gzfile(file.path(data_dir, "GSE126848_Gene_counts_raw.txt.gz")),
                     check.names = FALSE, stringsAsFactors = FALSE)
genes <- raw_df[[1]]
mat <- as.matrix(raw_df[, -1, drop = FALSE])
rownames(mat) <- genes
storage.mode(mat) <- "integer"

# Align sample IDs
common_ids <- intersect(colnames(mat), meta$sample_id)
if (length(common_ids) != nrow(meta)) {
  stop("Sample ID mismatch: matched ", length(common_ids), " of ", nrow(meta))
}
meta <- meta[match(colnames(mat), meta$sample_id), , drop = FALSE]
rownames(meta) <- meta$sample_id
meta$disease <- relevel(factor(meta$disease), ref = "healthy")

cat("Loaded GSE126848:", nrow(mat), "genes x", ncol(mat), "samples\n")
print(table(meta$disease))

# 3. Exact Methods pre-filter: exclude genes with total read counts < 10 and sd == 0
keep <- (rowSums(mat) >= 10) & (apply(mat, 1, sd) > 0)
mat_filt <- mat[keep, , drop = FALSE]
cat("After Methods filter (rowSums >= 10 & sd > 0):", nrow(mat_filt), "genes\n")

# 4. Fit DESeq2 (~ disease, ref = healthy)
dds <- DESeqDataSetFromMatrix(countData = mat_filt, colData = meta, design = ~ disease)
dds <- DESeq(dds, quiet = TRUE)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}

# 5. limma-voom on identical design
design_mat <- model.matrix(~ disease, data = meta)
dge <- calcNormFactors(DGEList(counts = mat_filt))
v <- voom(dge, design_mat, plot = FALSE)
vfit <- eBayes(lmFit(v, design_mat))
norm_mat <- counts(dds, normalized = TRUE)

wilcox_auc_dir <- function(norm_m, g1_idx, g2_idx, g_vec) {
  sapply(g_vec, function(g) {
    x <- norm_m[g, g1_idx]
    y <- norm_m[g, g2_idx]
    r <- rank(c(x, y))
    u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
    auc <- u / (length(x) * length(y))
    if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
  })
}

eval_contrast <- function(grp) {
  coef_name <- paste0("disease_", grp, "_vs_healthy")
  vcoef_name <- paste0("disease", grp)
  res_u <- results(dds, name = coef_name)
  res_b <- lfcShrink(dds, coef = coef_name, res = res_u, type = "apeglm", quiet = TRUE)
  res_f <- lfcShrink(dds_rep, coef = coef_name, res = res_u, type = "apeglm", quiet = TRUE)

  rep_flag <- if (!is.null(mcols(dds)$replace)) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))
  names(rep_flag) <- rownames(dds)

  df <- data.frame(
    gene = rownames(res_u),
    baseMean = res_u$baseMean,
    lfc_unshrunk = res_u$log2FoldChange,
    lfc_buggy = res_b$log2FoldChange,
    lfc_fixed = res_f$log2FoldChange,
    pvalue = res_u$pvalue,
    padj = res_u$padj,
    replaced = rep_flag[rownames(res_u)],
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_fixed - df$lfc_buggy
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) & (sign(df$lfc_buggy) != sign(df$lfc_fixed)) & (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$sig_flip <- df$sig & df$flip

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

    g1_idx <- which(meta$disease == grp)
    g2_idx <- which(meta$disease == "healthy")
    w_dir <- wilcox_auc_dir(norm_mat, g1_idx, g2_idx, sig_flips$gene)
    wilcox_total <- sum(w_dir != 0)
    wilcox_fixed <- sum(w_dir == sign(sig_flips$lfc_fixed) & w_dir != 0)

    sig_flips$voom_lfc <- as.numeric(v_lfc)
    sig_flips$wilcox_dir <- as.integer(w_dir)
    for (k in seq_len(min(nrow(sig_flips), 15))) {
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

  # Published Fig 3D-E check: SPIC (ENSG00000166211), CCL23 (ENSG00000274736), CCL24 (ENSG00000106178)
  pub_ids <- c(SPIC = "ENSG00000166211", CCL23 = "ENSG00000274736", CCL24 = "ENSG00000106178")
  pub_check <- lapply(names(pub_ids), function(sym) {
    id <- pub_ids[[sym]]
    row <- df[df$gene == id, ]
    if (nrow(row) == 0) return(list(symbol = sym, ensembl = id, present = FALSE))
    list(symbol = sym, ensembl = id, present = TRUE,
         lfc_unshrunk = round(row$lfc_unshrunk, 4), lfc_buggy = round(row$lfc_buggy, 4),
         lfc_fixed = round(row$lfc_fixed, 4), padj = signif(row$padj, 4), replaced = row$replaced)
  })
  names(pub_check) <- names(pub_ids)

  max_abs_delta_sig <- if (sum(df$sig) > 0) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  list(
    contrast = paste0(grp, "_vs_healthy"),
    coef = coef_name,
    n_g1 = sum(meta$disease == grp),
    n_g2 = sum(meta$disease == "healthy"),
    n_genes_tested = sum(!is.na(df$padj)),
    n_replaced = sum(df$replaced, na.rm = TRUE),
    n_sig = sum(df$sig),
    n_total_flips = sum(df$flip),
    n_sig_flips = nrow(sig_flips),
    n_sig_delta_ge_1 = as.integer(sum(df$sig & !is.na(df$abs_delta) & df$abs_delta >= 1.0)),
    max_abs_delta_sig = round(max_abs_delta_sig, 4),
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_list,
    fig3_genes = pub_check
  )
}

res_all <- lapply(c("NASH", "NAFLD", "obese"), eval_contrast)
names(res_all) <- c("NASH_vs_healthy", "NAFLD_vs_healthy", "obese_vs_healthy")

cat("\n=== PMC7708076 (GSE126848) Replay Summary ===\n")
for (nm in names(res_all)) {
  x <- res_all[[nm]]
  cat(sprintf("%-18s (n=%2d vs %2d): tested=%5d, repl=%3d, tot_flips=%2d, sig_flips=%2d, sig_|d|>=1=%2d, max|d|_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
      nm, x$n_g1, x$n_g2, x$n_genes_tested, x$n_replaced, x$n_total_flips, x$n_sig_flips,
      x$n_sig_delta_ge_1, x$max_abs_delta_sig, x$voom_fixed, x$voom_total, x$wilcox_fixed, x$wilcox_total))
  if (length(x$top_sig_flips) > 0) {
    for (fl in x$top_sig_flips) {
      cat(sprintf("  FLIP %-18s unshrunk=%+.3f buggy=%+.3f fixed=%+.3f delta=%+.3f padj=%.2e voom=%+.3f wilcox=%+d\n",
          fl$gene, fl$lfc_unshrunk, fl$lfc_buggy, fl$lfc_fixed, fl$delta, fl$padj, fl$voom_lfc, fl$wilcox_dir))
    }
  }
  cat("  Fig 3D-E check: ")
  for (sym in names(x$fig3_genes)) {
    g <- x$fig3_genes[[sym]]
    if (isTRUE(g$present)) cat(sprintf("%s(bug=%+.2f,fix=%+.2f,padj=%.2e) ", sym, g$lfc_buggy, g$lfc_fixed, g$padj))
  }
  cat("\n")
}

out <- list(
  pmcid = "PMC7708076",
  dataset = "GSE126848",
  n_genes_raw = nrow(mat),
  n_genes_filtered = nrow(mat_filt),
  n_samples = ncol(mat_filt),
  cell_counts = as.list(table(meta$disease)),
  contrasts = res_all
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_json, "\n")
