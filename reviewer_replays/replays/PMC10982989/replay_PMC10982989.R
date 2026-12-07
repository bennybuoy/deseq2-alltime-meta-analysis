#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10982989)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10982989
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
luad_rds <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "LUAD_clean.rds")
sig_file <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10982989", "signature_140_genes.txt")
out_json <- if (length(args) >= 3) args[3] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10982989", "replay_output.json")

bp <- MulticoreParam(workers = 4)
obj <- readRDS(luad_rds)
sig_genes <- trimws(readLines(sig_file))
sig_genes <- sig_genes[nzchar(sig_genes)]

# Restrict to unique primary tumor samples (matching Methods: "samples were restricted to primary tumors")
meta <- obj$sample_meta
keep_s <- meta$stratum == "primary_tumour"
if ("selected" %in% colnames(meta)) keep_s <- keep_s & meta$selected
meta <- meta[keep_s, , drop = FALSE]
if ("patient_id" %in% colnames(meta)) {
  dedup <- !duplicated(meta$patient_id)
  meta <- meta[dedup, , drop = FALSE]
}
col_keys <- paste0(meta$patient_id, "__", meta$stratum)
col_pos <- match(col_keys, colnames(obj$counts))
ok_pos <- !is.na(col_pos)
meta <- meta[ok_pos, , drop = FALSE]
counts_all <- obj$counts[, col_pos[ok_pos], drop = FALSE]
colnames(counts_all) <- meta$barcode_16
storage.mode(counts_all) <- "integer"
ginfo <- obj$gene_info

# Restrict to protein-coding genes (exact Methods: "applied to gene counts for protein coding genes")
pc_idx <- which(ginfo$gene_type == "protein_coding")
counts_pc <- counts_all[pc_idx, , drop = FALSE]
ginfo_pc <- ginfo[pc_idx, , drop = FALSE]
sym_map <- setNames(ginfo_pc$gene_name, ginfo_pc$gene_id)

cat(sprintf("Loaded TCGA-LUAD primary tumors: %d protein-coding genes x %d patients\n",
            nrow(counts_pc), ncol(counts_pc)))

# Match 140-gene signature (handle HGNC alias mapping for HIST2H3A/HIST2H3C etc. if needed)
alias_map <- c(
  "HIST2H3A" = "H3C15", "HIST2H3C" = "H3C14", "HIST1H2BG" = "H2BC8",
  "HIST1H3B" = "H3C2", "HIST1H2BF" = "H2BC7", "HIST1H1B" = "H1-5",
  "FAM83D" = "FAM83D", "TROAP" = "TROAP", "HJURP" = "HJURP"
)
sig_lookup <- ifelse(sig_genes %in% ginfo$gene_name, sig_genes,
                     ifelse(sig_genes %in% names(alias_map) & alias_map[sig_genes] %in% ginfo$gene_name,
                            alias_map[sig_genes], sig_genes))
sig_idx <- match(unique(sig_lookup), ginfo$gene_name)
sig_idx <- sig_idx[!is.na(sig_idx)]
cat(sprintf("Matched %d / %d signature genes in TCGA-LUAD GENCODE v36\n", length(sig_idx), length(sig_genes)))

# Compute log2(CPM + 1) on full matrix, extract signature genes, exclude zero-variance, median-center
lib_sizes <- colSums(counts_all)
cpm_sig <- t(t(counts_all[sig_idx, , drop = FALSE]) / lib_sizes * 1e6)
expr_sig <- log2(cpm_sig + 1)
vars <- apply(expr_sig, 1, var)
expr_sig <- expr_sig[vars > 0, , drop = FALSE]
# Median center each gene (exact Methods: "The data was median centered")
expr_mc <- sweep(expr_sig, 1, apply(expr_sig, 1, median), "-")

# Consensus clustering (k=2) with 3 methods (hclust, kmeans, PAM/k-medoids) using 80% resampling x 200 reps
set.seed(42)
n_samp <- ncol(expr_mc)
d_full <- as.matrix(dist(t(expr_mc), method = "euclidean"))

# Simple deterministic PAM (k=2) on a distance matrix
pam_k2 <- function(D) {
  n <- nrow(D)
  # Initialize with the two most distant points
  ij <- arrayInd(which.max(D), dim(D))
  m1 <- ij[1]; m2 <- ij[2]
  for (iter in 1:15) {
    cl <- ifelse(D[, m1] <= D[, m2], 1L, 2L)
    idx1 <- which(cl == 1L); idx2 <- which(cl == 2L)
    if (length(idx1) == 0 || length(idx2) == 0) break
    new_m1 <- idx1[which.min(rowSums(D[idx1, idx1, drop = FALSE]))]
    new_m2 <- idx2[which.min(rowSums(D[idx2, idx2, drop = FALSE]))]
    if (new_m1 == m1 && new_m2 == m2) break
    m1 <- new_m1; m2 <- new_m2
  }
  ifelse(D[, m1] <= D[, m2], 1L, 2L)
}

consensus_k2 <- function(method, n_reps = 200, p_item = 0.8) {
  co <- matrix(0, n_samp, n_samp)
  cnt <- matrix(0, n_samp, n_samp)
  m <- floor(n_samp * p_item)
  for (r in seq_len(n_reps)) {
    sub <- sort(sample.int(n_samp, m))
    if (method == "hc") {
      hc <- hclust(as.dist(d_full[sub, sub]), method = "average")
      cl <- cutree(hc, k = 2)
      # If average linkage produces a singleton cluster, use Ward.D2 (matches ConsensusClusterPlus hierarchical clustering)
      if (min(table(cl)) < 10) {
        hc <- hclust(as.dist(d_full[sub, sub]), method = "ward.D2")
        cl <- cutree(hc, k = 2)
      }
    } else if (method == "km") {
      cl <- kmeans(t(expr_mc[, sub, drop = FALSE]), centers = 2, nstart = 5)$cluster
    } else if (method == "pam") {
      cl <- pam_k2(d_full[sub, sub, drop = FALSE])
    }
    same <- outer(cl, cl, "==")
    co[sub, sub] <- co[sub, sub] + same
    cnt[sub, sub] <- cnt[sub, sub] + 1
  }
  C <- co / pmax(cnt, 1)
  diag(C) <- 1
  hc_c <- hclust(as.dist(1 - C), method = "average")
  cl_final <- cutree(hc_c, k = 2)
  # Orient so cluster 2 has higher mean proliferation signature score
  sig_score <- colMeans(expr_mc)
  if (mean(sig_score[cl_final == 1]) > mean(sig_score[cl_final == 2])) {
    cl_final <- 3L - cl_final
  }
  list(cluster = cl_final, consensus = C)
}

res_hc  <- consensus_k2("hc",  n_reps = 200)
res_km  <- consensus_k2("km",  n_reps = 200)
res_pam <- consensus_k2("pam", n_reps = 200)

agree3 <- (res_hc$cluster == res_km$cluster) & (res_hc$cluster == res_pam$cluster)
cl_init <- res_hc$cluster

# Exact silhouette width on samples concordant across all 3 methods
keep_idx <- which(agree3)
D_sub <- d_full[keep_idx, keep_idx]
cl_sub <- cl_init[keep_idx]
sil <- numeric(length(keep_idx))
for (i in seq_along(keep_idx)) {
  same_i <- which(cl_sub == cl_sub[i] & seq_along(keep_idx) != i)
  other_i <- which(cl_sub != cl_sub[i])
  a_i <- mean(D_sub[i, same_i])
  b_i <- mean(D_sub[i, other_i])
  sil[i] <- (b_i - a_i) / max(a_i, b_i)
}
final_idx <- keep_idx[sil > 0]
final_cl <- factor(ifelse(cl_init[final_idx] == 2L, "High_PI", "Low_PI"),
                   levels = c("Low_PI", "High_PI"))

cat(sprintf("Consensus clustering retained %d / %d primary LUADs (agree3=%d, sil>0=%d):\n",
            length(final_idx), n_samp, sum(agree3), length(final_idx)))
print(table(final_cl))

counts_use <- counts_pc[, final_idx, drop = FALSE]
col_df <- data.frame(pi_cluster = final_cl, row.names = colnames(counts_use))

# Run DESeq2 on protein-coding genes with apeglm shrinkage (exact Methods)
dds <- DESeqDataSetFromMatrix(countData = counts_use, colData = col_df, design = ~ pi_cluster)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds <- DESeq(dds, parallel = TRUE, BPPARAM = bp)
coef_name <- "pi_cluster_High_PI_vs_Low_PI"
stopifnot(coef_name %in% resultsNames(dds))

res_mle <- results(dds, name = coef_name)
res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bp)

dds_rep <- dds
has_rep <- "replaceCounts" %in% assayNames(dds_rep)
if (has_rep) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", parallel = TRUE, BPPARAM = bp)

replaced_flag <- if ("replace" %in% colnames(mcols(dds))) {
  !is.na(mcols(dds)$replace) & mcols(dds)$replace
} else {
  rep(FALSE, nrow(dds))
}

tested <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
sig05 <- tested & (res_mle$padj < 0.05)

delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
flips_all <- tested & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
flips_sig <- sig05 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
sig_d1 <- sig05 & (abs(delta) >= 1)

# limma-voom comparator
dge <- DGEList(counts = counts(dds)[tested, , drop = FALSE])
dge <- calcNormFactors(dge)
des <- model.matrix(~ pi_cluster, data = col_df)
v <- voom(dge, des, plot = FALSE)
fit <- eBayes(lmFit(v, des))
tt <- topTable(fit, coef = 2, number = Inf, sort.by = "none")
voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
voom_lfc[rownames(tt)] <- tt$logFC

# Wilcoxon AUC on DESeq2 normalized counts
compute_auc_vec <- function(mat, idx_case, idx_ctrl) {
  n1 <- length(idx_case); n0 <- length(idx_ctrl)
  out <- numeric(nrow(mat))
  for (i in seq_len(nrow(mat))) {
    v <- c(mat[i, idx_case], mat[i, idx_ctrl])
    r <- rank(v)
    out[i] <- (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }
  out
}

norm_cnt <- counts(dds, normalized = TRUE)
idx_case <- which(col_df$pi_cluster == "High_PI")
idx_ctrl <- which(col_df$pi_cluster == "Low_PI")

flip_idx <- which(flips_sig)
n_flips_sig <- length(flip_idx)

voom_agree_fix <- NA_integer_; voom_agree_bug <- NA_integer_
wilcox_agree_fix <- NA_integer_; wilcox_agree_bug <- NA_integer_; wilcox_ties <- NA_integer_
top_flips_df <- data.frame()

if (n_flips_sig > 0) {
  gids <- rownames(dds)[flip_idx]
  auc_vals <- compute_auc_vec(norm_cnt[flip_idx, , drop = FALSE], idx_case, idx_ctrl)
  s_fix <- sign(res_fix$log2FoldChange[flip_idx])
  s_bug <- sign(res_bug$log2FoldChange[flip_idx])
  s_voom <- sign(voom_lfc[flip_idx])
  s_auc <- sign(auc_vals - 0.5)

  voom_agree_fix <- sum(s_voom == s_fix, na.rm = TRUE)
  voom_agree_bug <- sum(s_voom == s_bug, na.rm = TRUE)
  wilcox_agree_fix <- sum(s_auc == s_fix, na.rm = TRUE)
  wilcox_agree_bug <- sum(s_auc == s_bug, na.rm = TRUE)
  wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)

  raw_mat <- counts(dds)[flip_idx, , drop = FALSE]
  rep_mat <- if (has_rep) counts(dds, replaced = TRUE)[flip_idx, , drop = FALSE] else raw_mat
  max_col <- max.col(raw_mat, ties.method = "first")
  max_raw <- raw_mat[cbind(seq_len(n_flips_sig), max_col)]
  rep_at_max <- rep_mat[cbind(seq_len(n_flips_sig), max_col)]

  top_flips_df <- data.frame(
    gene_id = gids,
    symbol = unname(sym_map[gids]),
    baseMean = res_mle$baseMean[flip_idx],
    mle_lfc = res_mle$log2FoldChange[flip_idx],
    buggy_lfc = res_bug$log2FoldChange[flip_idx],
    fixed_lfc = res_fix$log2FoldChange[flip_idx],
    delta_lfc = delta[flip_idx],
    padj = res_mle$padj[flip_idx],
    voom_lfc = voom_lfc[flip_idx],
    wilcox_auc = auc_vals,
    max_raw_outlier = max_raw,
    replaced_val_at_max = rep_at_max,
    stringsAsFactors = FALSE
  )
  top_flips_df <- top_flips_df[order(top_flips_df$padj, -abs(top_flips_df$delta_lfc)), ]
}

# Verify published biological hallmark genes in TCGA-LUAD High PI vs Low PI (Results Fig 5 & Fig S4):
# Up in High PI: MKI67, TOP2A, UBE2C, CD274 (PD-L1), PDCD1 (PD1), LAG3, IDO1, LDHA, GAPDH
# Down in High PI: MHC-II (HLA-DRA, HLA-DRB1, HLA-DPA1, HLA-DPB1, CD74)
hallmark_syms <- c("MKI67", "TOP2A", "UBE2C", "FOXM1", "CD274", "PDCD1", "LAG3", "IDO1",
                   "LDHA", "GAPDH", "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "CD74")
h_idx <- match(hallmark_syms, unname(sym_map[rownames(dds)]))
ok_h <- !is.na(h_idx)
hallmark_df <- data.frame(
  symbol = hallmark_syms[ok_h],
  buggy_lfc = res_bug$log2FoldChange[h_idx[ok_h]],
  fixed_lfc = res_fix$log2FoldChange[h_idx[ok_h]],
  padj = res_mle$padj[h_idx[ok_h]],
  replaced = replaced_flag[h_idx[ok_h]],
  stringsAsFactors = FALSE
)

max_abs_delta_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
max_abs_delta_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

cat(sprintf("\nn_input=%d | n_tested=%d | n_sig05=%d | n_replaced=%d\n",
            nrow(dds), sum(tested), sum(sig05), sum(replaced_flag)))
cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
            sum(flips_all), n_flips_sig, sum(sig_d1), max_abs_delta_sig, max_abs_delta_all))
cat(sprintf("Comparators on %d sig05 flips: voom FIXED %d/%d (bug %d) | Wilcox FIXED %d/%d (bug %d, ties %d)\n",
            n_flips_sig, voom_agree_fix, n_flips_sig, voom_agree_bug,
            wilcox_agree_fix, n_flips_sig, wilcox_agree_bug, wilcox_ties))
cat("\nHallmark biological verification (paper Fig 5 & Fig S4):\n")
print(hallmark_df)
if (nrow(top_flips_df) > 0) {
  cat("\nTop sig05 sign-flips:\n")
  print(head(top_flips_df, 20))
}

out <- list(
  pmcid = "PMC10982989",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  contrast = list(
    label = "TCGA_LUAD_High_PI_vs_Low_PI",
    design = "~ pi_cluster",
    shrinkage = "apeglm",
    coef = coef_name,
    n_primary_luad_total = n_samp,
    n_sig_genes_matched = length(sig_idx),
    n_low_pi = sum(final_cl == "Low_PI"),
    n_high_pi = sum(final_cl == "High_PI"),
    published_n_low_pi = 196L,
    published_n_high_pi = 211L,
    n_replaceable_samples = length(final_idx),
    n_input = nrow(dds),
    n_genes_tested = sum(tested),
    n_sig05 = sum(sig05),
    n_replaced = sum(replaced_flag),
    n_total_flips = sum(flips_all),
    n_sig_flips = n_flips_sig,
    n_sig_delta_ge_1 = sum(sig_d1),
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_fixed = voom_agree_fix,
    voom_agree_buggy = voom_agree_bug,
    wilcox_agree_fixed = wilcox_agree_fix,
    wilcox_agree_buggy = wilcox_agree_bug,
    wilcox_ties = wilcox_ties,
    hallmark_check = hallmark_df,
    top_sig_flips = head(top_flips_df, 30)
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
