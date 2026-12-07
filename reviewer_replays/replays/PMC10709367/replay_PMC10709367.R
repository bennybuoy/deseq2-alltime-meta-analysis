#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10709367)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367
# ---------------------------------------------------------------------------
# Replay script for PMC10709367 (Nat Commun 2023; Hackert et al., rgb-lab/inflamed_neutrophil_transcriptome)
# Exact reproduction of authors' scripts/inflammatory_meta/3a_inflammatory_DE_testing.Rmd
# Study replayed: Miralda I 2020 (GSE137351: 4 HC vs 12 F.alocis; F.alocis n = 12 >= minReplicatesForReplace = 7)
# Note: The second n>=7 study in the meta-analysis (Mistry P 2019, GSE139358_GSE139360: 11 HC vs 17 Lupus_NDN)
# only deposits RPKM/BigWig on GEO and authors' Salmon RDS is not deposited on GitHub/Zenodo.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10709367")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10709367_out.json")

cat("=== PMC10709367 Replay (Miralda I 2020, GSE137351: 4 HC vs 12 F.alocis) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

# 1. Load raw HTSeq counts for GSE137351
cnt_df <- read.delim(file.path(data_dir, "GSE137351_htseq_rawCounts.txt.gz"),
                     check.names = FALSE, stringsAsFactors = FALSE)
cnt_mat <- as.matrix(cnt_df[, -1])
rownames(cnt_mat) <- cnt_df[[1]]
storage.mode(cnt_mat) <- "integer"
cat("Loaded GSE137351 counts:", nrow(cnt_mat), "genes x", ncol(cnt_mat), "samples\n")

# 2. Construct exact sample metadata matching GSE137351_series_matrix.txt.gz & authors' inflamm_salmon_metadata_full.xlsx
# Untreated controls (HC, n=4): SU-01-HN-C3_S1, SU-05-HN-C4_S5, SU-09-HN-C1_S09, SU-13-HN-C2_S13
# F. alocis treated (1h, 3h, 6h pooled into F.alocis per authors' metadata, n=12): all remaining 12 columns
sample_ids <- colnames(cnt_mat)
is_hc <- grepl("-HN-C[0-9]", sample_ids)
meta <- data.frame(
  sample_id = sample_ids,
  condition = factor(ifelse(is_hc, "HC", "F.alocis"), levels = c("HC", "F.alocis")),
  stringsAsFactors = FALSE
)
rownames(meta) <- meta$sample_id
cat("Cell counts:\n")
print(table(meta$condition))
stopifnot(sum(meta$condition == "HC") == 4, sum(meta$condition == "F.alocis") == 12)

# 3. Run authors' exact DESeq2 + apeglm pipeline (3a_inflammatory_DE_testing.Rmd lines 48-63)
dds <- DESeqDataSetFromMatrix(
  countData = round(cnt_mat),
  colData   = meta,
  design    = ~ condition
)
dds$condition <- relevel(dds$condition, ref = "HC")
keep <- rowSums(counts(dds)) > 1
dds <- dds[keep, ]
cat("Genes retained after rowSums(counts) > 1:", nrow(dds), "\n")

dds <- DESeq(dds)
res_raw <- results(dds, name = "condition_F.alocis_vs_HC")

# Buggy default lfcShrink (reads unreplaced counts(dds))
res_bug <- lfcShrink(dds, coef = "condition_F.alocis_vs_HC", type = "apeglm", quiet = TRUE)

# Fixed lfcShrink (substitutes Cook's-replaced counts before shrinkage)
dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = "condition_F.alocis_vs_HC", type = "apeglm", quiet = TRUE)

# 4. Map Ensembl IDs to HGNC symbols for reporting & published Source Data Figure 3c cross-check
map_file <- file.path(data_dir, "ensg_to_symbol.tsv")
sym_map <- NULL
if (file.exists(map_file)) {
  mf <- read.delim(map_file, stringsAsFactors = FALSE)
  sym_map <- setNames(mf$symbol, mf$ensembl_gene_id)
}
get_sym <- function(ensg) {
  if (is.null(sym_map)) return(ensg)
  s <- unname(sym_map[ensg])
  ifelse(is.na(s) | s == "", ensg, s)
}

# Cross-check against published Source Data Figure 3c (Miralda I 2020_condition_F.alocis_Hs, 221 core genes)
pub_check <- list(available = FALSE)
fig3c_file <- file.path(data_dir, "source-data_Figure3c.csv")
if (file.exists(fig3c_file) && !is.null(sym_map)) {
  f3c <- read.csv(fig3c_file, check.names = FALSE, stringsAsFactors = FALSE)
  row_mir <- f3c[f3c$study_id == "Miralda I 2020_condition_F.alocis_Hs", , drop = FALSE]
  if (nrow(row_mir) == 1) {
    pub_genes <- setdiff(colnames(row_mir), "study_id")
    pub_vals  <- as.numeric(row_mir[1, pub_genes])
    names(pub_vals) <- pub_genes
    our_syms <- get_sym(rownames(dds))
    m_idx <- match(pub_genes, our_syms)
    ok <- !is.na(m_idx) & !is.na(pub_vals) & !is.na(res_bug$log2FoldChange[m_idx])
    pub_check <- list(
      available = TRUE,
      n_core_genes_published = length(pub_genes),
      n_core_genes_matched = sum(ok),
      pearson_r_buggy_vs_published = cor(res_bug$log2FoldChange[m_idx][ok], pub_vals[ok], method = "pearson"),
      spearman_rho_buggy_vs_published = cor(res_bug$log2FoldChange[m_idx][ok], pub_vals[ok], method = "spearman"),
      pearson_r_fixed_vs_published = cor(res_fix$log2FoldChange[m_idx][ok], pub_vals[ok], method = "pearson"),
      note = "Published values used Salmon length-scaled counts vs GEO HTSeq raw counts here"
    )
    cat(sprintf("Published Fig 3c cross-check (%d/%d core genes): Pearson r=%.4f, Spearman rho=%.4f\n",
                sum(ok), length(pub_genes),
                pub_check$pearson_r_buggy_vs_published,
                pub_check$spearman_rho_buggy_vs_published))
  }
}

# 5. Compute bug metrics
replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
tested   <- !is.na(res_raw$padj)
sig      <- tested & (res_raw$padj < 0.05)

lfc_bug <- res_bug$log2FoldChange
lfc_fix <- res_fix$log2FoldChange
delta   <- lfc_bug - lfc_fix
abs_delta <- abs(delta)

valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
flips_all <- valid & (sign(lfc_bug) * sign(lfc_fix) < 0)
flips_sig <- sig & flips_all
sig_d1    <- sig & valid & (abs_delta >= 1.0)

cat(sprintf("RESULTS: tested=%d, sig=%d, replaced=%d (sig=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, max_d_all=%.4f\n",
            sum(tested), sum(sig), sum(replaced), sum(replaced & sig),
            sum(flips_all), sum(flips_sig), sum(sig_d1),
            if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
            if (any(valid)) max(abs_delta[valid]) else 0))

# 6. Independent ground-truth verification: limma-voom + Wilcoxon AUC on normalized counts
cnt_filt <- counts(dds)
norm_counts <- counts(dds, normalized = TRUE)
design_mat <- model.matrix(~ condition, data = meta)
v <- voom(cnt_filt, design_mat, plot = FALSE)
fit_v <- eBayes(lmFit(v, design_mat))
voom_lfc <- fit_v$coefficients[, "conditionF.alocis"]

tr_idx <- which(meta$condition == "F.alocis")
hc_idx <- which(meta$condition == "HC")
n1 <- length(tr_idx); n2 <- length(hc_idx)

compute_auc_vec <- function(idx_vec) {
  sapply(idx_vec, function(gi) {
    x1 <- norm_counts[gi, tr_idx]
    x2 <- norm_counts[gi, hc_idx]
    r <- rank(c(x1, x2))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  })
}

sig_flip_idx <- which(flips_sig)
sig_flip_idx <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]

voom_sig_agree <- 0; voom_sig_tot <- 0
auc_sig_agree  <- 0; auc_sig_tot  <- 0
sig_flip_genes <- list()

if (length(sig_flip_idx) > 0) {
  aucs_sig <- compute_auc_vec(sig_flip_idx)
  for (k in seq_along(sig_flip_idx)) {
    gi <- sig_flip_idx[k]
    vl <- unname(voom_lfc[gi])
    av <- aucs_sig[k]
    if (!is.na(vl) && vl != 0) {
      voom_sig_tot <- voom_sig_tot + 1
      if (sign(vl) == sign(lfc_fix[gi])) voom_sig_agree <- voom_sig_agree + 1
    }
    if (!is.na(av) && av != 0.5) {
      auc_sig_tot <- auc_sig_tot + 1
      if (sign(av - 0.5) == sign(lfc_fix[gi])) auc_sig_agree <- auc_sig_agree + 1
    }
    if (k <= 30) {
      sig_flip_genes[[k]] <- list(
        gene_id = rownames(dds)[gi],
        gene_symbol = get_sym(rownames(dds)[gi]),
        baseMean = res_raw$baseMean[gi],
        padj = res_raw$padj[gi],
        lfc_unshrunk = res_raw$log2FoldChange[gi],
        lfc_buggy_default = lfc_bug[gi],
        lfc_fixed_replaced = lfc_fix[gi],
        abs_delta = abs_delta[gi],
        direction_buggy = ifelse(lfc_bug[gi] > 0, "UP (❌)", "DOWN (❌)"),
        direction_fixed = ifelse(lfc_fix[gi] > 0, "UP (✅)", "DOWN (✅)"),
        voom_lfc = vl,
        wilcoxon_auc = av
      )
    }
  }
}

# Top shifted significant replaced genes
sig_rep_idx <- which(sig & replaced & valid)
sig_rep_idx <- sig_rep_idx[order(abs_delta[sig_rep_idx], decreasing = TRUE)]
top_shift_genes <- list()
for (k in seq_len(min(15, length(sig_rep_idx)))) {
  gi <- sig_rep_idx[k]
  av <- compute_auc_vec(gi)[1]
  top_shift_genes[[k]] <- list(
    gene_id = rownames(dds)[gi],
    gene_symbol = get_sym(rownames(dds)[gi]),
    padj = res_raw$padj[gi],
    lfc_unshrunk = res_raw$log2FoldChange[gi],
    lfc_buggy_default = lfc_bug[gi],
    lfc_fixed_replaced = lfc_fix[gi],
    abs_delta = abs_delta[gi],
    is_sig_flip = isTRUE(flips_sig[gi]),
    voom_lfc = unname(voom_lfc[gi]),
    wilcoxon_auc = av
  )
}

cat(sprintf("Ground truth on %d sig flips: limma-voom agrees with FIXED on %d/%d | Wilcoxon AUC agrees with FIXED on %d/%d\n",
            length(sig_flip_idx), voom_sig_agree, voom_sig_tot, auc_sig_agree, auc_sig_tot))

out <- list(
  pmcid = "PMC10709367",
  study_replayed = "Miralda I 2020 (GSE137351)",
  accession = "GSE137351 (HTSeq raw counts) + GitHub rgb-lab/inflamed_neutrophil_transcriptome",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ condition",
  coef = "condition_F.alocis_vs_HC",
  shrink_type = "apeglm",
  n_samples = nrow(meta),
  cell_counts = as.list(table(meta$condition)),
  n_genes_retained = nrow(dds),
  n_genes_tested = sum(tested),
  n_sig_padj_005 = sum(sig),
  n_replaced = sum(replaced),
  n_replaced_sig = sum(replaced & sig),
  n_total_flips = sum(flips_all),
  n_sig_flips = sum(flips_sig),
  n_sig_delta_ge_1 = sum(sig_d1),
  max_abs_delta_sig = if (any(sig & valid)) max(abs_delta[sig & valid]) else 0,
  max_abs_delta_all = if (any(valid)) max(abs_delta[valid]) else 0,
  limma_voom_agreement_with_fixed = if (voom_sig_tot > 0) sprintf("%d/%d (%.1f%%)", voom_sig_agree, voom_sig_tot, 100 * voom_sig_agree / voom_sig_tot) else "NA (0 sig flips)",
  wilcoxon_auc_agreement_with_fixed = if (auc_sig_tot > 0) sprintf("%d/%d (%.1f%%)", auc_sig_agree, auc_sig_tot, 100 * auc_sig_agree / auc_sig_tot) else "NA (0 sig flips)",
  published_fig3c_crosscheck = pub_check,
  sig_flip_genes_top30 = sig_flip_genes,
  top_shifted_sig_genes = top_shift_genes
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("Saved:", out_json, "\n")
