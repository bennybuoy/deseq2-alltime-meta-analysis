#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12984949)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12984949
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink Cook's-replacement split-brain replay for PMC12984949
# Paper: IJMS 2026, 27(5), 2167; DOI 10.3390/ijms27052167
# "An Interferon-Response Transcriptomic Signature of Lymphovascular Invasion in Prostate Cancer"
# Data:
#   1) GEO GSE220095 (exact external validation cohort: pN0 n=146 vs pN1 n=22; GSE220095_HTSeq_counts.csv.gz)
#   2) TCGA-PRAD (local PRAD_clean.rds GDC STAR-Counts + GDC clinical biotab + Kefeli et al. TCGA-Reports LVI
#      abstraction: 70 definitive LVI-present vs 159 definitive LVI-absent non-neoadjuvant primary tumors)
# Methods (Section 4.2):
#   - Protein-coding genes selected; low-count filter: >= 10 reads in >= 5 samples (paper reports 17,547 genes)
#   - Staged DESeq2 + lfcShrink(type="apeglm"):
#       Model 1: ~ LVI (unadjusted, purely categorical)
#       Model 2: ~ gleason_bin + pT_bin + LVI (Gleason <=7 vs >=8; pT2 vs pT3/T4; purely categorical primary model)
#       GSE220095: ~ pN (pN1 vs pN0; identical DESeq2 + apeglm protocol)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12984949")
prad_rds <- readRDS(file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "PRAD_clean.rds"))

# Gene annotation from PRAD_clean.rds (GENCODE v36)
gi <- prad_rds$gene_info
gi$ensg_base <- sub("\\.[0-9]+$", "", gi$gene_id)
pc_ensg <- unique(gi$ensg_base[gi$gene_type == "protein_coding"])
ensg_to_sym <- setNames(gi$gene_name, gi$ensg_base)

ifn_genes <- c("BST2","IFITM1","CMPK2","IFIT3","MX2","IFIT2","IFI44L","XAF1","MX1","IFI27","RSAD2","IFIT1","OASL","ISG15")

calc_wilcox_auc <- function(norm_mat, is_case) {
  n1 <- sum(is_case)
  n0 <- sum(!is_case)
  apply(norm_mat, 1, function(x) {
    r <- rank(x)
    (sum(r[is_case]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  })
}

run_replay <- function(cts, meta, design_formula, coef_name, case_mask, gene_syms, label, voom_coef) {
  cat("\n========================================\n")
  cat("Analysis:", label, "| design:", deparse(design_formula), "| n=", nrow(meta), "\n")
  flush.console()

  stopifnot(all(cts == floor(cts)), all(cts >= 0))
  storage.mode(cts) <- "integer"

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = meta, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  stopifnot(coef_name %in% resultsNames(dds))

  res_wald <- results(dds, name = coef_name)
  n_replaced <- sum(mcols(dds)$replace, na.rm = TRUE)
  replaced_genes <- rownames(dds)[which(mcols(dds)$replace)]

  # BUGGY default lfcShrink (reads raw counts)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  # FIXED lfcShrink (substitutes Cook's-replaced counts)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)
  stopifnot(all.equal(res_buggy$padj, res_fixed$padj))

  df <- data.frame(
    gene_id = rownames(res_buggy),
    gene_name = unname(gene_syms[rownames(res_buggy)]),
    baseMean = res_buggy$baseMean,
    lfc_wald = res_wald$log2FoldChange,
    lfc_buggy = res_buggy$log2FoldChange,
    lfc_fixed = res_fixed$log2FoldChange,
    padj = res_buggy$padj,
    replaced = rownames(res_buggy) %in% replaced_genes,
    stringsAsFactors = FALSE
  )
  df$delta <- df$lfc_buggy - df$lfc_fixed
  df$abs_delta <- abs(df$delta)
  df$sign_flip <- !is.na(df$lfc_buggy) & !is.na(df$lfc_fixed) &
                  (sign(df$lfc_buggy) != sign(df$lfc_fixed)) &
                  (df$lfc_buggy != 0) & (df$lfc_fixed != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05
  df$paper_deg_buggy <- df$sig & abs(df$lfc_buggy) > 0.59
  df$paper_deg_fixed <- df$sig & abs(df$lfc_fixed) > 0.59

  # limma-voom comparator
  dge <- DGEList(counts = cts)
  dge <- calcNormFactors(dge)
  des <- model.matrix(design_formula, data = meta)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = voom_coef, number = Inf, sort.by = "none")
  df$voom_lfc <- tt[df$gene_id, "logFC"]
  df$voom_padj <- tt[df$gene_id, "adj.P.Val"]

  # Wilcoxon AUC on normalized counts
  norm_cts <- counts(dds, normalized = TRUE)
  df$wilcox_auc <- calc_wilcox_auc(norm_cts, case_mask)
  df$wilcox_dir <- sign(df$wilcox_auc - 0.5)

  n_genes_tested <- sum(!is.na(df$padj))
  n_total_flips <- sum(df$sign_flip)
  n_sig_flips <- sum(df$sign_flip & df$sig)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0

  sig_flips_df <- df[df$sign_flip & df$sig, ]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), ]
  agree_fixed_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sign(sig_flips_df$voom_lfc)) else 0
  agree_buggy_voom <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sign(sig_flips_df$voom_lfc)) else 0
  agree_fixed_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_fixed) == sig_flips_df$wilcox_dir) else 0
  agree_buggy_wilcox <- if (nrow(sig_flips_df) > 0) sum(sign(sig_flips_df$lfc_buggy) == sig_flips_df$wilcox_dir) else 0

  ifn_df <- df[df$gene_name %in% ifn_genes, ]

  cat(sprintf("n_genes_input=%d n_genes_tested=%d n_replaced=%d\n", nrow(df), n_genes_tested, n_replaced))
  cat(sprintf("n_total_flips=%d n_sig_flips=%d n_sig_delta_ge_1=%d max_abs_delta_sig=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("Paper DEGs (padj<0.05 & |LFC|>0.59): buggy=%d, fixed=%d\n",
              sum(df$paper_deg_buggy, na.rm=TRUE), sum(df$paper_deg_fixed, na.rm=TRUE)))
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("Sig-flip agreement: fixed_vs_voom=%d/%d, buggy_vs_voom=%d/%d, fixed_vs_wilcox=%d/%d, buggy_vs_wilcox=%d/%d\n",
                agree_fixed_voom, nrow(sig_flips_df), agree_buggy_voom, nrow(sig_flips_df),
                agree_fixed_wilcox, nrow(sig_flips_df), agree_buggy_wilcox, nrow(sig_flips_df)))
    cat("Top sig flips:\n")
    print(head(sig_flips_df[, c("gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 15))
  }
  cat("14-gene IFN module summary (n_up_fixed=", sum(ifn_df$lfc_fixed > 0, na.rm=TRUE),
      ", n_sig=", sum(ifn_df$sig, na.rm=TRUE), ", min_padj=", min(ifn_df$padj, na.rm=TRUE), "):\n", sep="")
  print(ifn_df[, c("gene_name","baseMean","lfc_buggy","lfc_fixed","padj","replaced")])
  flush.console()

  list(
    label = label,
    design = deparse(design_formula),
    n_samples = nrow(meta),
    n_genes_input = nrow(df),
    n_genes_tested = n_genes_tested,
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    paper_deg_buggy = sum(df$paper_deg_buggy, na.rm = TRUE),
    paper_deg_fixed = sum(df$paper_deg_fixed, na.rm = TRUE),
    voom_agreement_fixed_sig_flips = agree_fixed_voom,
    voom_agreement_buggy_sig_flips = agree_buggy_voom,
    wilcox_agreement_fixed_sig_flips = agree_fixed_wilcox,
    wilcox_agreement_buggy_sig_flips = agree_buggy_wilcox,
    top_sig_flips = head(sig_flips_df[, c("gene_id","gene_name","baseMean","lfc_wald","lfc_buggy","lfc_fixed","delta","padj","voom_lfc","wilcox_auc")], 25),
    ifn_module = ifn_df[, c("gene_name","baseMean","lfc_buggy","lfc_fixed","padj","replaced")]
  )
}

# ==============================================================================
# PART 1: GSE220095 exact external validation cohort (pN0 n=146 vs pN1 n=22)
# ==============================================================================
lines <- readLines(gzfile(file.path(data_dir, "GSE220095_series_matrix.txt.gz")))
chars <- grep("^!Sample_characteristics_ch1", lines, value = TRUE)
alt_ids <- sub("^alternative sample_id: ", "", gsub("\"", "", strsplit(grep("alternative sample_id:", chars, value = TRUE)[1], "\t")[[1]][-1]))
pn_vals <- sub("^pathological n_stage: ", "", gsub("\"", "", strsplit(grep("pathological n_stage:", chars, value = TRUE)[1], "\t")[[1]][-1]))

meta_gse <- data.frame(sample_id = alt_ids, pN = pn_vals, stringsAsFactors = FALSE)
meta_gse <- meta_gse[meta_gse$pN %in% c("pN0", "pN1"), , drop = FALSE]
meta_gse$pN <- factor(meta_gse$pN, levels = c("pN0", "pN1"))
rownames(meta_gse) <- meta_gse$sample_id
stopifnot(sum(meta_gse$pN == "pN0") == 146, sum(meta_gse$pN == "pN1") == 22)

gse_raw <- read.csv(gzfile(file.path(data_dir, "GSE220095_HTSeq_counts.csv.gz")), row.names = 1, check.names = FALSE)
cts_gse <- as.matrix(gse_raw[, rownames(meta_gse), drop = FALSE])
gse_ensg_base <- sub("\\.[0-9]+$", "", rownames(cts_gse))
# Apply paper filter: protein-coding genes + >=10 reads in >=5 samples
keep_gse <- (gse_ensg_base %in% pc_ensg) & (rowSums(cts_gse >= 10) >= 5)
cts_gse_f <- cts_gse[keep_gse, , drop = FALSE]
gse_syms <- setNames(ensg_to_sym[sub("\\.[0-9]+$", "", rownames(cts_gse_f))], rownames(cts_gse_f))

res_gse <- run_replay(cts_gse_f, meta_gse, ~ pN, "pN_pN1_vs_pN0", meta_gse$pN == "pN1", gse_syms, "GSE220095_pN1_vs_pN0", "pNpN1")
res_gse$cell_counts <- list(pN0 = 146L, pN1 = 22L)

# ==============================================================================
# PART 2: TCGA-PRAD (Model 1 ~ LVI, Model 2 ~ gleason_bin + pT_bin + LVI)
# ==============================================================================
lvi_df <- read.delim(file.path(data_dir, "tcga_prad_lvi_parsed.tsv"), stringsAsFactors = FALSE)
lvi_df <- lvi_df[lvi_df$lvi %in% c("Present", "Absent"), , drop = FALSE]

sm <- prad_rds$sample_meta
cts_prad <- prad_rds$counts
is_prim <- sm$sample_type_code == "01"
sm <- sm[is_prim, , drop = FALSE]
cts_prad <- cts_prad[, is_prim, drop = FALSE]
keep_dedup <- !duplicated(sm$patient_id)
sm <- sm[keep_dedup, , drop = FALSE]
cts_prad <- cts_prad[, keep_dedup, drop = FALSE]
colnames(cts_prad) <- sm$patient_id

common_pts <- intersect(sm$patient_id, lvi_df$patient_id)
meta_prad <- lvi_df[match(common_pts, lvi_df$patient_id), , drop = FALSE]
meta_prad$LVI <- factor(meta_prad$lvi, levels = c("Absent", "Present"))
meta_prad$gleason_num <- suppressWarnings(as.numeric(meta_prad$gleason))
meta_prad$gleason_bin <- factor(ifelse(is.na(meta_prad$gleason_num), NA,
                                       ifelse(meta_prad$gleason_num <= 7, "G_le7", "G_ge8")),
                                levels = c("G_le7", "G_ge8"))
meta_prad$pT_bin <- factor(ifelse(grepl("^T2", meta_prad$pT), "T2",
                                  ifelse(grepl("^T[34]", meta_prad$pT), "T3_T4", NA)),
                           levels = c("T2", "T3_T4"))
rownames(meta_prad) <- meta_prad$patient_id

# Model 1: unadjusted ~ LVI
cts_m1 <- cts_prad[, rownames(meta_prad), drop = FALSE]
keep_m1 <- (gi$gene_type == "protein_coding") & (rowSums(cts_m1 >= 10) >= 5)
cts_m1_f <- cts_m1[keep_m1, , drop = FALSE]
prad_syms <- setNames(gi$gene_name[keep_m1], rownames(cts_m1_f))

res_m1 <- run_replay(cts_m1_f, meta_prad, ~ LVI, "LVI_Present_vs_Absent", meta_prad$LVI == "Present", prad_syms, "TCGA_PRAD_Model1_unadjusted_LVI", "LVIPresent")
res_m1$cell_counts <- list(Absent = sum(meta_prad$LVI == "Absent"), Present = sum(meta_prad$LVI == "Present"))

# Model 2: adjusted ~ gleason_bin + pT_bin + LVI (complete cases for Gleason + pT)
meta_m2 <- meta_prad[!is.na(meta_prad$gleason_bin) & !is.na(meta_prad$pT_bin), , drop = FALSE]
cts_m2 <- cts_prad[, rownames(meta_m2), drop = FALSE]
keep_m2 <- (gi$gene_type == "protein_coding") & (rowSums(cts_m2 >= 10) >= 5)
cts_m2_f <- cts_m2[keep_m2, , drop = FALSE]
prad_syms2 <- setNames(gi$gene_name[keep_m2], rownames(cts_m2_f))

m2_cells <- table(paste(meta_m2$gleason_bin, meta_m2$pT_bin, meta_m2$LVI, sep = "_"))
cat("TCGA-PRAD Model 2 cell counts:\n")
print(m2_cells)
res_m2 <- run_replay(cts_m2_f, meta_m2, ~ gleason_bin + pT_bin + LVI, "LVI_Present_vs_Absent", meta_m2$LVI == "Present", prad_syms2, "TCGA_PRAD_Model2_adj_Gleason_pT_LVI", "LVIPresent")
res_m2$cell_counts <- as.list(setNames(as.integer(m2_cells), names(m2_cells)))

out <- list(
  pmcid = "PMC12984949",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  runs = list(
    GSE220095_pN = res_gse,
    TCGA_PRAD_Model1 = res_m1,
    TCGA_PRAD_Model2 = res_m2
  )
)
write_json(out, file.path(data_dir, "replay_PMC12984949_out.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved replay_PMC12984949_out.json\n")
