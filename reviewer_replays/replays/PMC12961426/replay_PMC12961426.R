#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12961426)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12961426
# ---------------------------------------------------------------------------
# Standalone replay for PMC12961426 (Nucleic Acids Research, 2026-02-24; DOI: 10.1093/nar/gkag190)
# Paper: "Control of retrotransposon-driven activation of the interferon response by the
#         double-stranded RNA binding protein DGCR8"
# Datasets reprocessed from raw reads in PMC12961426 (Methods: "22qDS datasets analysis" &
#   "RNA-sequencing preprocessing and expression analysis", DESeq2 v1.36 + lfcShrink(type="apeglm")):
#   1) GSE46562: iPSC-derived neurons from 22q11.2DS patients vs controls
#      - All 19 GEO samples: 10 patient samples (8 donors + 2 _dup clones) vs 9 control samples (7 donors + 2 _dup clones)
#      - Unique-donor sensitivity (15 samples, excluding 4 _dup clones): 8 patients vs 7 controls (matches Fig. 6H caption)
#   2) GSE184790: Peripheral blood T cells from 22q11.2DS patients (n=13) vs healthy controls (n=6)
# Raw integer counts: official NCBI GEO GRCh38.p13 raw count matrices
#   (GSE46562_raw_counts_GRCh38.p13_NCBI.tsv.gz, GSE184790_raw_counts_GRCh38.p13_NCBI.tsv.gz)
#   mapped to HGNC symbols via NCBI Homo_sapiens.gene_info.gz.

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12961426")
out_json <- file.path(data_dir, "replay_result.json")

# Load NCBI GeneID -> Symbol mapping
gene_info <- read.delim(
  gzfile(file.path(data_dir, "Homo_sapiens.gene_info.gz")),
  header = TRUE, sep = "\t", quote = "", comment.char = "",
  stringsAsFactors = FALSE, check.names = FALSE
)
sym_map <- setNames(gene_info$Symbol, as.character(gene_info$GeneID))
chr_map <- setNames(gene_info$chromosome, as.character(gene_info$GeneID))
loc_map <- setNames(gene_info$map_location, as.character(gene_info$GeneID))

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_cohort_replay <- function(label, cnt_file, sample_ids, conditions, design_desc) {
  cat(sprintf("\n====================================================================\n"))
  cat(sprintf("Running replay: %s\n", label))
  cat(sprintf("====================================================================\n"))

  raw_df <- read.delim(
    gzfile(file.path(data_dir, cnt_file)),
    header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE
  )
  gene_ids <- as.character(raw_df[[1]])
  cnt <- as.matrix(raw_df[, -1, drop = FALSE])
  rownames(cnt) <- gene_ids
  storage.mode(cnt) <- "integer"

  stopifnot(all(sample_ids %in% colnames(cnt)))
  cnt <- cnt[, sample_ids, drop = FALSE]

  meta <- data.frame(
    sample_id = sample_ids,
    condition = factor(conditions, levels = c("control", "patient")),
    row.names = sample_ids,
    stringsAsFactors = FALSE
  )

  cat(sprintf("Loaded %d genes x %d samples (patient=%d, control=%d)\n",
              nrow(cnt), ncol(cnt), sum(meta$condition == "patient"), sum(meta$condition == "control")))

  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = meta, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "condition_patient_vs_control"
  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Independent comparator 1: limma-voom
  nonzero <- rowSums(counts(dds)) > 0
  mm <- model.matrix(~ condition, data = meta)
  dge <- calcNormFactors(DGEList(counts = counts(dds)[nonzero, , drop = FALSE]))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "conditionpatient", number = Inf, sort.by = "none")

  voom_lfc <- rep(NA_real_, nrow(dds))
  names(voom_lfc) <- rownames(dds)
  voom_lfc[rownames(voom_tt)] <- voom_tt$logFC
  voom_padj <- rep(NA_real_, nrow(dds))
  names(voom_padj) <- rownames(dds)
  voom_padj[rownames(voom_tt)] <- voom_tt$adj.P.Val

  # Independent comparator 2: Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(meta$condition == "patient")
  idx_neg <- which(meta$condition == "control")

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  g_sym <- unname(sym_map[rownames(dds)])
  g_sym[is.na(g_sym)] <- rownames(dds)[is.na(g_sym)]

  df <- data.frame(
    gene_id     = rownames(dds),
    gene_symbol = g_sym,
    baseMean    = res_wald$baseMean,
    mle_lfc     = res_wald$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    buggy_lfcSE = res_bug$lfcSE,
    fixed_lfc   = res_fix$log2FoldChange,
    fixed_lfcSE = res_fix$lfcSE,
    pvalue      = res_wald$pvalue,
    padj        = res_wald$padj,
    is_replaced = is_rep,
    voom_lfc    = voom_lfc,
    voom_padj   = voom_padj,
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_replaced        <- sum(df$is_replaced)
  n_total_flips     <- sum(df$sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df    <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
  sig_replaced_df <- add_details(df[df$sig05 & df$is_replaced, , drop = FALSE][order(-df$abs_delta[df$sig05 & df$is_replaced]), , drop = FALSE])
  top_flips_df    <- add_details(head(df[df$sign_flip, , drop = FALSE][order(df$padj[df$sign_flip]), , drop = FALSE], 20))

  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  # Biological cross-check: 22q11.2 deleted genes & canonical ISGs from Fig. 6G-H
  check_genes <- c("DGCR8", "COMT", "PRODH", "RANBP1", "TRMT2A", "HIRA", "CLTCL1", "TBX1",
                   "ISG15", "IFIT1", "IFIT2", "IFIT3", "IFI27", "IFI44", "IFI44L",
                   "MX1", "MX2", "OAS1", "OAS2", "OAS3", "STAT1", "STAT2", "RSAD2", "IFIH1")
  bio_sub <- add_details(df[df$gene_symbol %in% check_genes, , drop = FALSE])
  bio_sub <- bio_sub[order(bio_sub$padj), , drop = FALSE]

  classification <- if (n_replaced == 0L) {
    "REPLAYED_ZERO_REPLACED"
  } else if (n_sig_flips > 0L) {
    "REPLAYED_SIG_FLIP"
  } else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
    "REPLAYED_SHIFT_ONLY"
  } else {
    "REPLAYED_NEARMISS"
  }

  cat(sprintf("Classification: %s\n", classification))
  cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_replaced=%d | n_sig_replaced=%d\n",
              sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced, nrow(sig_replaced_df)))
  cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
  cat(sprintf("limma-voom agrees with fixed (sig flips): %d/%d | Wilcoxon AUC agrees with fixed: %d/%d\n",
              voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))

  if (nrow(sig_flips_df) > 0) {
    cat("\nSignificant sign flips (padj < 0.05):\n")
    print(head(sig_flips_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 25))
  } else if (nrow(top_flips_df) > 0) {
    cat("\nTop non-sig flips (by padj):\n")
    print(head(top_flips_df[, c("gene_id","gene_symbol","baseMean","padj","mle_lfc","buggy_lfc","fixed_lfc","abs_delta","voom_lfc","wilcox_auc","n_samples_replaced")], 10))
  }

  cat("\nKey 22q11.2 & ISG sanity check (DGCR8 should be ~-1 LFC down in 22q11.2DS):\n")
  print(head(bio_sub[, c("gene_symbol","baseMean","buggy_lfc","fixed_lfc","padj","is_replaced","sig_flip")], 15))

  list(
    cohort = label,
    count_file = cnt_file,
    classification = classification,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(dds$replaceable),
    cell_counts = as.list(table(meta$condition)),
    design_formula = "~ condition",
    design_description = design_desc,
    coef = coef_name,
    n_genes_input = nrow(dds),
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
    n_replaced = n_replaced,
    n_sig_replaced = nrow(sig_replaced_df),
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_sig_flips = voom_agree_n,
    wilcox_agree_sig_flips = wilcox_agree_n,
    sig_flips = sig_flips_df,
    top_sig_replaced = head(sig_replaced_df, 20),
    top_non_sig_flips = head(top_flips_df, 10),
    bio_sanity_check = bio_sub
  )
}

# --- Cohort 1A: GSE46562 all 19 samples (10 patient vs 9 control, incl. 4 duplicate clones) ---
gse46562_all_ids <- c(
  "GSM1132421", "GSM1132422", "GSM1132423", "GSM1132424", # patients (1804, 22q11-30, 537, 22q11-15)
  "GSM1132425", "GSM1132426", "GSM1132427",               # control (iPSC5, iPSC6, iPSC2)
  "GSM2375461", "GSM2375462", "GSM2375463", "GSM2375464", # control (3113C4, 553C2, 690C5, iPS1)
  "GSM2375465", "GSM2375466",                             # control _dup (iPS1_dup, iPSC2_dup)
  "GSM2375467", "GSM2375468", "GSM2375469", "GSM2375470", # patients (1220C2, 1275C9, 22q1110C5, 22q1160)
  "GSM2375471", "GSM2375472"                              # patients _dup (22q1130_dup, 22q1115_dup)
)
gse46562_all_cond <- c(
  "patient", "patient", "patient", "patient",
  "control", "control", "control",
  "control", "control", "control", "control",
  "control", "control",
  "patient", "patient", "patient", "patient",
  "patient", "patient"
)

# --- Cohort 1B: GSE46562 unique donors (8 patients vs 7 controls, excluding 4 _dup clones) ---
dup_gsms <- c("GSM2375465", "GSM2375466", "GSM2375471", "GSM2375472")
keep_uniq <- !(gse46562_all_ids %in% dup_gsms)
gse46562_uniq_ids  <- gse46562_all_ids[keep_uniq]
gse46562_uniq_cond <- gse46562_all_cond[keep_uniq]

# --- Cohort 2: GSE184790 all 19 samples (13 patients vs 6 controls) ---
gse184790_ids <- c(
  "GSM5597469", "GSM5597470", "GSM5597471", "GSM5597472", "GSM5597473",
  "GSM5597474", "GSM5597475", "GSM5597476", "GSM5597477", "GSM5597478",
  "GSM5597479", "GSM5597480", "GSM5597481", "GSM5597482", "GSM5597483",
  "GSM5597484", "GSM5597485", "GSM5597486", "GSM5597487"
)
gse184790_cond <- c(
  "patient", "patient", "patient", "control", "patient",
  "patient", "control", "control", "control", "patient",
  "control", "patient", "patient", "patient", "patient",
  "patient", "patient", "patient", "control"
)

r_46562_uniq <- run_cohort_replay(
  "GSE46562_unique_donors_8v7",
  "GSE46562_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  gse46562_uniq_ids, gse46562_uniq_cond,
  "GSE46562 iPSC-derived neurons unique donors (8 patients vs 7 controls, excluding 4 _dup clones; matches Fig. 6H n=8 vs n=7)"
)

r_46562_all <- run_cohort_replay(
  "GSE46562_all_samples_10v9",
  "GSE46562_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  gse46562_all_ids, gse46562_all_cond,
  "GSE46562 iPSC-derived neurons all 19 GEO samples (10 patient vs 9 control, including 4 duplicate clones)"
)

r_184790 <- run_cohort_replay(
  "GSE184790_Tcells_13v6",
  "GSE184790_raw_counts_GRCh38.p13_NCBI.tsv.gz",
  gse184790_ids, gse184790_cond,
  "GSE184790 peripheral blood T cells (13 patients vs 6 controls; matches Fig. 6H n=13 vs n=6)"
)

out_obj <- list(
  pmcid = "PMC12961426",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  cohorts = list(
    GSE46562_unique_donors_8v7 = r_46562_uniq,
    GSE46562_all_samples_10v9 = r_46562_all,
    GSE184790_Tcells_13v6 = r_184790
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved combined replay JSON:", out_json, "\n")
