#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13510167)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13510167
# ---------------------------------------------------------------------------
# Standalone replay for PMC13510167 (Bioengineering, 2026; DOI: 10.3390/bioengineering13080853)
# Paper: "An Integrative Bioinformatics Framework Nominates Candidate Limbal Stem-Cell Exosome Cargo
#         for Keratoconus by Coupling Corneal Transcriptomics, Disease-Gene Evidence and
#         Extracellular-Vesicle Repositories"
# Dataset: NCBI GEO GSE77938 (Discovery: 8 KTCN vs 8 non-KTCN; Replication: 17 KTCN vs 17 non-KTCN)
# Design: ~ group (run independently in Discovery and Replication cohorts)
# Pre-filter: >= 10 counts in >= min_group_size samples (8 in Discovery, 17 in Replication)
# Shrinkage: DESeq2 + lfcShrink(type = "apeglm")

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13510167")
disc_path <- file.path(data_dir, "GSE77938_discovery_gene_counts.txt.gz")
repl_path <- file.path(data_dir, "GSE77938_replication_gene_counts.txt.gz")
annot_path <- file.path(data_dir, "gene_annotations.tsv")
out_json  <- file.path(data_dir, "replay_result.json")

annot_df <- if (file.exists(annot_path)) {
  read.delim(annot_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
} else {
  data.frame(gene_id = character(0), gene_symbol = character(0), biotype = character(0), stringsAsFactors = FALSE)
}
sym_map <- setNames(annot_df$gene_symbol, annot_df$gene_id)
bio_map <- setNames(annot_df$biotype, annot_df$gene_id)

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_cohort <- function(path, cohort_name) {
  raw_df <- read.delim(gzfile(path), header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
  gene_ids <- raw_df[[1]]
  cnt <- as.matrix(raw_df[, -1, drop = FALSE])
  rownames(cnt) <- gene_ids
  storage.mode(cnt) <- "integer"

  # Verified from GSE77938_series_matrix.txt.gz: KC_* = KTCN, KR_* = non-KTCN control
  snames <- colnames(cnt)
  stopifnot(all(grepl("^(KC|KR)_", snames)))
  grp <- ifelse(grepl("^KC_", snames), "KTCN", "control")
  meta <- data.frame(
    sample_id = snames,
    group = factor(grp, levels = c("control", "KTCN")),
    row.names = snames,
    stringsAsFactors = FALSE
  )

  min_grp <- min(table(meta$group))
  keep <- rowSums(cnt >= 10L) >= min_grp
  cnt_f <- cnt[keep, , drop = FALSE]

  cat(sprintf("\n--- %s cohort: %d raw genes -> %d filtered (>=10 in >=%d samples), KTCN=%d, control=%d ---\n",
              cohort_name, nrow(cnt), nrow(cnt_f), min_grp,
              sum(meta$group == "KTCN"), sum(meta$group == "control")))

  dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = ~ group)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "group_KTCN_vs_control"
  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Independent comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
  mm <- model.matrix(~ group, data = meta)
  dge <- calcNormFactors(DGEList(counts = counts(dds)))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "groupKTCN", number = Inf, sort.by = "none")

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(meta$group == "KTCN")
  idx_neg <- which(meta$group == "control")

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  df <- data.frame(
    gene_id     = rownames(dds),
    gene_symbol = ifelse(rownames(dds) %in% names(sym_map), unname(sym_map[rownames(dds)]), rownames(dds)),
    biotype     = ifelse(rownames(dds) %in% names(bio_map), unname(bio_map[rownames(dds)]), ""),
    baseMean    = res_wald$baseMean,
    mle_lfc     = res_wald$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    fixed_lfc   = res_fix$log2FoldChange,
    pvalue      = res_wald$pvalue,
    padj        = res_wald$padj,
    is_replaced = is_rep,
    voom_lfc    = voom_tt[rownames(dds), "logFC"],
    voom_padj   = voom_tt[rownames(dds), "adj.P.Val"],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$deg_bug   <- df$sig05 & abs(df$buggy_lfc) > 1.0
  df$deg_fix   <- df$sig05 & abs(df$fixed_lfc) > 1.0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  sig_flips_df <- add_details(df[df$sig_flip, , drop = FALSE][order(-df$abs_delta[df$sig_flip]), , drop = FALSE])
  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_replaced        <- sum(df$is_replaced)
  n_total_flips     <- sum(df$sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  cat(sprintf("%s: replaceable=%d | tested=%d | sig05=%d | replaced=%d | total_flips=%d | sig_flips=%d | sig_delta>=1=%d | max_abs_delta_sig=%.4f\n",
              cohort_name, sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced,
              n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("%s DEG (padj<0.05 & |LFC|>1): buggy=%d (up=%d, down=%d) | fixed=%d (up=%d, down=%d) | only_buggy=%d | only_fixed=%d\n",
              cohort_name, sum(df$deg_bug), sum(df$deg_bug & df$buggy_lfc > 0), sum(df$deg_bug & df$buggy_lfc < 0),
              sum(df$deg_fix), sum(df$deg_fix & df$fixed_lfc > 0), sum(df$deg_fix & df$fixed_lfc < 0),
              sum(df$deg_bug & !df$deg_fix), sum(!df$deg_bug & df$deg_fix)))
  cat(sprintf("%s comparator agreement on sig flips: limma-voom=%d/%d | Wilcoxon AUC=%d/%d\n",
              cohort_name, voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))
  if (nrow(sig_flips_df) > 0) {
    cat(sprintf("\nTop %s sig flips:\n", cohort_name))
    print(head(sig_flips_df[, c("gene_id","gene_symbol","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced")], 15))
  }

  list(
    cohort = cohort_name,
    n_samples = ncol(dds),
    n_replaceable_samples = sum(dds$replaceable),
    cell_counts = as.list(table(meta$group)),
    n_genes_filtered = nrow(dds),
    n_genes_tested = n_genes_tested,
    n_sig05 = n_sig05,
    n_deg_buggy = sum(df$deg_bug),
    n_deg_buggy_up = sum(df$deg_bug & df$buggy_lfc > 0),
    n_deg_buggy_down = sum(df$deg_bug & df$buggy_lfc < 0),
    n_deg_fixed = sum(df$deg_fix),
    n_deg_fixed_up = sum(df$deg_fix & df$fixed_lfc > 0),
    n_deg_fixed_down = sum(df$deg_fix & df$fixed_lfc < 0),
    n_deg_only_buggy = sum(df$deg_bug & !df$deg_fix),
    n_deg_only_fixed = sum(!df$deg_bug & df$deg_fix),
    n_replaced = n_replaced,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree_sig_flips = voom_agree_n,
    wilcox_agree_sig_flips = wilcox_agree_n,
    sig_flips = sig_flips_df,
    full_df = df
  )
}

disc <- run_cohort(disc_path, "discovery")
repl <- run_cohort(repl_path, "replication")

# Consensus DEG check (paper Sec 2.2: sig in discovery [padj<0.05 & |LFC|>1] + concordant sign & nominal p<0.05 in replication)
common_ids <- intersect(disc$full_df$gene_id, repl$full_df$gene_id)
d_m <- disc$full_df[match(common_ids, disc$full_df$gene_id), ]
r_m <- repl$full_df[match(common_ids, repl$full_df$gene_id), ]

cons_bug <- d_m$deg_bug & !is.na(r_m$pvalue) & r_m$pvalue < 0.05 & (sign(d_m$buggy_lfc) == sign(r_m$buggy_lfc))
cons_fix <- d_m$deg_fix & !is.na(r_m$pvalue) & r_m$pvalue < 0.05 & (sign(d_m$fixed_lfc) == sign(r_m$fixed_lfc))

cat(sprintf("\n=== CONSENSUS DEG CHECK (Paper Table 2: 1,380 consensus DEGs) ===\n"))
cat(sprintf("Consensus DEGs: buggy=%d | fixed=%d | only_buggy=%d | only_fixed=%d\n",
            sum(cons_bug), sum(cons_fix), sum(cons_bug & !cons_fix), sum(!cons_bug & cons_fix)))

# Cross-check Table 3 top 15 DEGs by discovery padj
top15 <- head(d_m[cons_bug, ][order(d_m$padj[cons_bug]), ], 15)
top15_r <- r_m[match(top15$gene_id, r_m$gene_id), ]
top15_tbl <- data.frame(
  gene_id = top15$gene_id,
  gene_symbol = top15$gene_symbol,
  disc_buggy_lfc = round(top15$buggy_lfc, 3),
  disc_fixed_lfc = round(top15$fixed_lfc, 3),
  disc_padj = top15$padj,
  repl_buggy_lfc = round(top15_r$buggy_lfc, 3),
  repl_fixed_lfc = round(top15_r$fixed_lfc, 3),
  repl_padj = top15_r$padj,
  stringsAsFactors = FALSE
)
cat("\nTop 15 consensus DEGs (compare to Paper Table 3):\n")
print(top15_tbl)

# Overall classification across both published cohorts
total_replaced <- disc$n_replaced + repl$n_replaced
total_sig_flips <- disc$n_sig_flips + repl$n_sig_flips
max_delta_sig <- max(disc$max_abs_delta_sig, repl$max_abs_delta_sig)
total_sig_delta_ge_1 <- disc$n_sig_delta_ge_1 + repl$n_sig_delta_ge_1

classification <- if (total_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (total_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (total_sig_delta_ge_1 > 0L || max_delta_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}
cat(sprintf("\n=== PMC13510167 OVERALL CLASSIFICATION: %s ===\n", classification))

disc$full_df <- NULL
repl$full_df <- NULL
out_obj <- list(
  pmcid = "PMC13510167",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design_formula = "~ group (independent Discovery 8v8 and Replication 17v17 models)",
  discovery = disc,
  replication = repl,
  consensus_deg_check = list(
    n_consensus_buggy = sum(cons_bug),
    n_consensus_fixed = sum(cons_fix),
    n_consensus_only_buggy = sum(cons_bug & !cons_fix),
    n_consensus_only_fixed = sum(!cons_bug & cons_fix),
    published_table2_consensus = 1380L
  ),
  top15_consensus_check = top15_tbl
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nSaved JSON:", out_json, "\n")
