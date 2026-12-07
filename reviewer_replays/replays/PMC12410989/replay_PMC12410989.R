#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12410989)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12410989
# ---------------------------------------------------------------------------
# Standalone replay for PMC12410989 (Molecular Biology and Evolution, 2025; DOI: 10.1093/molbev/msaf189)
# Paper: "A General Principle of Neuronal Evolution Reveals a Human-Accelerated Neuron Type Potentially Underlying the High Prevalence of Autism in Humans"
# Authors: Starr & Fraser (2025); GitHub: https://github.com/astarr97/Cell_Type_Evolution
# Primary Data: Allen Institute Great Ape MTG 10Xv3 snRNA-seq (Jorstad et al. 2023 Science), NeMO:
#   https://data.nemoarchive.org/publication_release/Great_Ape_MTG_Analysis/
#   (human_mat.RDS, human_meta.RDS, chimp_mat.RDS, chimp_meta.RDS)
# Exact Author Pipeline (Pseudobulk_FilterOrthos/Allen_MTG/Pseudobulk/pseudobulk.py &
#   Differential_Expression/Allen_MTG/Differential_Expression_For_Allen_MTG.R):
#   1. Filter nuclei to tech == "10Xv3" -> Human n = 5 donors (4 in Astro/Sncg/VLMC), Chimp n = 7 donors (all 24 subclasses).
#   2. Sum raw integer UMI counts per (donor, subclass).
#   3. Intersect gene symbols present in both Human and Chimp (30,640 shared symbols; sorted alphabetically).
#   4. Per subclass, run:
#        dds <- DESeqDataSetFromMatrix(valMat, coldata, ~ cond)
#        dds <- DESeq(dds, test = "LRT", betaPrior = FALSE, full = ~ cond, reduced = ~ 1)
#        res <- results(dds)
#        resLFC <- lfcShrink(dds, coef = "cond_human_vs_chimp", res = res, type = "apeglm")
#        resLFC$padj_Mine <- p.adjust(resLFC$pvalue, method = "BH")
#   Because Chimp has n = 7 donors (>= minReplicatesForReplace = 7), DESeq2 replaces Cook's outliers
#   in Chimp donors (assay "replaceCounts") for LRT p-values & MLEs, whereas default lfcShrink(type="apeglm")
#   reads unreplaced counts(dds) -> Cook's-replacement split-brain bug!

suppressPackageStartupMessages({
  library(Matrix)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()
data_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12410989")
nemo_dir  <- file.path(data_dir, "nemo_mtg")
pb_h_file <- file.path(data_dir, "pb_human_10xv3.rds")
pb_c_file <- file.path(data_dir, "pb_chimp_10xv3.rds")
out_json  <- file.path(data_dir, "replay_result.json")

build_pb_if_needed <- function(sp, out_file) {
  if (file.exists(out_file)) return(readRDS(out_file))
  cat(sprintf("Building 10Xv3 subclass pseudobulk for %s from NeMO RDS...\n", sp))
  meta <- readRDS(file.path(nemo_dir, paste0(sp, "_meta.RDS")))
  mat  <- readRDS(file.path(nemo_dir, paste0(sp, "_mat.RDS")))
  meta <- meta[meta$tech == "10Xv3", , drop = FALSE]
  common_cells <- intersect(as.character(meta$sample_id), colnames(mat))
  meta <- meta[match(common_cells, meta$sample_id), , drop = FALSE]
  mat  <- mat[, common_cells, drop = FALSE]
  grp  <- factor(paste(meta$subclass, meta$donor, sep = "||"))
  ind  <- sparseMatrix(i = seq_len(ncol(mat)), j = as.integer(grp), x = 1,
                       dims = c(ncol(mat), nlevels(grp)),
                       dimnames = list(colnames(mat), levels(grp)))
  pb <- as.matrix(mat %*% ind)
  storage.mode(pb) <- "integer"
  parts <- strsplit(colnames(pb), "\\|\\|")
  info <- data.frame(
    col = colnames(pb),
    species = sp,
    subclass = sapply(parts, `[`, 1),
    donor = sapply(parts, `[`, 2),
    n_cells = as.integer(tabulate(as.integer(grp))),
    stringsAsFactors = FALSE
  )
  res_obj <- list(pb = pb, info = info)
  saveRDS(res_obj, out_file)
  rm(mat, ind); gc()
  res_obj
}

h_pb <- build_pb_if_needed("human", pb_h_file)
c_pb <- build_pb_if_needed("chimp", pb_c_file)

common_genes <- sort(intersect(rownames(h_pb$pb), rownames(c_pb$pb)))
subclasses   <- sort(intersect(unique(h_pb$info$subclass), unique(c_pb$info$subclass)))

# Load author's 5-way 1:1 orthologs for sensitivity annotation
ortho_path <- file.path(data_dir, "Cell_Type_Evolution/Pseudobulk_FilterOrthos/Allen_MTG/Orthologs_AllenSestan_HumChpGorRheMarm.txt")
ortho_121_genes <- character(0)
if (file.exists(ortho_path)) {
  ot <- read.delim(ortho_path, stringsAsFactors = FALSE, check.names = FALSE)
  ok <- !is.na(ot[["Gene name"]]) & ot[["Gene name"]] != "" & !grepl("MT-", ot[["Gene name"]], fixed = TRUE) &
        ot[["Chimpanzee homology type"]] == "ortholog_one2one" &
        ot[["Gorilla homology type"]] == "ortholog_one2one" &
        ot[["Macaque homology type"]] == "ortholog_one2one" &
        ot[["White-tufted-ear marmoset homology type"]] == "ortholog_one2one"
  ortho_121_genes <- sort(unique(ot[["Gene name"]][ok]))
}
cat(sprintf("PMC12410989 Allen MTG 10Xv3 loaded: %d shared genes (%d 5-way 1:1 orthologs), %d subclasses\n",
            length(common_genes), sum(common_genes %in% ortho_121_genes), length(subclasses)))

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_subclass <- function(sc, genes_use) {
  h_cols <- h_pb$info$col[h_pb$info$subclass == sc]
  c_cols <- c_pb$info$col[c_pb$info$subclass == sc]
  mat <- cbind(h_pb$pb[genes_use, h_cols, drop = FALSE],
               c_pb$pb[genes_use, c_cols, drop = FALSE])
  storage.mode(mat) <- "integer"

  coldata <- data.frame(
    cond = factor(c(rep("human", length(h_cols)), rep("chimp", length(c_cols))),
                  levels = c("chimp", "human")),
    row.names = colnames(mat)
  )

  # Exact author call from Differential_Expression_For_Allen_MTG.R lines 141-157
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ cond)
  dds <- DESeq(dds, test = "LRT", betaPrior = FALSE, full = ~ cond, reduced = ~ 1, quiet = TRUE)
  res <- results(dds)
  coef_idx <- grep("cond_human_vs_chimp", resultsNames(dds))
  stopifnot(length(coef_idx) == 1L)

  # Buggy default lfcShrink (unreplaced counts) vs Fixed lfcShrink (replaced counts)
  res_bug <- suppressWarnings(lfcShrink(dds, coef = coef_idx, res = res, type = "apeglm", quiet = TRUE))
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_idx, res = res, type = "apeglm", quiet = TRUE))
  stopifnot(identical(res_bug$padj, res_fix$padj))

  # Author's secondary BH adjustment without independent filtering
  padj_mine <- p.adjust(res$pvalue, method = "BH")

  # Independent comparators: limma-voom and Wilcoxon AUC on DESeq2 normalized counts
  nz <- rowSums(mat) > 0L
  mm <- model.matrix(~ cond, data = coldata)
  dge <- calcNormFactors(DGEList(counts = mat[nz, , drop = FALSE]))
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_tt <- topTable(fit, coef = "condhuman", number = Inf, sort.by = "none")

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(coldata$cond == "human")
  idx_neg <- which(coldata$cond == "chimp")

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  voom_lfc <- rep(NA_real_, nrow(dds))
  names(voom_lfc) <- rownames(dds)
  voom_lfc[rownames(voom_tt)] <- voom_tt$logFC
  voom_padj <- rep(NA_real_, nrow(dds))
  names(voom_padj) <- rownames(dds)
  voom_padj[rownames(voom_tt)] <- voom_tt$adj.P.Val

  df <- data.frame(
    subclass    = sc,
    gene        = rownames(dds),
    in_5way_121 = rownames(dds) %in% ortho_121_genes,
    baseMean    = res$baseMean,
    mle_lfc     = res$log2FoldChange,
    buggy_lfc   = res_bug$log2FoldChange,
    fixed_lfc   = res_fix$log2FoldChange,
    pvalue      = res$pvalue,
    padj        = res$padj,
    padj_mine   = padj_mine,
    is_replaced = is_rep,
    voom_lfc    = unname(voom_lfc),
    voom_padj   = unname(voom_padj),
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & df$padj < 0.05
  df$sig_mine  <- !is.na(df$padj_mine) & df$padj_mine < 0.05 & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$sig_mine_flip <- df$sig_mine & (df$buggy_lfc * df$fixed_lfc < 0)

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos, idx_neg))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
    sub_df
  }

  flips_df <- df[df$sig_flip | df$sig_mine_flip, , drop = FALSE]
  flips_df <- flips_df[order(-flips_df$abs_delta), , drop = FALSE]
  flips_df <- add_details(flips_df)

  sig_flips_only <- flips_df[flips_df$sig_flip, , drop = FALSE]

  cat(sprintf("  %-14s (H=%d, C=%d) | tested=%5d | rep=%3d | tot_flip=%2d | sig05_flip=%2d | mine_flip=%2d | sig_d>=1=%2d | max_d_sig=%.3f | voom=%d/%d | wilcox=%d/%d\n",
      sc, length(h_cols), length(c_cols),
      sum(df$tested), sum(df$is_replaced), sum(df$sign_flip),
      sum(df$sig_flip), sum(df$sig_mine_flip),
      sum(df$sig05 & df$abs_delta >= 1.0),
      if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
      if (nrow(sig_flips_only) > 0) sum(sig_flips_only$voom_agrees_fixed, na.rm = TRUE) else 0L,
      nrow(sig_flips_only),
      if (nrow(sig_flips_only) > 0) sum(sig_flips_only$wilcox_agrees_fixed, na.rm = TRUE) else 0L,
      nrow(sig_flips_only)))

  list(
    summary = list(
      subclass = sc,
      n_human = length(h_cols),
      n_chimp = length(c_cols),
      n_replaceable_samples = as.integer(sum(dds$replaceable)),
      n_genes_input = nrow(dds),
      n_genes_tested = as.integer(sum(df$tested)),
      n_sig05 = as.integer(sum(df$sig05)),
      n_sig_mine05 = as.integer(sum(df$sig_mine)),
      n_replaced = as.integer(sum(df$is_replaced)),
      n_total_flips = as.integer(sum(df$sign_flip)),
      n_sig_flips = as.integer(sum(df$sig_flip)),
      n_sig_mine_flips = as.integer(sum(df$sig_mine_flip)),
      n_sig_delta_ge_1 = as.integer(sum(df$sig05 & df$abs_delta >= 1.0)),
      max_abs_delta_sig = if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0,
      max_abs_delta_all = if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0,
      voom_agrees_fixed_sig_flips = if (nrow(sig_flips_only) > 0) as.integer(sum(sig_flips_only$voom_agrees_fixed, na.rm = TRUE)) else 0L,
      wilcox_agrees_fixed_sig_flips = if (nrow(sig_flips_only) > 0) as.integer(sum(sig_flips_only$wilcox_agrees_fixed, na.rm = TRUE)) else 0L
    ),
    sig_flips = sig_flips_only
  )
}

cat("\nRunning exact Allen MTG Human vs Chimp DESeq2(LRT) + apeglm across all 24 subclasses:\n")
res_list <- lapply(subclasses, function(sc) run_subclass(sc, common_genes))
names(res_list) <- subclasses

# Sensitivity check on flagship L2/3 IT restricted to 5-way 1:1 orthologs
cat("\nRunning sensitivity check on L2/3 IT restricted to 5-way 1:1 orthologs:\n")
ortho_common <- intersect(common_genes, ortho_121_genes)
l23_ortho <- run_subclass("L2/3 IT", ortho_common)

all_sig_flips <- do.call(rbind, lapply(res_list, function(x) x$sig_flips))
if (!is.null(all_sig_flips) && nrow(all_sig_flips) > 0) {
  rownames(all_sig_flips) <- NULL
  all_sig_flips <- all_sig_flips[order(-all_sig_flips$abs_delta), ]
}

sub_summaries <- lapply(res_list, function(x) x$summary)
tot_sig_flips <- sum(sapply(sub_summaries, function(s) s$n_sig_flips))
tot_replaced  <- sum(sapply(sub_summaries, function(s) s$n_replaced))
tot_flips     <- sum(sapply(sub_summaries, function(s) s$n_total_flips))
tot_d1        <- sum(sapply(sub_summaries, function(s) s$n_sig_delta_ge_1))
subclasses_with_sig_flip <- sum(sapply(sub_summaries, function(s) s$n_sig_flips > 0L))
max_d_sig_any <- max(sapply(sub_summaries, function(s) s$max_abs_delta_sig))
voom_tot      <- sum(sapply(sub_summaries, function(s) s$voom_agrees_fixed_sig_flips))
wilcox_tot    <- sum(sapply(sub_summaries, function(s) s$wilcox_agrees_fixed_sig_flips))

classification <- if (tot_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (tot_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (tot_d1 > 0L || max_d_sig_any >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

l23_sum <- res_list[["L2/3 IT"]]$summary

out_obj <- list(
  pmcid = "PMC12410989",
  classification = classification,
  dataset = "Allen Institute Great Ape MTG 10Xv3 snRNA-seq (Human vs Chimp subclass pseudobulk)",
  design = "~ cond (Human vs Chimp, DESeq LRT full=~cond reduced=~1, default minReplicatesForReplace=7)",
  shrinkage_type = "apeglm",
  n_subclasses_tested = length(subclasses),
  subclasses_with_sig_flip = as.integer(subclasses_with_sig_flip),
  aggregate_across_24_subclasses = list(
    total_replaced_gene_subclass_pairs = as.integer(tot_replaced),
    total_flips_all = as.integer(tot_flips),
    total_sig_flips_padj_005 = as.integer(tot_sig_flips),
    unique_genes_with_sig_flip = if (!is.null(all_sig_flips) && nrow(all_sig_flips) > 0) length(unique(all_sig_flips$gene)) else 0L,
    total_sig_delta_ge_1 = as.integer(tot_d1),
    max_abs_delta_sig = max_d_sig_any,
    voom_agrees_fixed = as.integer(voom_tot),
    wilcox_agrees_fixed = as.integer(wilcox_tot)
  ),
  flagship_L2_3_IT = l23_sum,
  flagship_L2_3_IT_sig_flips = res_list[["L2/3 IT"]]$sig_flips,
  flagship_L2_3_IT_5way_121_orthologs_sensitivity = l23_ortho$summary,
  flagship_L2_3_IT_5way_121_orthologs_sig_flips = l23_ortho$sig_flips,
  per_subclass_summary = sub_summaries,
  all_sig_flips_table = all_sig_flips,
  runtime_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

cat(sprintf("\n=== PMC12410989 SUMMARY (%.1fs) ===\n", out_obj$runtime_sec))
cat(sprintf("Classification: %s\n", classification))
cat(sprintf("Flagship L2/3 IT (H=5 vs C=7): tested=%d, replaced=%d, total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.3f, voom=%d/%d, wilcox=%d/%d\n",
    l23_sum$n_genes_tested, l23_sum$n_replaced, l23_sum$n_total_flips, l23_sum$n_sig_flips,
    l23_sum$n_sig_delta_ge_1, l23_sum$max_abs_delta_sig,
    l23_sum$voom_agrees_fixed_sig_flips, l23_sum$n_sig_flips,
    l23_sum$wilcox_agrees_fixed_sig_flips, l23_sum$n_sig_flips))
cat(sprintf("Across all 24 subclasses: subclasses_with_sig_flip=%d/24, total_sig_flips=%d (%d unique genes), total_replaced=%d, total_sig_d>=1=%d, max_d_sig=%.3f, voom=%d/%d, wilcox=%d/%d\n",
    subclasses_with_sig_flip, tot_sig_flips, out_obj$aggregate_across_24_subclasses$unique_genes_with_sig_flip,
    tot_replaced, tot_d1, max_d_sig_any, voom_tot, tot_sig_flips, wilcox_tot, tot_sig_flips))

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_json, "\n")
