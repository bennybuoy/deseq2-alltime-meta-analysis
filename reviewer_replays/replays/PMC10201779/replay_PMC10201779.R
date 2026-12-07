#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10201779)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10201779
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC10201779
# Title:   Transcriptomics-driven drug repositioning for autosomal dominant
#          polycystic kidney disease (ADPKD)
# Authors: Wilk et al., Molecular Medicine (2023)
# DOI:     10.1186/s10020-023-00610-3 | PMCID: PMC10201779
# Accessions: GSE134719 (P28 cystic Pkd2 KO vs WT; GitHub lasseignelab/pkd_drugrepurposing)
# Design:  ~ Genotype (11 Pdk2KO vs 12 wildtype; ref = "wildtype")
# Shrinkage: lfcShrink(..., coef = "Genotype_Pdk2KO_vs_wildtype", type = "apeglm")
# Published output: res/deseq2_outputs/deseq2_fullres_p28.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat("=== Replay PMC10201779 (GSE134719 P28 Pkd2KO vs WT) ===\n")
cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "| apeglm:", as.character(packageVersion("apeglm")),
    "| limma:", as.character(packageVersion("limma")), "\n")

repo_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10201779", "pkd_drugrepurposing")
out_json <- file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10201779", "replay_PMC10201779.json")

# 1. Load exact author counts & metadata (replicating salmon2dds in code/functions.R & deseq2_analyses.Rmd L383-407)
se_p28   <- readRDS(file.path(repo_dir, "data", "GSE134719_salmonmerged_gene_counts.rds"))
meta_p28 <- read.csv(file.path(repo_dir, "data", "GSE134719_metadata.txt"), row.names = 1, stringsAsFactors = FALSE)

cts_raw <- se_p28@assays@data@listData[["counts"]]
cts <- round(as.matrix(cts_raw))
storage.mode(cts) <- "integer"
rownames(cts) <- gsub("\\..*", "", rownames(cts))

meta_p28$Genotype <- gsub("[^[:alnum:]]", "", meta_p28$Genotype)
cts <- cts[, rownames(meta_p28), drop = FALSE]
meta_p28$Genotype <- relevel(factor(meta_p28$Genotype), ref = "wildtype")

cat("Sample counts by Genotype:\n")
print(table(meta_p28$Genotype))
cat("Genes x Samples:", nrow(cts), "x", ncol(cts), "\n")

# 2. Run DESeq2 default (Cook's replacement triggers because both cells n >= 7: 11 KO, 12 WT)
dds <- DESeqDataSetFromMatrix(countData = cts, colData = meta_p28, design = ~ Genotype)
dds <- DESeq(dds)

coef_name <- "Genotype_Pdk2KO_vs_wildtype"
stopifnot(coef_name %in% resultsNames(dds))

res_unshrunk <- results(dds, name = coef_name)

# 3. Default buggy lfcShrink (❌ uses original unreplaced counts while Wald/padj used replaceCounts)
res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm")

# 4. Fixed lfcShrink (✅ overwrites counts with Cook's-replaced counts before lfcShrink)
dds_rep <- dds
has_replace <- "replaceCounts" %in% assayNames(dds_rep)
if (has_replace) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm")

# 5. Identify Cook's-replaced genes & sign flips
replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
replaced_flag[is.na(replaced_flag)] <- FALSE

tested_mask <- !is.na(res_buggy$padj)
sig_mask    <- tested_mask & (res_buggy$padj < 0.05)

lfc_bug <- res_buggy$log2FoldChange
lfc_fix <- res_fixed$log2FoldChange
lfc_uns <- res_unshrunk$log2FoldChange
delta   <- lfc_bug - lfc_fix

flip_all <- !is.na(lfc_bug) & !is.na(lfc_fix) & (sign(lfc_bug) * sign(lfc_fix) < 0)
flip_sig <- sig_mask & flip_all
delta_ge1_sig <- sig_mask & !is.na(delta) & (abs(delta) >= 1.0)
max_abs_delta_sig <- if (any(sig_mask & !is.na(delta))) max(abs(delta[sig_mask]), na.rm = TRUE) else 0.0

cat(sprintf("n_genes_tested=%d | n_replaced=%d | n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.6f\n",
            sum(tested_mask), sum(replaced_flag), sum(flip_all), sum(flip_sig), sum(delta_ge1_sig), max_abs_delta_sig))

# 6. Orthogonal verification: limma-voom & Wilcoxon AUC on normalized counts
norm_cts <- counts(dds, normalized = TRUE)
grp_vec  <- meta_p28$Genotype
design_m <- model.matrix(~ Genotype, data = meta_p28)

keep_voom <- rowSums(cts > 0) > 0
v <- limma::voom(cts[keep_voom, , drop = FALSE], design_m, plot = FALSE)
fit <- limma::eBayes(limma::lmFit(v, design_m))
voom_lfc <- setNames(rep(NA_real_, nrow(cts)), rownames(cts))
voom_lfc[rownames(fit$coefficients)] <- fit$coefficients[, 2]

# Published table cross-check (deseq2_fullres_p28.csv)
pub_df <- read.csv(file.path(repo_dir, "res", "deseq2_outputs", "deseq2_fullres_p28.csv"), row.names = 1, stringsAsFactors = FALSE)
common_pub <- intersect(rownames(res_buggy), rownames(pub_df))
ok_pub_bug <- !is.na(res_buggy[common_pub, "log2FoldChange"]) & !is.na(pub_df[common_pub, "log2FoldChange"])
ok_pub_fix <- !is.na(res_fixed[common_pub, "log2FoldChange"]) & !is.na(pub_df[common_pub, "log2FoldChange"])
cor_pub_buggy <- cor(res_buggy[common_pub, "log2FoldChange"][ok_pub_bug], pub_df[common_pub, "log2FoldChange"][ok_pub_bug], method = "spearman")
cor_pub_fixed <- cor(res_fixed[common_pub, "log2FoldChange"][ok_pub_fix], pub_df[common_pub, "log2FoldChange"][ok_pub_fix], method = "spearman")
max_diff_pub_buggy <- max(abs(res_buggy[common_pub, "log2FoldChange"][ok_pub_bug] - pub_df[common_pub, "log2FoldChange"][ok_pub_bug]))
max_diff_pub_fixed <- max(abs(res_fixed[common_pub, "log2FoldChange"][ok_pub_fix] - pub_df[common_pub, "log2FoldChange"][ok_pub_fix]))
# Also correlation strictly on Cook's-replaced genes!
rep_pub <- intersect(rownames(dds)[replaced_flag], common_pub)
ok_rep <- !is.na(res_buggy[rep_pub, "log2FoldChange"]) & !is.na(res_fixed[rep_pub, "log2FoldChange"]) & !is.na(pub_df[rep_pub, "log2FoldChange"])
cor_rep_buggy <- cor(res_buggy[rep_pub, "log2FoldChange"][ok_rep], pub_df[rep_pub, "log2FoldChange"][ok_rep], method = "spearman")
cor_rep_fixed <- cor(res_fixed[rep_pub, "log2FoldChange"][ok_rep], pub_df[rep_pub, "log2FoldChange"][ok_rep], method = "spearman")

# Also check author's exact |LFC| > 2 & padj < 0.05 UP/DOWN gene counts & LINCS signature impact
pub_up   <- sum(!is.na(pub_df$padj) & pub_df$padj < 0.05 & pub_df$log2FoldChange > 2.0)
pub_down <- sum(!is.na(pub_df$padj) & pub_df$padj < 0.05 & pub_df$log2FoldChange < -2.0)
bug_up   <- sum(sig_mask & lfc_bug > 2.0, na.rm = TRUE)
bug_down <- sum(sig_mask & lfc_bug < -2.0, na.rm = TRUE)
fix_up   <- sum(sig_mask & lfc_fix > 2.0, na.rm = TRUE)
fix_down <- sum(sig_mask & lfc_fix < -2.0, na.rm = TRUE)

# Check annotated published table for gene symbols
ann_file <- file.path(repo_dir, "res", "deseq2_outputs", "deseq2_p28_fullannotatedres.csv")
sym_map <- setNames(character(0), character(0))
if (file.exists(ann_file)) {
  ann_df <- read.csv(ann_file, stringsAsFactors = FALSE)
  if (all(c("ensembl_gene_id", "X") %in% colnames(ann_df))) {
    sym_map <- setNames(ann_df$X, ann_df$ensembl_gene_id)
  }
}

# Build top_sig_flips & compute Wilcoxon AUC + voom agreement on sig flips
sig_flip_idx <- which(flip_sig)
voom_fixed_n <- 0L; voom_total_n <- 0L
wilcox_fixed_n <- 0L; wilcox_total_n <- 0L
top_flips <- list()

if (length(sig_flip_idx) > 0) {
  ord <- sig_flip_idx[order(abs(delta[sig_flip_idx]), decreasing = TRUE)]
  ko_idx <- which(grp_vec == "Pdk2KO")
  wt_idx <- which(grp_vec == "wildtype")
  for (i in seq_along(ord)) {
    g_idx <- ord[i]
    gid <- rownames(dds)[g_idx]
    x_ko <- as.numeric(norm_cts[g_idx, ko_idx])
    x_wt <- as.numeric(norm_cts[g_idx, wt_idx])
    wt_res <- suppressWarnings(wilcox.test(x_ko, x_wt))
    auc <- as.numeric(wt_res$statistic) / (length(x_ko) * length(x_wt))
    w_sign <- if (auc > 0.5) 1 else if (auc < 0.5) -1 else 0
    v_val  <- unname(voom_lfc[gid])
    v_sign <- if (!is.na(v_val) && v_val != 0) sign(v_val) else 0
    fix_sign <- sign(lfc_fix[g_idx])
    if (v_sign != 0) {
      voom_total_n <- voom_total_n + 1L
      if (v_sign == fix_sign) voom_fixed_n <- voom_fixed_n + 1L
    }
    if (w_sign != 0) {
      wilcox_total_n <- wilcox_total_n + 1L
      if (w_sign == fix_sign) wilcox_fixed_n <- wilcox_fixed_n + 1L
    }
    if (i <= 20) {
      pub_lfc_val <- if (gid %in% rownames(pub_df)) pub_df[gid, "log2FoldChange"] else NA_real_
      sym <- if (gid %in% names(sym_map)) unname(sym_map[gid]) else NA_character_
      top_flips[[length(top_flips) + 1]] <- list(
        gene = gid,
        symbol = sym,
        lfc_buggy = lfc_bug[g_idx],
        lfc_fixed = lfc_fix[g_idx],
        lfc_unshrunk = lfc_uns[g_idx],
        lfc_published = pub_lfc_val,
        delta = delta[g_idx],
        abs_delta = abs(delta[g_idx]),
        padj = res_buggy$padj[g_idx],
        baseMean = res_buggy$baseMean[g_idx],
        voom_lfc = v_val,
        wilcox_auc = auc,
        pub_matches_buggy = if (!is.na(pub_lfc_val)) abs(pub_lfc_val - lfc_bug[g_idx]) < 1e-3 else NA
      )
    }
  }
}

# Also check if any sig_flip genes appear in author's published UP/DOWN signature files!
sig_up_pub <- read.csv(file.path(repo_dir, "res", "deseq2_outputs", "deseq2_upgenes_res_p28.csv"), row.names = 1, stringsAsFactors = FALSE)
sig_dn_pub <- read.csv(file.path(repo_dir, "res", "deseq2_outputs", "deseq2_downgenes_res_p28.csv"), row.names = 1, stringsAsFactors = FALSE)
flipped_ids <- rownames(dds)[sig_flip_idx]
flipped_in_pub_up <- intersect(flipped_ids, sig_up_pub[[1]])
flipped_in_pub_dn <- intersect(flipped_ids, sig_dn_pub[[1]])

cat(sprintf("voom_fixed=%d/%d | wilcox_fixed=%d/%d\n", voom_fixed_n, voom_total_n, wilcox_fixed_n, wilcox_total_n))
cat(sprintf("Published match: spearman(buggy)=%.8f (max_diff=%.6g) vs spearman(fixed)=%.8f (max_diff=%.6g)\n",
            cor_pub_buggy, max_diff_pub_buggy, cor_pub_fixed, max_diff_pub_fixed))
cat(sprintf("Published |LFC|>2 & padj<0.05 counts: pub=%d UP/%d DN | buggy=%d UP/%d DN | fixed=%d UP/%d DN\n",
            pub_up, pub_down, bug_up, bug_down, fix_up, fix_down))
cat("Flipped genes in published UP(>2):", paste(flipped_in_pub_up, collapse = ", "), "\n")
cat("Flipped genes in published DN(<-2):", paste(flipped_in_pub_dn, collapse = ", "), "\n")

if (length(top_flips) > 0) {
  cat("\nTop significant sign-flipped genes (❌ buggy -> ✅ fixed):\n")
  for (f in top_flips[seq_len(min(10, length(top_flips)))]) {
    cat(sprintf("  %s (%s): buggy=%.4f -> fixed=%.4f (pub=%.4f, uns=%.4f, padj=%.3e, voom=%.4f, AUC=%.3f)\n",
                f$gene, ifelse(is.na(f$symbol), "-", f$symbol),
                f$lfc_buggy, f$lfc_fixed, f$lfc_published, f$lfc_unshrunk,
                f$padj, f$voom_lfc, f$wilcox_auc))
  }
}

out <- list(
  pmcid = "PMC10201779",
  primary_contrast = "Pdk2KO_vs_wildtype_p28_GSE134719",
  design = "~ Genotype",
  shrinkage_type = "apeglm",
  sample_sizes = list(Pdk2KO = 11L, wildtype = 12L),
  n_genes_tested = as.integer(sum(tested_mask)),
  n_replaced = as.integer(sum(replaced_flag)),
  n_total_flips = as.integer(sum(flip_all)),
  n_sig_flips = as.integer(sum(flip_sig)),
  n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
  max_abs_delta_sig = max_abs_delta_sig,
  voom_fixed = voom_fixed_n,
  voom_total = voom_total_n,
  wilcox_fixed = wilcox_fixed_n,
  wilcox_total = wilcox_total_n,
  published_match = list(
    file = "res/deseq2_outputs/deseq2_fullres_p28.csv",
    spearman_buggy = cor_pub_buggy,
    spearman_fixed = cor_pub_fixed,
    spearman_replaced_buggy = cor_rep_buggy,
    spearman_replaced_fixed = cor_rep_fixed,
    max_abs_diff_buggy = max_diff_pub_buggy,
    max_abs_diff_fixed = max_diff_pub_fixed,
    pub_up_gt2 = pub_up,
    pub_dn_lt2 = pub_down,
    buggy_up_gt2 = bug_up,
    buggy_dn_lt2 = bug_down,
    fixed_up_gt2 = fix_up,
    fixed_dn_lt2 = fix_down,
    flipped_in_pub_up_gt2 = flipped_in_pub_up,
    flipped_in_pub_dn_lt2 = flipped_in_pub_dn
  ),
  top_sig_flips = top_flips
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
