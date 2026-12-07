#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10694665)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10694665
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink(type="apeglm") Cook's-Replacement Replay Script
# Paper:   PMC10694665 (Cell Reports Medicine, 2023-11-08)
# DOI:     10.1016/j.xcrm.2023.101278
# Title:   Cholesterol 24-hydroxylase at the choroid plexus contributes to brain
#          immune homeostasis
# Data:    GEO GSE200318 (4 HOMER raw exon UMI count tables, 24 samples -> 19 QC)
# Code:    Exact author Zenodo script 10.5281/zenodo.8251509
#          (morkenigs-Choroid-plexus-RNA-seq-efd14eb/CPE_cultures_24OH_analysis.R)
# Design:  ~ Condition (ref = "DMSO"), 12 24-OH vs 7 DMSO (N = 19, 19/19 >= 7)
# Filter:  rowSums(counts(dds)) >= 10; excluded 5 contaminated DMSO samples
#          c("AB525", "AB422", "AB241", "AB242", "AB243") verbatim from Zenodo
# Shrink:  lfcShrink(dds, coef = "Condition_24_OH_vs_DMSO", type = "apeglm")
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(edgeR)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10694665")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC10694665_out.json")

# 1. Load the 4 HOMER exon raw UMI count matrices verbatim per author Zenodo script
load_homer <- function(path) {
  df <- read.delim(gzfile(path), header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
  syms <- vapply(strsplit(as.character(df[["Annotation/Divergence"]]), "\\|"), function(x) x[1], character(1))
  cnt <- as.matrix(df[, 9:ncol(df), drop = FALSE])
  storage.mode(cnt) <- "integer"
  rownames(cnt) <- syms
  # Extract AB### sample IDs from headers like "AB525_SB151.M (973199.0 total)"
  colnames(cnt) <- sub("^(AB[0-9]+)_.*$", "\\1", colnames(cnt))
  cnt
}

m1 <- load_homer(file.path(data_dir, "GSE200318_20210201_exons_raw_24OH.txt.gz"))
m2 <- load_homer(file.path(data_dir, "GSE200318_20200903_exons_raw.txt.gz"))
m3 <- load_homer(file.path(data_dir, "GSE200318_20201012_exons_raw.txt.gz"))
m4 <- load_homer(file.path(data_dir, "GSE200318_20200615A_exons_raw.txt.gz"))

common_genes <- Reduce(intersect, list(rownames(m1), rownames(m2), rownames(m3), rownames(m4)))
count_mat <- cbind(m1[common_genes, , drop = FALSE],
                   m2[common_genes, , drop = FALSE],
                   m3[common_genes, , drop = FALSE],
                   m4[common_genes, , drop = FALSE])

# 2. Parse sample metadata from GSE200318 series matrix
sm_lines <- readLines(gzfile(file.path(data_dir, "GSE200318_sm.txt.gz")))
parse_sm <- function(prefix) {
  line <- sm_lines[grep(paste0("^", prefix, "\t"), sm_lines)[1]]
  vals <- strsplit(line, "\t")[[1]][-1]
  gsub('^"|"$', "", vals)
}
titles <- parse_sm("!Sample_title")
gsms <- parse_sm("!Sample_geo_accession")
treat_line <- sm_lines[grep('^!Sample_characteristics_ch1\t"treatment:', sm_lines)[1]]
treats <- gsub('^"treatment: |"$', "", strsplit(treat_line, "\t")[[1]][-1])
exp_line <- sm_lines[grep('^!Sample_characteristics_ch1\t"experiment:', sm_lines)[1]]
exps <- gsub('^"experiment: |"$', "", strsplit(exp_line, "\t")[[1]][-1])
ab_ids <- sub("^.*\\[(AB[0-9]+)\\]$", "\\1", titles)

meta <- data.frame(
  AB = ab_ids,
  GSM = gsms,
  Condition = treats,
  experiment = exps,
  stringsAsFactors = FALSE
)
rownames(meta) <- meta$AB

# Reorder to match count_mat
meta <- meta[colnames(count_mat), , drop = FALSE]
stopifnot(!any(is.na(meta$Condition)))

# 3. Exclude the 5 contaminated DMSO samples verbatim per CPE_cultures_24OH_analysis.R line 165
excluded_samples <- c("AB525", "AB422", "AB241", "AB242", "AB243")
keep_samp <- !(colnames(count_mat) %in% excluded_samples)
new_counts <- count_mat[, keep_samp, drop = FALSE]
new_meta <- meta[keep_samp, , drop = FALSE]
new_meta$Condition <- relevel(factor(new_meta$Condition), ref = "DMSO")

cat(sprintf("PMC10694665 loaded: %d genes x %d QC samples (%s)\n",
            nrow(new_counts), ncol(new_counts),
            paste(names(table(new_meta$Condition)), as.integer(table(new_meta$Condition)), sep = "=", collapse = ", ")))

# 4. Fit DESeq2 (exact author code: rowSums >= 10, design = ~ Condition, parametric default)
dds <- DESeqDataSetFromMatrix(countData = new_counts, colData = new_meta, design = ~ Condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

coef_name <- resultsNames(dds)[2]
res_unshrunk <- results(dds, name = coef_name)
res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

# 5. Audit & comparator validation (limma-voom + Wilcoxon AUC)
replaced_flag <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
n_replaced <- sum(replaced_flag)

lfc_bug <- res_bug$log2FoldChange
lfc_fix <- res_fix$log2FoldChange
lfc_unsh <- res_unshrunk$log2FoldChange
padj_v <- res_unshrunk$padj
bmean_v <- res_unshrunk$baseMean
genes <- rownames(dds)

valid <- !is.na(lfc_bug) & !is.na(lfc_fix)
sig05 <- !is.na(padj_v) & padj_v < 0.05
is_flip <- valid & (lfc_bug * lfc_fix < 0)
sig_flip_idx <- which(is_flip & sig05)
delta <- abs(lfc_fix - lfc_bug)

# limma-voom comparator (same counts & design)
design_mat <- model.matrix(~ Condition, data = new_meta)
dge <- DGEList(counts = counts(dds))
dge <- calcNormFactors(dge)
v <- voom(dge, design_mat, plot = FALSE)
fit <- eBayes(lmFit(v, design_mat))
voom_lfc <- fit$coefficients[, 2]

# Wilcoxon AUC comparator on DESeq2 normalized counts
norm_cnt <- counts(dds, normalized = TRUE)
idx_treat <- which(new_meta$Condition == "24-OH")
idx_ref <- which(new_meta$Condition == "DMSO")
calc_auc <- function(g) {
  x <- norm_cnt[g, idx_treat]
  y <- norm_cnt[g, idx_ref]
  r <- rank(c(x, y))
  u <- sum(r[seq_along(x)]) - length(x) * (length(x) + 1) / 2
  u / (length(x) * length(y))
}

top_flips <- list()
voom_fixed <- 0L
voom_total <- 0L
wilcox_fixed <- 0L
wilcox_total <- 0L

if (length(sig_flip_idx) > 0) {
  ord <- sig_flip_idx[order(delta[sig_flip_idx], decreasing = TRUE)]
  for (i in ord) {
    g <- genes[i]
    vl <- unname(voom_lfc[g])
    auc <- calc_auc(g)
    ag_voom <- !is.na(vl) && (sign(vl) == sign(lfc_fix[i]))
    ag_wilcox <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[i]))
    voom_total <- voom_total + 1L
    if (ag_voom) voom_fixed <- voom_fixed + 1L
    if (auc != 0.5) {
      wilcox_total <- wilcox_total + 1L
      if (ag_wilcox) wilcox_fixed <- wilcox_fixed + 1L
    }
    if (length(top_flips) < 25) {
      top_flips[[length(top_flips) + 1]] <- list(
        gene = g,
        baseMean = round(bmean_v[i], 2),
        padj = signif(padj_v[i], 4),
        lfc_unshrunk = round(lfc_unsh[i], 4),
        lfc_buggy = round(lfc_bug[i], 4),
        lfc_fixed = round(lfc_fix[i], 4),
        delta_lfc = round(delta[i], 4),
        voom_lfc = round(vl, 4),
        wilcox_auc = round(auc, 4),
        agrees_voom = ag_voom,
        agrees_wilcox = ag_wilcox,
        replaced = isTRUE(replaced_flag[i])
      )
    }
  }
}

# Published cross-check: XML reports 3,515 DEGs (padj < 0.05: 2,009 down, 1,506 up)
n_deg_unsh_all <- sum(sig05)
n_deg_unsh_up <- sum(sig05 & lfc_unsh > 0, na.rm = TRUE)
n_deg_unsh_dn <- sum(sig05 & lfc_unsh < 0, na.rm = TRUE)
n_deg_bug_up <- sum(sig05 & lfc_bug > 0, na.rm = TRUE)
n_deg_bug_dn <- sum(sig05 & lfc_bug < 0, na.rm = TRUE)
n_deg_fix_up <- sum(sig05 & lfc_fix > 0, na.rm = TRUE)
n_deg_fix_dn <- sum(sig05 & lfc_fix < 0, na.rm = TRUE)

# Check cholesterol/typeI/vesicular/igf panel genes plotted in Fig 3 from author script
panel_genes <- c("Abca1","Abcg1","Acat2","Apoe","Cyp51","Dhcr24","Dhcr7","Fdft1","Fdps",
                 "Hmgcr","Hmgcs1","Hsd17b7","Ldlr","Lss","Msmo1","Mvd","Nsdhl","Sc5d","Scarb1","Sqle",
                 "Stard4","Stard5","Ap1s2","Cav3","Clasp2","Cltb","Dync1i1","Flot1","Itsn1","Myo1f",
                 "Ifih1","Ifit1","Ifit2","Ifit3","Ifitm2","Ifitm3","Ifnar1","Ifnar2","Ikbke","Irf1",
                 "Irf7","Irf9","Stat1","Stat2","B2m","Igf1","Igf1r","Igfals","Igfbp3","Igfbp4","Igfbp6","Igfbp7")
panel_hits <- intersect(panel_genes, genes[replaced_flag])

out <- list(
  pmcid = "PMC10694665",
  doi = "10.1016/j.xcrm.2023.101278",
  accession = "GSE200318",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  design = "~ Condition",
  coef = coef_name,
  n_samples = ncol(dds),
  group_sizes = as.list(as.integer(table(new_meta$Condition))),
  group_names = names(table(new_meta$Condition)),
  n_genes_input = nrow(new_counts),
  n_genes_filtered = nrow(dds),
  n_genes_tested = sum(valid),
  n_replaced = n_replaced,
  n_total_flips = sum(is_flip),
  n_sig_flips = length(sig_flip_idx),
  n_sig_delta_ge_1 = sum(sig05 & valid & delta >= 1.0),
  max_abs_delta_sig = round(max(c(0, delta[sig05 & valid])), 4),
  max_abs_delta_all = round(max(c(0, delta[valid])), 4),
  voom_fixed = voom_fixed,
  voom_total = voom_total,
  wilcox_fixed = wilcox_fixed,
  wilcox_total = wilcox_total,
  published_crosscheck = list(
    published_deg_total = 3515L,
    published_deg_down = 2009L,
    published_deg_up = 1506L,
    replay_deg_total_padj05 = n_deg_unsh_all,
    replay_deg_unsh_down = n_deg_unsh_dn,
    replay_deg_unsh_up = n_deg_unsh_up,
    replay_deg_buggy_apeglm_down = n_deg_bug_dn,
    replay_deg_buggy_apeglm_up = n_deg_bug_up,
    replay_deg_fixed_apeglm_down = n_deg_fix_dn,
    replay_deg_fixed_apeglm_up = n_deg_fix_up,
    fig3_panel_replaced_genes = panel_hits
  ),
  top_sig_flips = top_flips
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat(sprintf("PMC10694665 DONE: tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d | DEGs=%d (down=%d up=%d vs pub 3515: 2009/1506)\n",
            out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
            out$n_sig_delta_ge_1, out$max_abs_delta_sig, voom_fixed, voom_total,
            wilcox_fixed, wilcox_total, n_deg_unsh_all, n_deg_bug_dn, n_deg_bug_up))
