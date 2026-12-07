#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8595642)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8595642
# ---------------------------------------------------------------------------
# ==============================================================================
# DESeq2 Cook's-Replacement Split-Brain Audit — Standalone Replay
# PMCID:      PMC8595642
# DOI:        10.1016/j.celrep.2021.109979
# Journal:    Cell Reports (2021-11-09)
# Title:      TIAM1-RAC1 promote small-cell lung cancer cell survival through
#             antagonizing Nur77-induced BCL2 conformational change
#             (Payapilly, Guilbert et al., 2021)
# Accession:  Zenodo 10.5281/zenodo.5524543 (-> 5524544, NEscoring_czedit.Rmd +
#             AdiGazdar_NE_ass_genes.csv + AdiGazdar_non_NE_ass_genes.csv);
#             Broad CCLE CCLE_RNAseq_genes_counts_20180929.gct.gz;
#             49 SCLC cell lines verified verbatim from published mmc1.pdf Fig S1F
# Design:     ~ groups (High NE score vs Low NE score, NEscore > 0 vs <= 0),
#             n = 49 CCLE SCLC cell lines, pre-filter rowSums(cpm(counts) > 1) > 3,
#             DESeq(ATCC_DGE) + lfcShrink(ATCC_DGE, coef="groups_Low.NE.score_vs_High.NE.score",
#             type="apeglm") [verbatim NEscoring_czedit.Rmd L821-856].
#             Note: NEscoring_czedit.Rmd feeds res_shrinked to exploratory plotMA /
#             EnhancedVolcano (L857, L873), whereas published Fig S1G-J / Fig 1F
#             report Spearman/Wilcoxon tests on log2(counts+1) (verified below).
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("R %s | DESeq2 %s | apeglm %s | limma %s\n",
            R.version.string,
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8595642")
out_json <- if (length(args) >= 2) args[2] else file.path(data_dir, "replay_PMC8595642.json")

# Exact 49 SCLC cell lines read verbatim left-to-right from published mmc1.pdf Fig S1F
sclc_49 <- c(
  "NCIH1618_LUNG","NCIH1876_LUNG","NCIH510_LUNG","CORL88_LUNG","NCIH889_LUNG",
  "CORL279_LUNG","CORL24_LUNG","CORL47_LUNG","NCIH1092_LUNG","NCIH2081_LUNG",
  "NCIH1963_LUNG","NCIH146_LUNG","NCIH209_LUNG","NCIH1836_LUNG","NCIH1184_LUNG",
  "NCIH1105_LUNG","NCIH1930_LUNG","NCIH69_LUNG","NCIH1436_LUNG","DMS79_LUNG",
  "NCIH2227_LUNG","SCLC21H_LUNG","NCIH524_LUNG","NCIH1694_LUNG","NCIH82_LUNG",
  "HCC33_LUNG","NCIH2171_LUNG","NCIH446_LUNG","CORL95_LUNG","DMS153_LUNG",
  "NCIH2196_LUNG","SHP77_LUNG","NCIH2029_LUNG","DMS273_LUNG","NCIH526_LUNG",
  "CORL311_LUNG","NCIH1341_LUNG","DMS53_LUNG","DMS454_LUNG","NCIH2066_LUNG",
  "NCIH2286_LUNG","SW1271_LUNG","NCIH1339_LUNG","NCIH196_LUNG","NCIH841_LUNG",
  "DMS114_LUNG","SBC5_LUNG","NCIH1048_LUNG","NCIH211_LUNG"
)

# Read CCLE GCT raw integer counts and subset to the exact 49 SCLC cell lines
gct_path <- file.path(data_dir, "CCLE_RNAseq_genes_counts_20180929.gct.gz")
hdr <- strsplit(readLines(gzfile(gct_path), n = 3)[3], "\t")[[1]]
keep_idx <- which(hdr %in% c("Name", "Description", sclc_49))
col_classes <- rep("NULL", length(hdr))
col_classes[keep_idx] <- NA
gct <- read.delim(gzfile(gct_path), skip = 2, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE, colClasses = col_classes)
stopifnot(all(sclc_49 %in% colnames(gct)))

gene_ids <- gct$Name
gene_syms <- gct$Description
cnt_mat <- as.matrix(gct[, sclc_49])
rownames(cnt_mat) <- gene_ids
storage.mode(cnt_mat) <- "integer"

# Reproduce verbatim NEscore_ATCC from NEscoring_czedit.Rmd L35-42 & L622-644
rmd_dir <- file.path(data_dir, "angeliki-tiam-paper-main")
adi_ne <- read.csv(file.path(rmd_dir, "AdiGazdar_NE_ass_genes.csv"), stringsAsFactors = FALSE)
adi_non <- read.csv(file.path(rmd_dir, "AdiGazdar_non_NE_ass_genes.csv"), stringsAsFactors = FALSE)
adi_all <- rbind(adi_ne, adi_non)

# Match exact 50 AdiGazdar signature genes (unique symbols in CCLE Description)
sig_rows <- match(adi_all$Symbol, gene_syms)
stopifnot(!any(is.na(sig_rows)))
ne_expr <- log2(cnt_mat[sig_rows, , drop = FALSE] + 1)
cor_ne <- apply(ne_expr, 2, function(x) cor(x, adi_all$NE.class.mean.expression, use = "na.or.complete"))
cor_non <- apply(ne_expr, 2, function(x) cor(x, adi_all$Non.NE.class.mean.expression, use = "na.or.complete"))
ne_score <- (cor_ne - cor_non) / 2
groups <- factor(ifelse(ne_score > 0, "High_NE", "Low_NE"), levels = c("High_NE", "Low_NE"))

# Cross-check exact published Figure S1G / S1H / S1J statistics!
tiam1_log <- log2(cnt_mat[which(gene_syms == "TIAM1")[1], ] + 1)
myc_log <- log2(cnt_mat[which(gene_syms == "MYC")[1], ] + 1)
fig_s1g <- suppressWarnings(cor.test(ne_score, tiam1_log, method = "spearman"))
fig_s1h <- wilcox.test(tiam1_log ~ groups)
fig_s1j <- suppressWarnings(cor.test(myc_log, tiam1_log, method = "spearman"))

cat("NE group counts:\n")
print(table(groups))
cat(sprintf("Published Fig S1 parity check:\n  Fig S1G Spearman(NEscore, TIAM1): R=%.4f (pub 0.589), p=%.3g (pub <0.001)\n  Fig S1H Wilcox(TIAM1 ~ NE_group): p=%.4f (pub 0.010)\n  Fig S1J Spearman(MYC, TIAM1):     R=%.4f (pub -0.164), p=%.4f (pub 0.261)\n",
            unname(fig_s1g$estimate), fig_s1g$p.value, fig_s1h$p.value,
            unname(fig_s1j$estimate), fig_s1j$p.value))

# Verbatim NEscoring_czedit.Rmd L834-856: DESeq2 + apeglm
coldata <- data.frame(Cell_lines = sclc_49, groups = groups, row.names = sclc_49)
dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = coldata, design = ~ groups)
lib_sizes <- colSums(counts(dds))
cpm_mat <- sweep(counts(dds), 2, lib_sizes, "/") * 1e6
keep <- rowSums(cpm_mat > 1) > 3
dds <- dds[keep, ]
sym_keep <- gene_syms[keep]
names(sym_keep) <- rownames(dds)

dds <- DESeq(dds, quiet = TRUE)
coef_name <- "groups_Low_NE_vs_High_NE"
res_unsh <- results(dds, name = coef_name)
res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

rep_flag <- mcols(dds)$replace
if (is.null(rep_flag)) rep_flag <- rep(FALSE, nrow(dds))
rep_flag[is.na(rep_flag)] <- FALSE

# Independent comparators: limma-voom and Wilcoxon AUC on counts(dds, normalized=TRUE)
norm_cnt <- counts(dds, normalized = TRUE)
dm <- model.matrix(~ groups, data = coldata)
v <- voom(counts(dds), design = dm, plot = FALSE)
fit <- eBayes(lmFit(v, dm))
voom_lfc <- fit$coefficients[, "groupsLow_NE"]

idx_low <- which(groups == "Low_NE")
idx_hi  <- which(groups == "High_NE")
calc_w <- function(g) {
  x <- norm_cnt[g, idx_low]
  y <- norm_cnt[g, idx_hi]
  w <- suppressWarnings(wilcox.test(x, y)$statistic)
  auc <- as.numeric(w) / (length(x) * length(y))
  if (auc > 0.5) 1L else if (auc < 0.5) -1L else 0L
}

lb <- res_bug$log2FoldChange
lf <- res_fix$log2FoldChange
lu <- res_unsh$log2FoldChange
padj <- res_unsh$padj
delta <- abs(lb - lf)

valid <- !is.na(lb) & !is.na(lf)
flip_all <- valid & (sign(lb) != sign(lf)) & (lb != 0) & (lf != 0)
sig_m <- valid & !is.na(padj) & (padj < 0.05)
flip_sig <- flip_all & sig_m
delta_ge1_sig <- sig_m & (delta >= 1.0)
max_delta_sig <- if (any(sig_m)) max(delta[sig_m], na.rm = TRUE) else 0

vf <- 0L; vt <- 0L; wf <- 0L; wt <- 0L
top_flips <- list()
sidx <- which(flip_sig)
if (length(sidx) > 0) {
  ord <- sidx[order(delta[sidx], decreasing = TRUE)]
  for (ii in ord) {
    g <- rownames(dds)[ii]
    vs <- sign(voom_lfc[g])
    if (!is.na(vs) && vs != 0) { vt <- vt + 1L; if (vs == sign(lf[ii])) vf <- vf + 1L }
    ws <- calc_w(g)
    if (!is.na(ws) && ws != 0) { wt <- wt + 1L; if (ws == sign(lf[ii])) wf <- wf + 1L }
    top_flips[[length(top_flips) + 1]] <- list(
      gene_id = g,
      symbol = as.character(sym_keep[[g]]),
      baseMean = round(res_unsh$baseMean[ii], 2),
      padj = signif(padj[ii], 6),
      lfc_unshrunk = signif(lu[ii], 6),
      lfc_buggy = signif(lb[ii], 6),
      lfc_fixed = signif(lf[ii], 6),
      abs_delta = signif(delta[ii], 6),
      voom_lfc = signif(as.numeric(voom_lfc[g]), 6),
      wilcox_sign = ws,
      replaced = isTRUE(rep_flag[ii])
    )
  }
}

cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom=%d/%d wilcox=%d/%d\n",
            coef_name, sum(valid), sum(rep_flag), sum(flip_all), sum(flip_sig),
            sum(delta_ge1_sig), max_delta_sig, vf, vt, wf, wt))
if (length(top_flips) > 0) {
  cat("Top sig flips (padj<0.05):\n")
  for (x in head(top_flips, 12)) {
    cat(sprintf("  %s (%s): baseMean=%.1f padj=%.3g unsh=%.4g bug=%.4g fix=%.4g |d|=%.4g voom=%.4g wilcox=%d\n",
                x$gene_id, x$symbol, x$baseMean, x$padj, x$lfc_unshrunk, x$lfc_buggy, x$lfc_fixed, x$abs_delta, x$voom_lfc, x$wilcox_sign))
  }
}

out <- list(
  pmcid = "PMC8595642",
  n_samples = ncol(dds),
  group_counts = as.list(table(groups)),
  fig_s1_parity = list(
    fig_s1g_spearman_R = round(unname(fig_s1g$estimate), 4),
    fig_s1g_p = signif(fig_s1g$p.value, 6),
    fig_s1h_wilcox_p = signif(fig_s1h$p.value, 6),
    fig_s1j_myc_spearman_R = round(unname(fig_s1j$estimate), 4),
    fig_s1j_myc_p = signif(fig_s1j$p.value, 6)
  ),
  primary_ATCC_LowNE_vs_HighNE = list(
    primary_contrast = coef_name,
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = round(max_delta_sig, 4),
    voom_fixed = as.integer(vf),
    voom_total = as.integer(vt),
    wilcox_fixed = as.integer(wf),
    wilcox_total = as.integer(wt),
    top_sig_flips = head(top_flips, 15)
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, pretty = TRUE, auto_unbox = TRUE, digits = NA)
cat("Saved JSON:", out_json, "\n")
