#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8834493)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8834493
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-Replacement Split-Brain Replay: PMC8834493
# ==============================================================================
# Paper:      "Pilot Study on Poultry Meat from Antibiotic Free and Conventional
#             Farms: Can Metagenomics Detect Any Difference?"
#             (De Cesare et al., Foods 2022)
# PMCID:      PMC8834493
# DOI:        10.3390/foods11030249
# Data:       - MG-RAST public project mgp89213 (59 shotgun metagenomes;
#               precomputed genus abundances via /metagenome/<id>?verbosity=stats:
#               Caeca 29/29 complete [14 Conventional, 15 Antibiotic-free];
#               Carcass 28/30 [13 Conventional, 15 Antibiotic-free; 1290 & 1294
#               return HTTP 500 on MG-RAST stats endpoint])
#             - MG-RAST m5nr Bacterial genus taxonomy (domain == "Bacteria")
#             - MDPI Supplementary PDF Table S1 (metagenome -> farm/tissue map),
#               Table S2 (published Caeca DESeq2 normalized means),
#               Table S5 (published Carcass DESeq2 normalized means)
# Method:     Bacterial domain genera; taxa present in >= 4 samples AND >= 4
#             total reads; estimateSizeFactors(dds, type = "poscounts");
#             DESeq(dds, test = "Wald"); lfcShrink(type = "apeglm").
# Validation: limma-voom & Wilcoxon rank-sum AUC on DESeq2 normalized counts
#             + published Table S2 & Table S5 normalized-mean cross-check
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8834493")

cat("=== Environment ===\n")
cat(sprintf("R: %s | DESeq2: %s | apeglm: %s | limma: %s\n",
            R.version.string, as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")), as.character(packageVersion("limma"))))

# 1. Load genus count matrix, sample metadata, and MG-RAST Bacteria genus list
meta <- read.delim(file.path(data_dir, "mgrast_meta.tsv"), stringsAsFactors = FALSE)
counts_df <- read.delim(file.path(data_dir, "mgrast_genus_counts.tsv"),
                        row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
bact_json <- fromJSON(file.path(data_dir, "bacteria_genera_m5nr.json"))
bact_genera <- unique(bact_json$data$genus)
cat(sprintf("Loaded %d total genera x %d metagenomes; M5NR Bacteria genera: %d\n",
            nrow(counts_df), ncol(counts_df), length(bact_genera)))

# Map exact Table S1 sample numbers -> tissue & farm
caeca_conv <- as.character(c(1343:1353, 1355:1357))
caeca_abf  <- as.character(1358:1372)
carc_conv  <- as.character(1280:1294)
carc_abf   <- as.character(1295:1309)

meta$name <- trimws(as.character(meta$name))
meta$tissue <- ifelse(meta$name %in% c(caeca_conv, caeca_abf), "Caeca",
               ifelse(meta$name %in% c(carc_conv, carc_abf), "Carcass", NA_character_))
meta$farm   <- ifelse(meta$name %in% c(caeca_conv, carc_conv), "Conventional",
               ifelse(meta$name %in% c(caeca_abf, carc_abf), "Antibiotic_free", NA_character_))
stopifnot(!any(is.na(meta$tissue)), !any(is.na(meta$farm)))
rownames(meta) <- meta$mgid
meta <- meta[colnames(counts_df), ]

cat("Tissue x Farm table:\n")
print(table(meta$tissue, meta$farm))

# Published Table S2 (Caeca) & Table S5 (Carcass) normalized means
pub_s2 <- data.frame(
  genus = c("Alistipes","Alkaliphilus","Anaerotruncus","Bacillus","Bacteroides",
            "Coprococcus","Desulfitobacterium","Dorea","Escherichia","Ethanoligenens",
            "Holdemania","Lactobacillus","Parabacteroides","Prevotella","Roseburia",
            "Ruminococcus","Streptococcus","Subdoligranulum"),
  pub_conv = c(121394.483,65854.658,81830.348,121574.408,903112.032,
               56576.507,83821.616,69937.780,40613.940,126272.735,
               87562.749,162869.829,54047.672,41748.154,95006.083,
               522286.960,122827.116,342496.625),
  pub_abf  = c(201764.198,37406.434,141769.053,80982.300,5541950.681,
               94133.578,49267.150,121675.154,215143.602,80004.036,
               113518.336,297992.157,557109.972,697359.162,151647.561,
               806960.484,90076.971,505311.498),
  stringsAsFactors = FALSE
)

pub_s5 <- data.frame(
  genus = c("Aeromonas","Anoxybacillus","Bacillus","Bacteroides","Geobacillus",
            "Pedobacter","Prevotella","Ruminococcus","Sphingobacterium"),
  pub_conv = c(118.652,702.123,1032.502,520.731,616.229,429.521,54.755,142.057,684.452),
  pub_abf  = c(325.106,14.224,183.119,2011.121,40.338,127.025,339.248,361.581,188.174),
  stringsAsFactors = FALSE
)

run_tissue <- function(tissue_name, pub_df, label) {
  cat(sprintf("\n=== Running %s (%s) ===\n", label, tissue_name))
  sub_meta <- meta[meta$tissue == tissue_name, , drop = FALSE]
  sub_meta$farm <- factor(sub_meta$farm, levels = c("Antibiotic_free", "Conventional"))
  mat <- as.matrix(counts_df[, rownames(sub_meta), drop = FALSE])
  storage.mode(mat) <- "integer"

  # Paper Methods Section 2.3: bacterial domain only; >=4 samples AND >=4 total reads
  is_bact <- rownames(mat) %in% bact_genera
  keep <- is_bact & (rowSums(mat > 0) >= 4) & (rowSums(mat) >= 4)
  mat_f <- mat[keep, , drop = FALSE]
  cat(sprintf("Bacterial genera after >=4 samples & >=4 reads filter: %d x %d (Conv=%d, ABF=%d)\n",
              nrow(mat_f), ncol(mat_f), sum(sub_meta$farm == "Conventional"),
              sum(sub_meta$farm == "Antibiotic_free")))

  dds <- DESeqDataSetFromMatrix(countData = mat_f, colData = sub_meta, design = ~ farm)
  dds <- estimateSizeFactors(dds, type = "poscounts")
  dds <- DESeq(dds, test = "Wald", quiet = TRUE)
  coef_name <- "farm_Conventional_vs_Antibiotic_free"
  res_wald <- results(dds, name = coef_name)
  res_bug  <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  # Validation 1: limma-voom
  des <- model.matrix(~ farm, data = sub_meta)
  v <- voom(mat_f, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))
  tt <- topTable(fit, coef = "farmConventional", number = Inf, sort.by = "none")
  voom_lfc <- tt[rownames(dds), "logFC"]

  # Validation 2: Wilcoxon rank-sum AUC on DESeq2 poscounts-normalized counts
  nc <- counts(dds, normalized = TRUE)
  idx1 <- which(sub_meta$farm == "Conventional")
  idx0 <- which(sub_meta$farm == "Antibiotic_free")
  n1 <- length(idx1); n0 <- length(idx0)
  wilcox_auc <- vapply(seq_len(nrow(nc)), function(i) {
    x <- nc[i, idx1]; y <- nc[i, idx0]
    r <- rank(c(x, y))
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
  }, numeric(1))
  names(wilcox_auc) <- rownames(nc)
  wilcox_dir <- ifelse(wilcox_auc > 0.5, 1, ifelse(wilcox_auc < 0.5, -1, 0))

  # Published Table S2/S5 cross-check
  pub_check <- list()
  common <- intersect(pub_df$genus, rownames(nc))
  if (length(common) >= 3) {
    m_p <- match(common, pub_df$genus)
    rep_conv <- rowMeans(nc[common, idx1, drop = FALSE])
    rep_abf  <- rowMeans(nc[common, idx0, drop = FALSE])
    pub_lfc_dir <- sign(log2((pub_df$pub_conv[m_p] + 1e-6) / (pub_df$pub_abf[m_p] + 1e-6)))
    rep_lfc_dir <- sign(res_bug[common, "log2FoldChange"])
    pub_check <- list(
      n_matched = length(common),
      r_norm_mean_conv = round(cor(pub_df$pub_conv[m_p], rep_conv), 6),
      r_norm_mean_abf  = round(cor(pub_df$pub_abf[m_p],  rep_abf), 6),
      r_log2_ratio     = round(cor(log2(pub_df$pub_conv[m_p] / pub_df$pub_abf[m_p]),
                                   log2((rep_conv + 1e-6) / (rep_abf + 1e-6))), 6),
      direction_concordance = paste0(sum(pub_lfc_dir == rep_lfc_dir, na.rm = TRUE), "/", length(common)),
      n_sig05_replicated = sum(!is.na(res_bug[common, "padj"]) & res_bug[common, "padj"] < 0.05)
    )
  }

  replaced <- !is.na(mcols(dds)$replace) & mcols(dds)$replace
  ok <- !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
  delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
  flips <- ok & (sign(res_bug$log2FoldChange) != sign(res_fix$log2FoldChange)) &
           (res_bug$log2FoldChange != 0) & (res_fix$log2FoldChange != 0)
  sig05 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.05)
  sig10 <- ok & !is.na(res_bug$padj) & (res_bug$padj < 0.10)
  sig05_flips <- flips & sig05
  sig10_flips <- flips & sig10

  sig_idx <- which(sig05_flips)
  tot_idx <- which(flips)
  voom_sig_fixed <- sum(sign(voom_lfc[sig_idx]) == sign(res_fix$log2FoldChange[sig_idx]), na.rm = TRUE)
  voom_tot_fixed <- sum(sign(voom_lfc[tot_idx]) == sign(res_fix$log2FoldChange[tot_idx]), na.rm = TRUE)
  wilcox_sig_nz <- sum(wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_sig_fixed <- sum(wilcox_dir[sig_idx] == sign(res_fix$log2FoldChange[sig_idx]) & wilcox_dir[sig_idx] != 0, na.rm = TRUE)
  wilcox_tot_nz <- sum(wilcox_dir[tot_idx] != 0, na.rm = TRUE)
  wilcox_tot_fixed <- sum(wilcox_dir[tot_idx] == sign(res_fix$log2FoldChange[tot_idx]) & wilcox_dir[tot_idx] != 0, na.rm = TRUE)

  top_flips <- if (length(sig_idx) > 0) {
    ord <- sig_idx[order(-delta[sig_idx])]
    lapply(head(ord, 20), function(i) {
      g <- rownames(dds)[i]
      list(
        taxon = g,
        baseMean = round(as.numeric(res_bug$baseMean[i]), 2),
        pvalue = signif(as.numeric(res_bug$pvalue[i]), 4),
        padj = signif(as.numeric(res_bug$padj[i]), 4),
        wald_lfc = round(as.numeric(res_wald$log2FoldChange[i]), 4),
        bug_lfc = round(as.numeric(res_bug$log2FoldChange[i]), 4),
        fix_lfc = round(as.numeric(res_fix$log2FoldChange[i]), 4),
        abs_delta = round(as.numeric(delta[i]), 4),
        voom_lfc = round(as.numeric(voom_lfc[i]), 4),
        wilcox_auc = round(as.numeric(wilcox_auc[i]), 4),
        voom_agrees_fix = sign(voom_lfc[i]) == sign(res_fix$log2FoldChange[i]),
        wilcox_agrees_fix = (wilcox_dir[i] != 0) && (wilcox_dir[i] == sign(res_fix$log2FoldChange[i]))
      )
    })
  } else list()

  out <- list(
    label = label,
    tissue = tissue_name,
    design = "~ farm (poscounts)",
    coef = coef_name,
    n_samples = ncol(dds),
    n_conv = n1,
    n_abf = n0,
    n_taxa_tested = nrow(dds),
    n_replaced = sum(replaced),
    n_sig05_total = sum(sig05),
    n_sig05_replaced = sum(sig05 & replaced),
    n_total_flips = sum(flips),
    n_sig_flips_005 = sum(sig05_flips),
    n_sig_flips_010 = sum(sig10_flips),
    n_sig_delta_ge_1 = sum(sig05 & (delta >= 1.0)),
    max_abs_delta_all = round(max(delta[ok], na.rm = TRUE), 4),
    max_abs_delta_sig = if (any(sig05)) round(max(delta[sig05], na.rm = TRUE), 4) else 0,
    voom_sig_fixed = voom_sig_fixed,
    voom_sig_total = length(sig_idx),
    voom_all_flips_fixed = voom_tot_fixed,
    voom_all_flips_total = length(tot_idx),
    wilcox_sig_fixed = wilcox_sig_fixed,
    wilcox_sig_total = wilcox_sig_nz,
    wilcox_all_flips_fixed = wilcox_tot_fixed,
    wilcox_all_flips_total = wilcox_tot_nz,
    published_crosscheck = pub_check,
    top_sig_flips = top_flips
  )
  cat(sprintf("[%s] nT=%d | rep=%d | sig05=%d (rep=%d) | tot_flips=%d | sig05_flips=%d | sig10_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom_sig=%d/%d | wilcox_sig=%d/%d\n",
              label, out$n_taxa_tested, out$n_replaced, out$n_sig05_total, out$n_sig05_replaced,
              out$n_total_flips, out$n_sig_flips_005, out$n_sig_flips_010, out$n_sig_delta_ge_1,
              out$max_abs_delta_sig, out$voom_sig_fixed, out$voom_sig_total,
              out$wilcox_sig_fixed, out$wilcox_sig_total))
  out
}

res_caeca   <- run_tissue("Caeca",   pub_s2, "primary_caeca_conv_vs_abf")
res_carcass <- run_tissue("Carcass", pub_s5, "secondary_carcass_conv_vs_abf")

summary_obj <- list(
  pmcid = "PMC8834493",
  doi = "10.3390/foods11030249",
  versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  primary_caeca = res_caeca,
  secondary_carcass = res_carcass
)

cat("\nJSON_SUMMARY_START\n")
cat(toJSON(summary_obj, auto_unbox = TRUE, pretty = TRUE, digits = NA))
cat("\nJSON_SUMMARY_END\n")
