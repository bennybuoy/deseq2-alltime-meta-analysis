#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9289449)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9289449
# ---------------------------------------------------------------------------
# Standalone Replay Script: PMC9289449
# Paper: Huijser et al., Frontiers in Immunology (2022), DOI: 10.3389/fimmu.2022.840751
# Title: Trained Immunity in Primary Sjogren's Syndrome: Linking Type I Interferons to a Pro-Atherogenic Phenotype
# Data: GEO GSE173670 (NCBI GEO rnaseq_counts GSE173670_raw_counts_GRCh38.p13_NCBI.tsv.gz; 31 human CD14+ monocyte samples)
# Sample sizes: pSS = 12, HC = 11, non-SS sicca (nSS) = 8 (all cells n >= 8 >= 7)
# Filter: protein-coding genes (via NCBI Homo_sapiens.gene_info.gz)
# Design: ~ group (HC reference for pSS vs HC; IFN-low reference for IFN-high vs IFN-low pSS)
# Audit: DESeq2 lfcShrink(type="apeglm") Cook's-replacement split-brain bug (buggy default vs replaced-counts fix)

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9289449")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9289449", "replay_PMC9289449.json")
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("DESeq2 %s | apeglm %s | limma %s | R %s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma")),
            R.version.string))

# 1. Load raw integer counts (NCBI GEO rnaseq_counts)
cnt_path <- file.path(data_dir, "GSE173670_raw_counts_GRCh38.p13_NCBI.tsv.gz")
cnt_df <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- as.character(cnt_df$GeneID)
mat_all <- as.matrix(cnt_df[, -1, drop = FALSE])
storage.mode(mat_all) <- "integer"
rownames(mat_all) <- gene_ids

# 2. Load NCBI Homo_sapiens.gene_info.gz for protein-coding filter + HGNC symbol map
gi_path <- file.path(data_dir, "Homo_sapiens.gene_info.gz")
gi_lines <- read.delim(gzfile(gi_path), header = TRUE, sep = "\t", quote = "",
                       comment.char = "", stringsAsFactors = FALSE, check.names = FALSE)
pc_df <- gi_lines[gi_lines$type_of_gene == "protein-coding", c("GeneID", "Symbol"), drop = FALSE]
pc_df$GeneID <- as.character(pc_df$GeneID)
sym_map <- setNames(pc_df$Symbol, pc_df$GeneID)

keep_pc <- rownames(mat_all) %in% pc_df$GeneID
mat_pc <- mat_all[keep_pc, , drop = FALSE]
cat(sprintf("Counts loaded: %d total genes -> %d protein-coding genes x %d samples\n",
            nrow(mat_all), nrow(mat_pc), ncol(mat_pc)))

# 3. Parse GSE173670_series_matrix.txt.gz for sample titles, groups, age, sex
sm_path <- file.path(data_dir, "GSE173670_series_matrix.txt.gz")
sm_lines <- readLines(gzfile(sm_path))
parse_sm_row <- function(prefix, occurrence = 1L) {
  hits <- grep(paste0("^", prefix, "\t"), sm_lines)
  if (length(hits) < occurrence) return(NULL)
  parts <- strsplit(sm_lines[hits[occurrence]], "\t")[[1]][-1]
  gsub('^"|"$', "", parts)
}
gsms <- parse_sm_row("!Sample_geo_accession", 1L)
titles <- parse_sm_row("!Sample_title", 1L)
chars_idx <- grep("^!Sample_characteristics_ch1\t", sm_lines)
char_rows <- lapply(chars_idx, function(i) gsub('^"|"$', "", strsplit(sm_lines[i], "\t")[[1]][-1]))

extract_field <- function(tag) {
  for (r in char_rows) {
    if (any(grepl(paste0("^", tag, ":"), r, ignore.case = TRUE))) {
      return(trimws(sub(paste0("^", tag, ":\\s*"), "", r, ignore.case = TRUE)))
    }
  }
  rep(NA_character_, length(gsms))
}

meta <- data.frame(
  gsm = gsms,
  title = titles,
  gender = extract_field("gender"),
  age = suppressWarnings(as.numeric(extract_field("age"))),
  group_raw = extract_field("group"),
  stringsAsFactors = FALSE
)
meta$group <- ifelse(grepl("^pSS_", meta$title), "pSS",
              ifelse(grepl("^HC_", meta$title), "HC", "nSS"))
rownames(meta) <- meta$gsm
meta <- meta[colnames(mat_pc), , drop = FALSE]
print(table(meta$group))

# Helper: run DESeq2 + buggy/fixed apeglm + limma-voom + Wilcoxon AUC
run_contrast_audit <- function(mat_sub, cd_sub, group_col, ref_level, trt_level, label) {
  cd <- cd_sub
  cd[[group_col]] <- relevel(factor(cd[[group_col]]), ref = ref_level)
  des_form <- as.formula(paste("~", group_col))
  dds <- DESeqDataSetFromMatrix(countData = mat_sub, colData = cd, design = des_form)
  # Standard non-zero expression filter? Check all protein-coding genes (DESeq2 independentFiltering handles low counts)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }

  replaced_flag <- if (!is.null(mcols(dds)$replace)) as.logical(mcols(dds)$replace) else rep(FALSE, nrow(dds))
  replaced_flag[is.na(replaced_flag)] <- FALSE
  n_replaced_total <- sum(replaced_flag)

  coef_name <- paste0(group_col, "_", trt_level, "_vs_", ref_level)
  res_un  <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  norm_counts <- counts(dds, normalized = TRUE)

  # limma-voom
  dge <- DGEList(counts = mat_sub)
  dge <- calcNormFactors(dge)
  des_mat <- model.matrix(des_form, data = cd)
  v <- voom(dge, des_mat, plot = FALSE)
  fit_v <- eBayes(lmFit(v, des_mat))
  voom_col <- paste0(group_col, trt_level)
  voom_lfc <- fit_v$coefficients[, voom_col]

  idx_trt <- which(cd[[group_col]] == trt_level)
  idx_ref <- which(cd[[group_col]] == ref_level)

  padj_v <- res_un$padj
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  lfc_un  <- res_un$log2FoldChange
  bmean   <- res_un$baseMean

  tested <- !is.na(padj_v) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & (padj_v < 0.05)

  flip_all <- tested & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  flip_sig <- sig & (lfc_bug != 0) & (lfc_fix != 0) & (sign(lfc_bug) != sign(lfc_fix))
  abs_delta <- abs(lfc_fix - lfc_bug)
  sig_delta_ge_1 <- sig & (abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(sig)) max(abs_delta[sig], na.rm = TRUE) else 0.0

  sig_flip_idx <- which(flip_sig)
  voom_fixed <- 0L
  voom_total <- 0L
  wilcox_fixed <- 0L
  wilcox_total <- 0L
  top_flips <- list()

  if (length(sig_flip_idx) > 0) {
    ord <- sig_flip_idx[order(abs_delta[sig_flip_idx], decreasing = TRUE)]
    for (gi in ord) {
      gid <- rownames(dds)[gi]
      gsym <- if (gid %in% names(sym_map)) unname(sym_map[gid]) else gid
      vlfc <- unname(voom_lfc[gi])
      v_agree <- !is.na(vlfc) && vlfc != 0 && (sign(vlfc) == sign(lfc_fix[gi]))
      if (!is.na(vlfc) && vlfc != 0) {
        voom_total <- voom_total + 1L
        if (v_agree) voom_fixed <- voom_fixed + 1L
      }
      x_trt <- as.numeric(norm_counts[gi, idx_trt])
      x_ref <- as.numeric(norm_counts[gi, idx_ref])
      wt <- suppressWarnings(wilcox.test(x_trt, x_ref, exact = FALSE))
      r_all <- rank(c(x_trt, x_ref))
      u_stat <- sum(r_all[seq_along(x_trt)]) - length(x_trt) * (length(x_trt) + 1) / 2
      auc_val <- u_stat / (length(x_trt) * length(x_ref))
      w_dir <- if (auc_val > 0.5) 1 else if (auc_val < 0.5) -1 else 0
      w_agree <- (w_dir != 0) && (w_dir == sign(lfc_fix[gi]))
      if (w_dir != 0) {
        wilcox_total <- wilcox_total + 1L
        if (w_agree) wilcox_fixed <- wilcox_fixed + 1L
      }
      if (length(top_flips) < 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene_id = gid,
          gene = gsym,
          baseMean = unname(bmean[gi]),
          unshrunk_lfc = unname(lfc_un[gi]),
          buggy_lfc = unname(lfc_bug[gi]),
          fixed_lfc = unname(lfc_fix[gi]),
          abs_delta = unname(abs_delta[gi]),
          padj = unname(padj_v[gi]),
          replaced = unname(replaced_flag[gi]),
          voom_lfc = vlfc,
          voom_agrees_fixed = v_agree,
          wilcox_auc = auc_val,
          wilcox_p = wt$p.value,
          wilcox_agrees_fixed = w_agree
        )
      }
    }
  }

  # Published marker gene validation (PIK3R1, EIF4EBP1, PKM, PGM1, MDH2, CS down; NR1H3, MSR1 up; CD36 down)
  key_genes <- c("PIK3R1", "EIF4EBP1", "PKM", "PGM1", "MDH2", "CS", "NR1H3", "MSR1", "CD36")
  marker_check <- list()
  for (kg in key_genes) {
    gid <- names(sym_map)[match(kg, sym_map)]
    gi <- match(gid, rownames(dds))
    if (!is.na(gi)) {
      marker_check[[kg]] <- list(
        gene_id = gid,
        buggy_lfc = unname(lfc_bug[gi]),
        fixed_lfc = unname(lfc_fix[gi]),
        padj = unname(padj_v[gi]),
        replaced = unname(replaced_flag[gi])
      )
    }
  }

  cat(sprintf("[%s] (n=%d vs %d): tested=%d | replaced=%d | sig=%d | total_flips=%d | sig_flips=%d | sig_d>=1=%d | max_d_sig=%.4f | voom=%d/%d | wilcox=%d/%d\n",
              label, length(idx_trt), length(idx_ref),
              sum(tested), n_replaced_total, sum(sig),
              sum(flip_all), sum(flip_sig), sum(sig_delta_ge_1), max_abs_delta_sig,
              voom_fixed, voom_total, wilcox_fixed, wilcox_total))

  list(
    contrast = label,
    coef = coef_name,
    n_trt = length(idx_trt),
    n_ref = length(idx_ref),
    n_genes_tested = as.integer(sum(tested)),
    n_replaced = as.integer(n_replaced_total),
    n_sig_genes = as.integer(sum(sig)),
    n_total_flips = as.integer(sum(flip_all)),
    n_sig_flips = as.integer(sum(flip_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig_delta_ge_1)),
    max_abs_delta_sig = max_abs_delta_sig,
    voom_fixed = as.integer(voom_fixed),
    voom_total = as.integer(voom_total),
    wilcox_fixed = as.integer(wilcox_fixed),
    wilcox_total = as.integer(wilcox_total),
    top_sig_flips = top_flips,
    published_marker_check = marker_check
  )
}

# Primary: pSS (n=12) vs HC (n=11) — 2-group comparison per Methods [p17]
idx_2grp <- meta$group %in% c("pSS", "HC")
res_pss_hc_2grp <- run_contrast_audit(
  mat_pc[, idx_2grp, drop = FALSE],
  meta[idx_2grp, , drop = FALSE],
  group_col = "group", ref_level = "HC", trt_level = "pSS",
  label = "pSS_vs_HC_2grp"
)

# Sensitivity 1: Full 3-group GSE173670 model (12 pSS, 11 HC, 8 nSS), pSS vs HC
res_pss_hc_3grp <- run_contrast_audit(
  mat_pc, meta,
  group_col = "group", ref_level = "HC", trt_level = "pSS",
  label = "pSS_vs_HC_3grp"
)

# Secondary: IFN-high vs IFN-low within pSS (12 patients), using 5-ISG score (MX1, IFI44, IFI44L, IFIT1, IFIT3)
dds_vst <- DESeqDataSetFromMatrix(countData = mat_pc[, idx_2grp, drop = FALSE],
                                  colData = meta[idx_2grp, , drop = FALSE], design = ~ group)
vsd <- assay(vst(dds_vst, blind = TRUE))
isgs <- c("MX1", "IFI44", "IFI44L", "IFIT1", "IFIT3")
isg_ids <- names(sym_map)[match(isgs, sym_map)]
isg_ids <- isg_ids[isg_ids %in% rownames(vsd)]
hc_cols <- rownames(meta)[meta$group == "HC"]
pss_cols <- rownames(meta)[meta$group == "pSS"]

# Compute standard Z-score IFN score relative to HC mean/SD per gene, summed across 5 ISGs
z_mat <- matrix(0, nrow = length(isg_ids), ncol = ncol(vsd), dimnames = list(isg_ids, colnames(vsd)))
for (g in isg_ids) {
  mu_hc <- mean(vsd[g, hc_cols])
  sd_hc <- sd(vsd[g, hc_cols])
  z_mat[g, ] <- (vsd[g, ] - mu_hc) / sd_hc
}
ifn_score <- colSums(z_mat)
hc_thresh <- mean(ifn_score[hc_cols]) + 2 * sd(ifn_score[hc_cols])
pss_ifn_grp <- ifelse(ifn_score[pss_cols] > hc_thresh, "IFN_high", "IFN_low")
cat("pSS 5-ISG IFN stratification (threshold =", round(hc_thresh, 3), "):\n")
print(table(pss_ifn_grp))

res_ifn <- NULL
if (min(table(pss_ifn_grp)) >= 2) {
  meta_pss <- meta[pss_cols, , drop = FALSE]
  meta_pss$ifn_group <- pss_ifn_grp[pss_cols]
  res_ifn <- run_contrast_audit(
    mat_pc[, pss_cols, drop = FALSE],
    meta_pss,
    group_col = "ifn_group", ref_level = "IFN_low", trt_level = "IFN_high",
    label = "pSS_IFN_high_vs_IFN_low"
  )
}

out_obj <- list(
  pmcid = "PMC9289449",
  doi = "10.3389/fimmu.2022.840751",
  journal = "Frontiers in Immunology",
  year = 2022,
  accession = "GSE173670",
  design = "~ group (protein-coding genes)",
  shrinkage = "apeglm",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  n_genes_protein_coding = nrow(mat_pc),
  n_samples_total = ncol(mat_pc),
  group_counts = list(pSS = sum(meta$group == "pSS"), HC = sum(meta$group == "HC"), nSS = sum(meta$group == "nSS")),
  ifn_stratification_counts = as.list(as.integer(table(pss_ifn_grp))) |> setNames(names(table(pss_ifn_grp))),
  contrasts = list(
    pSS_vs_HC_2grp = res_pss_hc_2grp,
    pSS_vs_HC_3grp = res_pss_hc_3grp,
    pSS_IFN_high_vs_IFN_low = res_ifn
  )
)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Wrote JSON to:", out_json, "\n")
