#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC8834136)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC8834136
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 Cook's-replacement lfcShrink audit replay
# PMCID:      PMC8834136
# DOI:        10.3390/cancers14030846
# Journal:    Cancers (2022-02-08)
# Title:      Identification of Early-Onset Metastasis in SF3B1 Mutated
#             Uveal Melanoma
# Accession:  TCGA-UVM (n=80; open GDC counts + cBioPortal uvm_tcga clinical/
#             mutation calls for SEX, SF3B1, SRSF2, BAP1, EIF1AX)
# Design:     ~ gender + sf3b1_status (TCGA-UVM analyzed independently:
#             SF3B1mut-only vs SF3B1wt, excluding double-mutants & SRSF2mut;
#             excluding pseudogenes, mtRNA, rRNA, Ig-V, TcR genes per Methods 2.4)
# Shrinkage:  apeglm (Methods: DESeq2 v1.24.0 + IHW v1.12.0 + apeglm v1.6.0)
# Versions:   DESeq2, apeglm, limma recorded in output JSON
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC8834136")
rds_path <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "UVM_clean.rds")
out_json <- if (length(args) >= 3) args[3] else file.path(data_dir, "replay_PMC8834136_summary.json")

stopifnot(file.exists(rds_path))
tcga <- readRDS(rds_path)
cnt_all <- tcga$counts
smeta   <- tcga$sample_meta
ginfo   <- tcga$gene_info

# Deduplicate by patient_id (80 primary UVM tumors)
keep_u <- !duplicated(smeta$patient_id)
cnt <- cnt_all[, keep_u, drop = FALSE]
sm  <- smeta[keep_u, , drop = FALSE]
colnames(cnt) <- sm$patient_id

# Load cBioPortal uvm_tcga SEX and mutation lists
clin <- fromJSON(file.path(data_dir, "uvm_tcga_clinical.json"))
sex_df <- clin[clin$clinicalAttributeId == "SEX", c("patientId", "value")]
sex_map <- setNames(sex_df$value, sex_df$patientId)

get_mut_pts <- function(fn) {
  d <- fromJSON(file.path(data_dir, fn))
  if (length(d) == 0) return(character(0))
  unique(d$patientId)
}
sf3b1_pts  <- get_mut_pts("uvm_sf3b1_mut.json")
srsf2_pts  <- get_mut_pts("uvm_srsf2_mut.json")
bap1_pts   <- get_mut_pts("uvm_bap1_mut.json")
eif1ax_pts <- get_mut_pts("uvm_eif1ax_mut.json")

pts <- colnames(cnt)
has_sf3b1  <- pts %in% sf3b1_pts
has_srsf2  <- pts %in% srsf2_pts
has_bap1   <- pts %in% bap1_pts
has_eif1ax <- pts %in% eif1ax_pts

# Methods 2.4: "a Wald test between SF3B1mut-only samples and SF3B1wildtype (wt)
# samples (excluding any double-mutants and/or SRSF2mut samples) was performed...
# corrected for gender batch-effect"
is_double_sf3b1 <- has_sf3b1 & (has_bap1 | has_eif1ax | has_srsf2)
exclude_pt <- has_srsf2 | is_double_sf3b1
keep_pt <- !exclude_pt & !is.na(sex_map[pts])

cat(sprintf("Total UVM=%d; SF3B1=%d; SRSF2=%d; SF3B1 double-mut=%d; Retained=%d\n",
            length(pts), sum(has_sf3b1), sum(has_srsf2), sum(is_double_sf3b1), sum(keep_pt)))

cnt_k <- cnt[, keep_pt, drop = FALSE]
pts_k <- colnames(cnt_k)
coldata <- data.frame(
  patient_id = pts_k,
  gender = factor(sex_map[pts_k]),
  sf3b1_status = factor(ifelse(pts_k %in% sf3b1_pts, "SF3B1mut", "SF3B1wt"), levels = c("SF3B1wt", "SF3B1mut")),
  row.names = pts_k,
  stringsAsFactors = FALSE
)
cat("Design cell counts (gender x sf3b1_status):\n")
print(table(coldata$gender, coldata$sf3b1_status))

# Methods 2.4 gene filter: exclude pseudogenes, Mt_*, rRNA, IG_V/TR_V/IG_*_pseudogene
gtype <- ginfo$gene_type
drop_g <- grepl("pseudogene|^Mt_|rRNA|^IG_|^TR_", gtype, ignore.case = TRUE)
cnt_g <- cnt_k[!drop_g, , drop = FALSE]
gnames_g <- ginfo$gene_name[!drop_g]
gids_g   <- rownames(cnt_g)
# Keep expressed genes (rowSums >= 10)
expr_k <- rowSums(cnt_g) >= 10
cnt_f <- cnt_g[expr_k, , drop = FALSE]
gnames_f <- gnames_g[expr_k]
storage.mode(cnt_f) <- "integer"
cat(sprintf("Genes after biotype filter=%d (paper: ~41140); after rowSums>=10=%d\n", nrow(cnt_g), nrow(cnt_f)))

run_uvm <- function(cnt_mat, gsymbols, cd, label) {
  dds <- DESeqDataSetFromMatrix(countData = cnt_mat, colData = cd, design = ~ gender + sf3b1_status)
  dds <- DESeq(dds, quiet = TRUE)
  coef_name <- "sf3b1_status_SF3B1mut_vs_SF3B1wt"

  res_unshrunk <- results(dds, name = coef_name)
  res_buggy <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fixed <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  rep_mask <- if (has_rep) {
    rowSums(counts(dds, replaced = FALSE) != counts(dds, replaced = TRUE)) > 0
  } else {
    rep(FALSE, nrow(dds))
  }

  # limma-voom (~ gender + sf3b1_status) and Wilcoxon AUC on normalized counts
  dge <- calcNormFactors(DGEList(counts = cnt_mat))
  mm <- model.matrix(~ gender + sf3b1_status, data = cd)
  v <- voom(dge, mm, plot = FALSE)
  fit <- eBayes(lmFit(v, mm))
  voom_col <- which(colnames(mm) == "sf3b1_statusSF3B1mut")
  voom_lfc <- fit$coefficients[, voom_col]

  norm_cnt <- counts(dds, normalized = TRUE)
  idx_pos <- which(cd$sf3b1_status == "SF3B1mut")
  idx_neg <- which(cd$sf3b1_status == "SF3B1wt")
  calc_auc <- function(x) {
    r <- rank(c(x[idx_pos], x[idx_neg]))
    n1 <- length(idx_pos); n2 <- length(idx_neg)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  }

  b_lfc <- res_buggy$log2FoldChange
  f_lfc <- res_fixed$log2FoldChange
  padj  <- res_unshrunk$padj
  delta <- f_lfc - b_lfc
  valid <- !is.na(b_lfc) & !is.na(f_lfc)
  sig05 <- valid & !is.na(padj) & padj < 0.05

  flips_all <- valid & (sign(b_lfc) != sign(f_lfc)) & (b_lfc != 0) & (f_lfc != 0)
  flips_sig <- sig05 & flips_all

  check_idx <- which(flips_all | (sig05 & abs(delta) >= 0.5))
  auc_vec <- rep(NA_real_, nrow(cnt_mat))
  if (length(check_idx) > 0) {
    auc_vec[check_idx] <- apply(norm_cnt[check_idx, , drop = FALSE], 1, calc_auc)
  }

  agree_v <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    list(fixed = as.integer(sum(!is.na(voom_lfc[idx]) & sign(voom_lfc[idx]) == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }
  agree_w <- function(idx) {
    if (length(idx) == 0) return(list(fixed = 0L, total = 0L))
    ws <- ifelse(auc_vec[idx] > 0.5, 1, ifelse(auc_vec[idx] < 0.5, -1, 0))
    list(fixed = as.integer(sum(!is.na(ws) & ws == sign(f_lfc[idx]))), total = as.integer(length(idx)))
  }

  sig_idx <- which(flips_sig)
  all_idx <- which(flips_all)
  v_sig <- agree_v(sig_idx); w_sig <- agree_w(sig_idx)
  v_all <- agree_v(all_idx); w_all <- agree_w(all_idx)

  ord_sig <- sig_idx[order(abs(delta[sig_idx]), decreasing = TRUE)]
  top_flips <- unname(lapply(head(ord_sig, 15), function(i) {
    list(
      gene_id = rownames(cnt_mat)[i],
      gene = gsymbols[i],
      baseMean = round(res_unshrunk$baseMean[i], 3),
      padj = signif(padj[i], 6),
      unshrunk_lfc = signif(res_unshrunk$log2FoldChange[i], 6),
      buggy_lfc = signif(b_lfc[i], 6),
      fixed_lfc = signif(f_lfc[i], 6),
      delta = signif(delta[i], 6),
      voom_lfc = signif(voom_lfc[i], 6),
      wilcox_auc = round(auc_vec[i], 4),
      replaced = isTRUE(rep_mask[i])
    )
  }))

  out <- list(
    model_label = label,
    primary_contrast = coef_name,
    n_samples = ncol(cnt_mat),
    n_genes_tested = as.integer(sum(valid)),
    n_replaced = as.integer(sum(rep_mask)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(sig05 & abs(delta) >= 1)),
    max_abs_delta_sig = if (any(sig05)) round(max(abs(delta[sig05])), 6) else 0,
    max_abs_delta_all = if (any(valid)) round(max(abs(delta[valid])), 6) else 0,
    voom_fixed = v_sig$fixed,
    voom_total = v_sig$total,
    wilcox_fixed = w_sig$fixed,
    wilcox_total = w_sig$total,
    voom_all_flips_fixed = v_all$fixed,
    voom_all_flips_total = v_all$total,
    wilcox_all_flips_fixed = w_all$fixed,
    wilcox_all_flips_total = w_all$total,
    n_sig_padj05_total = as.integer(sum(sig05)),
    top_sig_flips = top_flips
  )
  cat(sprintf("\n[%s] tested=%d replaced=%d total_flips=%d sig_flips=%d sig_d>=1=%d max_d_sig=%.4f voom_sig=%d/%d wilcox_sig=%d/%d (sig05=%d)\n",
              label, out$n_genes_tested, out$n_replaced, out$n_total_flips, out$n_sig_flips,
              out$n_sig_delta_ge_1, out$max_abs_delta_sig, out$voom_fixed, out$voom_total,
              out$wilcox_fixed, out$wilcox_total, out$n_sig_padj05_total))
  out
}

# Primary: biotype-filtered (~41k) with rowSums>=10, excluding SRSF2 & SF3B1 double-mutants
res_primary <- run_uvm(cnt_f, gnames_f, coldata, "Primary_TCGA_UVM_gender_plus_SF3B1")

# Sensitivity: all 77 non-SRSF2 samples (keeping any SF3B1 double-mutants)
keep_all77 <- !has_srsf2 & !is.na(sex_map[pts])
cnt77 <- cnt[!drop_g, keep_all77, drop = FALSE]
cnt77 <- cnt77[rowSums(cnt77) >= 10, , drop = FALSE]
gn77  <- ginfo$gene_name[!drop_g][rowSums(cnt[!drop_g, keep_all77, drop = FALSE]) >= 10]
storage.mode(cnt77) <- "integer"
cd77 <- data.frame(
  patient_id = colnames(cnt77),
  gender = factor(sex_map[colnames(cnt77)]),
  sf3b1_status = factor(ifelse(colnames(cnt77) %in% sf3b1_pts, "SF3B1mut", "SF3B1wt"), levels = c("SF3B1wt", "SF3B1mut")),
  row.names = colnames(cnt77),
  stringsAsFactors = FALSE
)
res_sens <- run_uvm(cnt77, gn77, cd77, "Sensitivity_all77_nonSRSF2")

cell_tbl <- as.data.frame.matrix(table(coldata$gender, coldata$sf3b1_status))
summary_obj <- list(
  pmcid = "PMC8834136",
  accession = "TCGA-UVM",
  r_versions = list(
    R = R.version.string,
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  cell_counts = list(
    Female_SF3B1wt = cell_tbl["Female", "SF3B1wt"],
    Female_SF3B1mut = cell_tbl["Female", "SF3B1mut"],
    Male_SF3B1wt = cell_tbl["Male", "SF3B1wt"],
    Male_SF3B1mut = cell_tbl["Male", "SF3B1mut"]
  ),
  primary = res_primary,
  sensitivity_all77_nonSRSF2 = res_sens
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
