#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12089695)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12089695
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(BiocParallel)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

bpp <- MulticoreParam(workers = 8)
data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12089695")
out_json <- file.path(data_dir, "replay_result.json")

calc_wilcox_auc <- function(vals, grp_pos, grp_neg) {
  x <- vals[grp_pos]; y <- vals[grp_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

audit_contrast <- function(dds, dds_rep, cf, grp_col, pos_lvl, neg_lvl, limma_fit, limma_col, norm_cnt, dataset_lbl) {
  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
  
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)
  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig <- tested & padj < 0.05
  sig_mc <- tested & padj < 0.01 # mirrorCheck paper threshold
  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig <- sig & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig <- sig & (delta >= 1)
  
  n_rep <- if ("replace" %in% colnames(mcols(dds))) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  idx_pos <- which(as.character(colData(dds)[[grp_col]]) == pos_lvl)
  idx_neg <- which(as.character(colData(dds)[[grp_col]]) == neg_lvl)
  
  lm_lfc <- if (!is.null(limma_fit) && limma_col %in% colnames(limma_fit$coefficients)) limma_fit$coefficients[, limma_col] else rep(NA_real_, nrow(dds))
  
  flip_list <- list()
  lm_ag_n <- 0L; wc_ag_n <- 0L
  if (sum(flips_sig) > 0) {
    fi <- which(flips_sig)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- !is.na(lm_lfc[gi]) && (sign(lm_lfc[gi]) == sign(lfc_fix[gi]))
      wc_ag <- sign(auc - 0.5) == sign(lfc_fix[gi])
      if (lm_ag) lm_ag_n <- lm_ag_n + 1L
      if (wc_ag) wc_ag_n <- wc_ag_n + 1L
      if (length(flip_list) < 25) {
        flip_list[[length(flip_list) + 1]] <- list(
          gene = rownames(dds)[gi],
          padj = padj[gi],
          lfc_wald = res_wald$log2FoldChange[gi],
          lfc_bug = lfc_bug[gi],
          lfc_fix = lfc_fix[gi],
          direction_label = sprintf("bug=%.3f ❌ vs fix=%.3f ✅", lfc_bug[gi], lfc_fix[gi]),
          abs_delta = delta[gi],
          replaced = isTRUE(mcols(dds)$replace[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = lm_ag,
          wilcox_auc = auc,
          wilcox_agrees_fix = wc_ag
        )
      }
    }
  }
  
  mc_deg_bug_up <- sum(sig_mc & lfc_bug > 2, na.rm = TRUE)
  mc_deg_bug_dn <- sum(sig_mc & lfc_bug < -2, na.rm = TRUE)
  mc_deg_fix_up <- sum(sig_mc & lfc_fix > 2, na.rm = TRUE)
  mc_deg_fix_dn <- sum(sig_mc & lfc_fix < -2, na.rm = TRUE)
  
  rec <- list(
    dataset = dataset_lbl,
    contrast = cf,
    n_pos = length(idx_pos),
    n_neg = length(idx_neg),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig)),
    n_replaced = as.integer(n_rep),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig)),
    max_abs_delta_sig = if (any(sig)) max(delta[sig], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(lm_ag_n, "/", sum(flips_sig)) else NA,
    wilcox_agreement_sig_flips = if (sum(flips_sig) > 0) paste0(wc_ag_n, "/", sum(flips_sig)) else NA,
    mc_deg_bug = list(up = as.integer(mc_deg_bug_up), down = as.integer(mc_deg_bug_dn)),
    mc_deg_fix = list(up = as.integer(mc_deg_fix_up), down = as.integer(mc_deg_fix_dn)),
    top_sig_flips = head(flip_list, 15)
  )
  cat(sprintf("  %-24s %-32s | rep=%5d | sig=%5d | tot_flip=%4d | sig_flip=%4d | sig_d>=1=%4d | max_d_sig=%.3f | lm=%s | wc=%s | mcDEG_bug=%d/%d fix=%d/%d\n",
              dataset_lbl, cf, rec$n_replaced, rec$n_sig_padj_005, rec$n_total_flips, rec$n_sig_flips,
              rec$n_sig_delta_ge_1, rec$max_abs_delta_sig,
              ifelse(is.na(rec$limma_agreement_sig_flips), "NA", rec$limma_agreement_sig_flips),
              ifelse(is.na(rec$wilcox_agreement_sig_flips), "NA", rec$wilcox_agreement_sig_flips),
              mc_deg_bug_up, mc_deg_bug_dn, mc_deg_fix_up, mc_deg_fix_dn))
  list(rec = rec, res_bug = res_bug, res_fix = res_fix, res_wald = res_wald)
}

all_contrasts <- list()
mirror_diagnostics <- list()

# ==============================================================================
# PART 1: COVID S-BSST1135 (Armignacco et al. 2024 — mirrorCheck Figs 1B-C, 2A-B, 3A, 3C)
# ==============================================================================
cat("=== PART 1: COVID S-BSST1135 ===\n")
covid_cnt <- read.delim(file.path(data_dir, "COUNTS_matrix_ForPublication.txt"), check.names = FALSE)
covid_meta <- read.delim(file.path(data_dir, "covid_metadata.tsv"), stringsAsFactors = FALSE)
covid_meta <- covid_meta[covid_meta$sample_id %in% colnames(covid_cnt) & nzchar(covid_meta$group), ]
rownames(covid_meta) <- covid_meta$sample_id
covid_mat <- as.matrix(covid_cnt[, covid_meta$sample_id, drop = FALSE])
storage.mode(covid_mat) <- "integer"
cat("COVID matrix:", nrow(covid_mat), "genes x", ncol(covid_mat), "samples\n")
print(table(covid_meta$group))

run_covid_mode <- function(mat, meta, mode_lbl) {
  meta$group <- factor(meta$group, levels = c("Ctrl", "Mild", "Intermediate", "Severe"))
  dds <- DESeqDataSetFromMatrix(countData = mat, colData = meta, design = ~ group)
  dds <- DESeq(dds, parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) counts(dds_rep) <- counts(dds, replaced = TRUE)
  
  dge <- calcNormFactors(DGEList(counts = mat))
  dm <- model.matrix(~ group, data = meta)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  norm_cnt <- counts(dds, normalized = TRUE)
  
  r_sev <- audit_contrast(dds, dds_rep, "group_Severe_vs_Ctrl", "group", "Severe", "Ctrl", fit, "groupSevere", norm_cnt, mode_lbl)
  r_int <- audit_contrast(dds, dds_rep, "group_Intermediate_vs_Ctrl", "group", "Intermediate", "Ctrl", fit, "groupIntermediate", norm_cnt, mode_lbl)
  r_mld <- audit_contrast(dds, dds_rep, "group_Mild_vs_Ctrl", "group", "Mild", "Ctrl", fit, "groupMild", norm_cnt, mode_lbl)
  
  # Also run fresh DESeq() with ref = Severe to audit true reciprocal contrast with Cook's replacement intact!
  meta_sv <- meta
  meta_sv$group <- relevel(meta_sv$group, ref = "Severe")
  dds_sv_fresh <- DESeqDataSetFromMatrix(countData = mat, colData = meta_sv, design = ~ group)
  dds_sv_fresh <- DESeq(dds_sv_fresh, parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
  dds_sv_fresh_rep <- dds_sv_fresh
  if ("replaceCounts" %in% assayNames(dds_sv_fresh_rep)) counts(dds_sv_fresh_rep) <- counts(dds_sv_fresh, replaced = TRUE)
  
  dm_sv <- model.matrix(~ group, data = meta_sv)
  fit_sv <- eBayes(lmFit(voom(dge, dm_sv, plot = FALSE), dm_sv))
  r_ctrl_vs_sev <- audit_contrast(dds_sv_fresh, dds_sv_fresh_rep, "group_Ctrl_vs_Severe", "group", "Ctrl", "Severe", fit_sv, "groupCtrl", norm_cnt, mode_lbl)
  
  # Compare mirrorCheck Severe<->Ctrl concordance (padj < 0.01 & |LFC| > 2) BEFORE vs AFTER Cook's fix!
  deg_A_bug <- rownames(dds)[which(!is.na(r_sev$res_wald$padj) & r_sev$res_wald$padj < 0.01 & abs(r_sev$res_bug$log2FoldChange) > 2)]
  deg_B_bug <- rownames(dds_sv_fresh)[which(!is.na(r_ctrl_vs_sev$res_wald$padj) & r_ctrl_vs_sev$res_wald$padj < 0.01 & abs(r_ctrl_vs_sev$res_bug$log2FoldChange) > 2)]
  conc_bug <- length(intersect(deg_A_bug, deg_B_bug))
  union_bug <- length(union(deg_A_bug, deg_B_bug))
  
  deg_A_fix <- rownames(dds)[which(!is.na(r_sev$res_wald$padj) & r_sev$res_wald$padj < 0.01 & abs(r_sev$res_fix$log2FoldChange) > 2)]
  deg_B_fix <- rownames(dds_sv_fresh)[which(!is.na(r_ctrl_vs_sev$res_wald$padj) & r_ctrl_vs_sev$res_wald$padj < 0.01 & abs(r_ctrl_vs_sev$res_fix$log2FoldChange) > 2)]
  conc_fix <- length(intersect(deg_A_fix, deg_B_fix))
  union_fix <- length(union(deg_A_fix, deg_B_fix))
  
  cat(sprintf("  [mirrorCheck Severe<->Ctrl %s] BUG: A=%d, B=%d, conc=%d (disc=%.1f%%) | FIX: A=%d, B=%d, conc=%d (disc=%.1f%%)\n",
              mode_lbl, length(deg_A_bug), length(deg_B_bug), conc_bug, 100*(1-conc_bug/union_bug),
              length(deg_A_fix), length(deg_B_fix), conc_fix, 100*(1-conc_fix/union_fix)))
  
  mirror_diagnostics[[mode_lbl]] <<- list(
    pair = "Severe_vs_Ctrl_reciprocal_fresh_DESeq",
    bug_default = list(n_A = length(deg_A_bug), n_B = length(deg_B_bug), n_concordant = conc_bug, n_union = union_bug, discordance_pct = 100*(1-conc_bug/union_bug)),
    fix_replaced = list(n_A = length(deg_A_fix), n_B = length(deg_B_fix), n_concordant = conc_fix, n_union = union_fix, discordance_pct = 100*(1-conc_fix/union_fix))
  )
  
  list(r_sev$rec, r_int$rec, r_mld$rec, r_ctrl_vs_sev$rec)
}

all_contrasts <- c(all_contrasts, run_covid_mode(covid_mat, covid_meta, "COVID_uncleaned"))

keep_covid <- filterByExpr(DGEList(counts = covid_mat), group = covid_meta$group)
cat("COVID filterByExpr kept:", sum(keep_covid), "of", nrow(covid_mat), "genes\n")
all_contrasts <- c(all_contrasts, run_covid_mode(covid_mat[keep_covid, , drop = FALSE], covid_meta, "COVID_filterByExpr"))

# ==============================================================================
# PART 2: TCGA-BRCA (6 PAM50 + Solid Tissue Normal groups, filterByExpr)
# ==============================================================================
cat("\n=== PART 2: TCGA-BRCA (PAM50 + Solid Tissue Normal, filterByExpr) ===\n")
brca <- readRDS(file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "BRCA_clean.rds"))
pam50 <- read.delim(file.path(data_dir, "tcga_brca_pam50_cbioportal.tsv"), stringsAsFactors = FALSE)
sm <- brca$sample_meta
sm$pam50 <- pam50$pam50_subtype[match(sm$patient_id, pam50$patient_id)]
sm$group <- ifelse(sm$sample_type_code == "11", "SolidTissueNormal",
                   ifelse(sm$sample_type_code == "01" & !is.na(sm$pam50), sub("^BRCA_", "", sm$pam50), NA_character_))
keep_samp <- which(!is.na(sm$group))
sm_sub <- sm[keep_samp, , drop = FALSE]
sm_sub$group <- factor(sm_sub$group, levels = c("SolidTissueNormal", "LumA", "LumB", "Basal", "Her2", "Normal"))
brca_mat <- brca$counts[, keep_samp, drop = FALSE]
storage.mode(brca_mat) <- "integer"
keep_brca_expr <- filterByExpr(DGEList(counts = brca_mat), group = sm_sub$group)
cat("TCGA-BRCA matched samples:", ncol(brca_mat), "| filterByExpr genes:", sum(keep_brca_expr), "\n")
print(table(sm_sub$group))

mat_use <- brca_mat[keep_brca_expr, , drop = FALSE]
dds_b <- DESeqDataSetFromMatrix(countData = mat_use, colData = sm_sub, design = ~ group)
dds_b <- DESeq(dds_b, parallel = TRUE, BPPARAM = bpp, quiet = TRUE)
dds_b_rep <- dds_b
if ("replaceCounts" %in% assayNames(dds_b_rep)) counts(dds_b_rep) <- counts(dds_b, replaced = TRUE)

dge_b <- calcNormFactors(DGEList(counts = mat_use))
dm_b <- model.matrix(~ group, data = sm_sub)
fit_b <- eBayes(lmFit(voom(dge_b, dm_b, plot = FALSE), dm_b))
norm_b <- counts(dds_b, normalized = TRUE)

for (subt in c("LumA", "LumB", "Basal", "Her2", "Normal")) {
  cf <- paste0("group_", subt, "_vs_SolidTissueNormal")
  rb <- audit_contrast(dds_b, dds_b_rep, cf, "group", subt, "SolidTissueNormal", fit_b, paste0("group", subt), norm_b, "BRCA_filterByExpr")
  all_contrasts[[length(all_contrasts) + 1]] <- rb$rec
}

tot_sig_flips <- sum(sapply(all_contrasts, function(x) x$n_sig_flips))
max_d_sig <- max(sapply(all_contrasts, function(x) x$max_abs_delta_sig))
max_d_all <- max(sapply(all_contrasts, function(x) x$max_abs_delta_all))

summary_out <- list(
  pmcid = "PMC12089695",
  classification = if (tot_sig_flips > 0) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY",
  design = "~ group (COVID S-BSST1135 4 groups n=11..53; TCGA-BRCA 6 PAM50+Normal groups n=36..498; GSE95077 cell line n=3/group immune)",
  shrinkage_type = "apeglm",
  total_sig_flips_across_audited_contrasts = as.integer(tot_sig_flips),
  max_abs_delta_sig = max_d_sig,
  max_abs_delta_all = max_d_all,
  mirrorcheck_reciprocal_diagnostics = mirror_diagnostics,
  contrasts = all_contrasts
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(summary_out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("DONE PMC12089695 ->", summary_out$classification, "| total sig flips =", tot_sig_flips, "| max_d_sig =", max_d_sig, "\n")
