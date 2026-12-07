# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13502177)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13502177
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

# PMC13502177: Huang et al., JCI Insight (2026), DOI 10.1172/jci.insight.192686
# "A tailored in vivo CRISPR screen identifies BAP1 as a potent tumor suppressor of sarcoma"
#
# Methods ("Total RNA sequencing and analysis"):
# - Human UPS RNA-seq from TCGA-SARC vs controls from GTEx (esophagus muscularis + cultured fibroblasts)
#   (used in Figure 4D hallmark GSEA comparison with mouse PB CRISPR tumors).
# - Mouse sarcoma RNA-seq (PB CRISPR n=10, PRB Cre/CRISPR n=7, PR Cre n=5, normal muscle n=5) deposited
#   as raw FASTQs only in SRA BioProject PRJNA1212052 (no linked GEO accession or open count matrix).
# - Both analyses use the DESeq2 + apeglm workflow (Huang et al. 2020, ref 3).
#
# Here we replay the open human TCGA-SARC (UPS, ONCOTREE_CODE == "MFH") vs GTEx v8
# (Esophagus - Muscularis + Cells - Cultured fibroblasts) DESeq2 + apeglm analysis
# (primary: combined GTEx controls; sensitivity: Esophagus - Muscularis alone).

sarc_rds <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "SARC_clean.rds")
data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13502177")
out_json <- file.path(data_dir, "replay_PMC13502177_out.json")

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 1. Load TCGA-SARC UPS samples (from cBioPortal sarc_tcga_pan_can_atlas_2018 ONCOTREE_CODE == "MFH")
sarc_obj <- readRDS(sarc_rds)
sarc_clin <- as.data.table(fromJSON(file.path(data_dir, "cbioportal_sarc_sample_clinical.json")))
ups_pts <- unique(sarc_clin[clinicalAttributeId == "ONCOTREE_CODE" & value == "MFH", patientId])

meta_s <- sarc_obj$sample_meta
meta_ups <- meta_s[meta_s$sample_type_code == "01" & meta_s$patient_id %in% ups_pts, ]
meta_ups <- meta_ups[!duplicated(meta_ups$patient_id), ]
cnt_ups <- sarc_obj$counts[, match(meta_ups$barcode_16, meta_s$barcode_16), drop = FALSE]
colnames(cnt_ups) <- meta_ups$patient_id
ens_sarc <- sub("\\..*$", "", sarc_obj$gene_info$gene_id)
keep_s <- !duplicated(ens_sarc)
cnt_ups <- cnt_ups[keep_s, , drop = FALSE]
rownames(cnt_ups) <- ens_sarc[keep_s]
sym_map <- setNames(sarc_obj$gene_info$gene_name[keep_s], ens_sarc[keep_s])

cat(sprintf("TCGA-SARC UPS primary tumors matched: n = %d\n", ncol(cnt_ups)))

# 2. Load GTEx v8 open gene read counts: Esophagus - Muscularis & Cells - Cultured fibroblasts
load_gtex <- function(path) {
  dt <- fread(path, skip = 2)
  ens <- sub("\\..*$", "", dt$Name)
  keep <- !duplicated(ens)
  mat <- as.matrix(dt[keep, -(1:3), with = FALSE])
  rownames(mat) <- ens[keep]
  storage.mode(mat) <- "integer"
  mat
}

cat("Loading GTEx v8 Esophagus - Muscularis...\n")
gtex_eso <- load_gtex(file.path(data_dir, "gtex_v8_esophagus_muscularis.gct.gz"))
cat(sprintf("  GTEx Esophagus Muscularis: %d genes x %d samples\n", nrow(gtex_eso), ncol(gtex_eso)))

cat("Loading GTEx v8 Cells - Cultured fibroblasts...\n")
gtex_fib <- load_gtex(file.path(data_dir, "gtex_v8_cells_cultured_fibroblasts.gct.gz"))
cat(sprintf("  GTEx Cultured Fibroblasts: %d genes x %d samples\n", nrow(gtex_fib), ncol(gtex_fib)))

common_genes <- Reduce(intersect, list(rownames(cnt_ups), rownames(gtex_eso), rownames(gtex_fib)))
cat(sprintf("Common Ensembl genes across TCGA-SARC + GTEx v8: %d\n", length(common_genes)))

run_contrast <- function(name, cnt_ctrl, cnt_case) {
  cat(sprintf("\n========== %s (case=%d vs ctrl=%d) ==========\n", name, ncol(cnt_case), ncol(cnt_ctrl)))
  sub_cnt <- cbind(cnt_ctrl[common_genes, , drop = FALSE], cnt_case[common_genes, , drop = FALSE])
  # Standard DESeq2 low-count filter: >=10 reads in at least 10 samples (<= smallest group size)
  keep <- rowSums(sub_cnt >= 10) >= 10
  sub_cnt <- sub_cnt[keep, , drop = FALSE]
  storage.mode(sub_cnt) <- "integer"

  cond <- factor(c(rep("control", ncol(cnt_ctrl)), rep("UPS", ncol(cnt_case))),
                 levels = c("control", "UPS"))
  coldata <- data.frame(condition = cond, row.names = colnames(sub_cnt))

  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "condition_UPS_vs_control"
  res_wald <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  n_rep <- if (has_rep) sum(rowSums(counts(dds, replaced = TRUE) != counts(dds)) > 0) else 0L
  n_rep_mcol <- sum(mcols(dds)$replace, na.rm = TRUE)

  df <- data.frame(
    gene = rownames(dds),
    symbol = unname(sym_map[rownames(dds)]),
    baseMean = res_bug$baseMean,
    wald_lfc = res_wald$log2FoldChange,
    bug_lfc = res_bug$log2FoldChange,
    fix_lfc = res_fix$log2FoldChange,
    pvalue = res_bug$pvalue,
    padj = res_bug$padj,
    stringsAsFactors = FALSE
  )
  df$delta <- df$fix_lfc - df$bug_lfc
  df$abs_delta <- abs(df$delta)
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) &
             (sign(df$bug_lfc) != sign(df$fix_lfc)) &
             (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05

  sig_flips <- df[df$sig & df$flip, ]
  voom_agree <- 0L
  wilcox_agree <- 0L
  top_flips <- list()

  if (nrow(sig_flips) > 0) {
    dge <- DGEList(counts = sub_cnt)
    dge <- calcNormFactors(dge)
    design_mat <- model.matrix(~ cond)
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    voom_lfc <- fit$coefficients[, 2]
    norm_cnt <- counts(dds, normalized = TRUE)

    case_ids <- colnames(cnt_case)
    ctrl_ids <- colnames(cnt_ctrl)

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, case_ids], norm_cnt[g, ctrl_ids])
      fix_sign <- sign(sig_flips$fix_lfc[i])
      if (!is.na(vl) && sign(vl) == fix_sign) voom_agree <- voom_agree + 1L
      if (!is.na(auc) && sign(auc - 0.5) == fix_sign) wilcox_agree <- wilcox_agree + 1L
      if (i <= 15) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          symbol = sig_flips$symbol[i],
          bug_lfc = round(sig_flips$bug_lfc[i], 4),
          fix_lfc = round(sig_flips$fix_lfc[i], 4),
          abs_delta = round(sig_flips$abs_delta[i], 4),
          wald_lfc = round(sig_flips$wald_lfc[i], 4),
          padj = sig_flips$padj[i],
          voom_lfc = round(vl, 4),
          wilcox_auc = round(auc, 4)
        )
      }
    }
  }

  sig_df <- df[df$sig, ]
  n_sig_flips <- nrow(sig_flips)
  n_sig_d1 <- sum(sig_df$abs_delta >= 1, na.rm = TRUE)
  max_d_sig <- if (nrow(sig_df) > 0) max(sig_df$abs_delta, na.rm = TRUE) else 0
  max_d_all <- max(df$abs_delta, na.rm = TRUE)

  # Check PLK1 & BAP1 explicitly
  key_genes <- df[df$symbol %in% c("PLK1", "BAP1"), ]

  cat(sprintf("  tested=%d, replaced=%d (mcol=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
              nrow(df), n_rep, n_rep_mcol, sum(df$flip), n_sig_flips, n_sig_d1, max_d_sig,
              voom_agree, n_sig_flips, wilcox_agree, n_sig_flips))

  list(
    contrast = name,
    n_ups = ncol(cnt_case),
    n_control = ncol(cnt_ctrl),
    n_genes_tested = nrow(df),
    n_replaced = n_rep,
    n_replaced_mcol = n_rep_mcol,
    n_total_flips = sum(df$flip),
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_d1,
    max_abs_delta_sig = round(max_d_sig, 4),
    max_abs_delta_all = round(max_d_all, 4),
    voom_agree = voom_agree,
    voom_agree_str = paste0(voom_agree, "/", n_sig_flips),
    wilcox_agree = wilcox_agree,
    wilcox_agree_str = paste0(wilcox_agree, "/", n_sig_flips),
    key_genes = key_genes,
    top_sig_flips = top_flips
  )
}

res_combined <- run_contrast("TCGA_SARC_UPS_vs_GTEx_EsoMusc_plus_Fibroblasts",
                             cbind(gtex_eso[common_genes, ], gtex_fib[common_genes, ]),
                             cnt_ups)
res_eso_only <- run_contrast("TCGA_SARC_UPS_vs_GTEx_EsoMusc_only",
                             gtex_eso[common_genes, ],
                             cnt_ups)

out <- list(
  primary_UPS_vs_GTEx_EsoMusc_plus_Fibroblasts = res_combined,
  sensitivity_UPS_vs_GTEx_EsoMusc_only = res_eso_only
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_json, "\n")
