# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13560880)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13560880
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

# PMC13560880: Meli et al., Cell Reports (2026), DOI 10.1016/j.celrep.2026.117808
# "Distinct endogenous retroviruses are expressed in mutational subtypes of clear cell renal cell
#  carcinoma and are linked to improved clinical outcomes"
#
# Methods:
# - DESeq2 v1.36.0 + apeglm v1.18.0 on TCGA-KIRC (n=301 TEtranscripts gene+TE matrix; n=355 hervQuant ERVs)
# - Figure 2B explicitly reports "differential gene and TE expression" (padj <= 0.05, |log2FC| > 0)
#   and Methods state "Genes and TEs were considered significantly differentially expressed..."
# - Covariates in TCGA-KIRC model: sex, age (>=65 vs <65), tumor purity (binned in deciles starting
#   from <0.2), clinical stage (T1/T2 vs T3/T4), and mutational status (PBRM1, SETD2, BAP1, KDM5C LOF).
# - Note: TE subfamily counts (TEtranscripts) and ERV counts (hervQuant) require controlled-access
#   TCGA-KIRC FASTQ/BAM files (and Smith et al. 2018 hervQuant raw counts are not openly hosted).
#   Here we audit the EXACT TCGA-KIRC covariate design cell sizes (minReplicatesForReplace=7) and
#   replay the gene-level TCGA-KIRC DESeq2 + apeglm models using open GDC STAR counts (KIRC_clean.rds)
#   + open cBioPortal kirc_tcga_pan_can_atlas_2018 clinical/mutation data + open PanCanAtlas purity.

tcga_rds <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "KIRC_clean.rds")
purity_file <- file.path(Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds"), "TCGA_mastercalls.abs_tables_JSedit.fixed.txt")
data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13560880")
out_json <- file.path(data_dir, "replay_PMC13560880_out.json")

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# 1. Load KIRC counts (Primary Tumor 01)
obj <- readRDS(tcga_rds)
meta_rna <- obj$sample_meta
pt_mask <- meta_rna$sample_type_code == "01"
meta_pt <- meta_rna[pt_mask, ]
meta_pt <- meta_pt[!duplicated(meta_pt$patient_id), ]
cnt_pt <- obj$counts[, match(meta_pt$barcode_16, meta_rna$barcode_16), drop = FALSE]
colnames(cnt_pt) <- meta_pt$patient_id
rownames(cnt_pt) <- obj$gene_info$gene_id

# 2. Load cBioPortal clinical + sequenced samples + mutations
pat_clin <- fromJSON(file.path(data_dir, "kirc_patient_clinical.json"))
samp_clin <- fromJSON(file.path(data_dir, "kirc_sample_clinical.json"))
seq_samps <- fromJSON(file.path(data_dir, "kirc_sequenced_samples.json"))$sampleIds
seq_pts <- unique(substr(seq_samps, 1, 12))
muts <- fromJSON(file.path(data_dir, "kirc_4genes_mutations.json"))

pat_dt <- as.data.table(pat_clin)
pat_wide <- dcast(pat_dt[clinicalAttributeId %in% c("SEX", "AGE", "PATH_T_STAGE", "AJCC_PATHOLOGIC_TUMOR_STAGE", "SUBTYPE")],
                  patientId ~ clinicalAttributeId, value.var = "value", fun.aggregate = function(x) x[1])

# Load PanCanAtlas ABSOLUTE tumor purity
pur <- fread(purity_file)
pur[, patientId := substr(array, 1, 12)]
pur[, sample_code := substr(array, 14, 15)]
pur_pt <- pur[sample_code == "01" & !is.na(purity), .(purity = mean(as.numeric(purity), na.rm = TRUE)), by = patientId]

# Merge clinical + purity + sequenced + RNA-seq primary tumors
cov <- merge(pat_wide, pur_pt, by = "patientId", all = FALSE)
cov <- cov[patientId %in% intersect(seq_pts, colnames(cnt_pt))]

# Format covariates exactly per Methods:
# - sex: Male / Female
# - age: >=65 or <65
# - clinical stage: T1/T2 or T3/T4 (from PATH_T_STAGE; fallback AJCC_PATHOLOGIC_TUMOR_STAGE)
# - purity: binned in deciles starting from <0.2: <0.2, [0.2,0.3), ..., [0.9,1.0]
cov[, age_num := suppressWarnings(as.numeric(AGE))]
cov[, age_bin := ifelse(age_num >= 65, "ge65", "lt65")]
cov[, sex := ifelse(toupper(SEX) == "MALE", "Male", ifelse(toupper(SEX) == "FEMALE", "Female", NA_character_))]
cov[, stage_bin := fifelse(grepl("^T[12]", PATH_T_STAGE), "T1_T2",
                   fifelse(grepl("^T[34]", PATH_T_STAGE), "T3_T4", NA_character_))]
cov[, purity_decile := cut(purity,
                           breaks = c(-Inf, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, Inf),
                           labels = c("lt0.2", "0.2_0.3", "0.3_0.4", "0.4_0.5", "0.5_0.6",
                                      "0.6_0.7", "0.7_0.8", "0.8_0.9", "ge0.9"),
                           right = FALSE)]

cov <- cov[!is.na(sex) & !is.na(age_bin) & !is.na(stage_bin) & !is.na(purity_decile)]
cat(sprintf("Complete-case sequenced TCGA-KIRC cohort: n = %d (paper TEtranscripts n=301, hervQuant n=355)\n", nrow(cov)))

# LOF mutations (Frameshift, Nonsense, Splice_Site — exact LOF classes; plus note missense sensitivity)
lof_types <- c("Frame_Shift_Del", "Frame_Shift_Ins", "Nonsense_Mutation", "Splice_Site")
mut_dt <- data.table(
  patientId = muts$patientId,
  gene = muts$gene$hugoGeneSymbol,
  mtype = muts$mutationType
)

genes_to_test <- c("PBRM1", "SETD2", "BAP1", "KDM5C")
results_all <- list()

for (gname in genes_to_test) {
  cat(sprintf("\n========== %s (LOF mut vs WT) ==========\n", gname))
  lof_pts <- unique(mut_dt[gene == gname & mtype %in% lof_types, patientId])
  df_cov <- copy(cov)
  df_cov[, mut := factor(ifelse(patientId %in% lof_pts, "mut", "wt"), levels = c("wt", "mut"))]
  df_cov[, sex := factor(sex)]
  df_cov[, age_bin := factor(age_bin)]
  df_cov[, stage_bin := factor(stage_bin)]
  df_cov[, purity_decile := droplevels(factor(purity_decile))]

  # Inspect exact covariate cell sizes (DESeq2 minReplicatesForReplace = 7)
  cell_key <- interaction(df_cov$sex, df_cov$age_bin, df_cov$purity_decile, df_cov$stage_bin, df_cov$mut, drop = TRUE)
  cell_tab <- table(cell_key)
  cells_ge7 <- sum(cell_tab >= 7)
  samps_in_cells_ge7 <- sum(cell_tab[cell_tab >= 7])
  cat(sprintf("  n=%d (mut=%d, wt=%d) | unique cells=%d | max_cell_n=%d | cells>=7: %d (%d/%d samples replaceable)\n",
              nrow(df_cov), sum(df_cov$mut == "mut"), sum(df_cov$mut == "wt"),
              length(cell_tab), max(cell_tab), cells_ge7, samps_in_cells_ge7, nrow(df_cov)))

  sub_cnt <- cnt_pt[, df_cov$patientId, drop = FALSE]
  # Paper expression filter (TEtranscripts QC): expressed (>0) in >=50% of cohort & mean count >= 10
  keep <- (rowMeans(sub_cnt > 0) >= 0.5) & (rowMeans(sub_cnt) >= 10)
  sub_cnt <- sub_cnt[keep, , drop = FALSE]
  storage.mode(sub_cnt) <- "integer"

  coldata <- as.data.frame(df_cov[, .(sex, age_bin, purity_decile, stage_bin, mut)])
  rownames(coldata) <- df_cov$patientId

  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = coldata,
                                design = ~ sex + age_bin + purity_decile + stage_bin + mut)
  dds <- DESeq(dds, quiet = TRUE)

  coef_name <- "mut_mut_vs_wt"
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
    symbol = obj$gene_info$gene_name[match(rownames(dds), obj$gene_info$gene_id)],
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
    design_mat <- model.matrix(~ sex + age_bin + purity_decile + stage_bin + mut, data = coldata)
    v <- voom(dge, design_mat, plot = FALSE)
    fit <- eBayes(lmFit(v, design_mat))
    voom_lfc <- fit$coefficients[, "mutmut"]
    norm_cnt <- counts(dds, normalized = TRUE)

    mut_ids <- rownames(coldata)[coldata$mut == "mut"]
    wt_ids <- rownames(coldata)[coldata$mut == "wt"]

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, mut_ids], norm_cnt[g, wt_ids])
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

  cat(sprintf("  tested=%d, replaced=%d (mcol=%d), total_flips=%d, sig_flips=%d, sig_d>=1=%d, max_d_sig=%.4f, voom=%d/%d, wilcox=%d/%d\n",
              nrow(df), n_rep, n_rep_mcol, sum(df$flip), n_sig_flips, n_sig_d1, max_d_sig,
              voom_agree, n_sig_flips, wilcox_agree, n_sig_flips))

  results_all[[gname]] <- list(
    subtype = gname,
    n_total = nrow(df_cov),
    n_mut = sum(df_cov$mut == "mut"),
    n_wt = sum(df_cov$mut == "wt"),
    n_design_cells = length(cell_tab),
    max_cell_size = max(cell_tab),
    cells_ge_7 = cells_ge7,
    replaceable_samples = samps_in_cells_ge7,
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
    top_sig_flips = top_flips
  )
}

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(results_all, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\nWrote:", out_json, "\n")
