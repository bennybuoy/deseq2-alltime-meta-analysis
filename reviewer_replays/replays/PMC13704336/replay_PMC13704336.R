#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13704336)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13704336
# ---------------------------------------------------------------------------
# Standalone replay for PMC13704336 (Genes, 2026; DOI: 10.3390/genes17101177)
# Paper: "Two Transcriptomic Analyses Converge on a Five-Gene Core for Colorectal Cancer Discrimination: External Validation in Independent Tissue Cohorts"
# Cohort: External validation dataset from recount3: TCGA-COAD (503 Primary Tumor, 41 Solid Tissue Normal) +
#         TCGA-READ (166 Primary Tumor, 10 Solid Tissue Normal) + GTEx COLON (822 Non-Tumor) = 1,542 samples (669 Tumor, 873 Non-Tumor).
# Exact Methods (Sections 2.2, 2.7, 2.9):
#   - recount3::transform_counts() integer counts
#   - Low-count filter: rowSums(counts >= 10) >= 3
#   - Design: ~ Origin + Condition (Origin = GTEx / TCGA_COAD / TCGA_READ; Condition = NonTumor [ref] vs Tumor)
#   - DESeq2 1.46.0 + lfcShrink(..., coef = "Condition_Tumor_vs_NonTumor", type = "apeglm") (apeglm 1.28.0)
#   - Paper DEG cutoff: padj < 0.05 & |log2FC| >= 1.0

suppressPackageStartupMessages({
  library(recount3)
  library(SummarizedExperiment)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(BiocParallel)
  library(jsonlite)
})

t0 <- proc.time()
out_dir  <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13704336")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
rds_path <- file.path(out_dir, "recount3_coad_read_gtex_colon.rds")
out_json <- file.path(out_dir, "replay_result.json")

if (!file.exists(rds_path)) {
  hp <- available_projects()
  rse_coad <- create_rse(subset(hp, project == "COAD" & project_home == "data_sources/tcga"))
  rse_read <- create_rse(subset(hp, project == "READ" & project_home == "data_sources/tcga"))
  rse_gtex <- create_rse(subset(hp, project == "COLON" & project_home == "data_sources/gtex"))
  saveRDS(list(coad = rse_coad, read = rse_read, gtex = rse_gtex), rds_path)
}
rec <- readRDS(rds_path)
rse_coad <- rec$coad
rse_read <- rec$read
rse_gtex <- rec$gtex

# Subset TCGA-COAD and TCGA-READ to Primary Tumor + Solid Tissue Normal (matches paper's exact 669 tumor + 873 non-tumor = 1542)
keep_coad <- colData(rse_coad)$tcga.cgc_sample_sample_type %in% c("Primary Tumor", "Solid Tissue Normal")
keep_read <- colData(rse_read)$tcga.cgc_sample_sample_type %in% c("Primary Tumor", "Solid Tissue Normal")

rse_coad <- rse_coad[, keep_coad]
rse_read <- rse_read[, keep_read]

cnt_coad <- transform_counts(rse_coad)
cnt_read <- transform_counts(rse_read)
cnt_gtex <- transform_counts(rse_gtex)

stopifnot(identical(rownames(cnt_coad), rownames(cnt_read)))
stopifnot(identical(rownames(cnt_coad), rownames(cnt_gtex)))

cnt <- cbind(cnt_coad, cnt_read, cnt_gtex)
storage.mode(cnt) <- "integer"

cond_coad <- ifelse(colData(rse_coad)$tcga.cgc_sample_sample_type == "Primary Tumor", "Tumor", "NonTumor")
cond_read <- ifelse(colData(rse_read)$tcga.cgc_sample_sample_type == "Primary Tumor", "Tumor", "NonTumor")
cond_gtex <- rep("NonTumor", ncol(rse_gtex))

meta <- data.frame(
  sample_id = colnames(cnt),
  Origin = factor(c(rep("TCGA_COAD", ncol(cnt_coad)),
                    rep("TCGA_READ", ncol(cnt_read)),
                    rep("GTEx", ncol(cnt_gtex))),
                  levels = c("GTEx", "TCGA_COAD", "TCGA_READ")),
  Condition = factor(c(cond_coad, cond_read, cond_gtex),
                     levels = c("NonTumor", "Tumor")),
  stringsAsFactors = FALSE
)
rownames(meta) <- colnames(cnt)

cat(sprintf("PMC13704336 recount3 cohort assembled: %d genes x %d samples (Tumor=%d, NonTumor=%d)\n",
            nrow(cnt), ncol(cnt), sum(meta$Condition == "Tumor"), sum(meta$Condition == "NonTumor")))
print(table(meta$Origin, meta$Condition))
stopifnot(ncol(cnt) == 1542L, sum(meta$Condition == "Tumor") == 669L, sum(meta$Condition == "NonTumor") == 873L)

rd <- as.data.frame(rowData(rse_coad))
# Exact Methods filter: "Genes without at least 10 counts in at least three samples were removed."
keep_gene <- rowSums(cnt >= 10L) >= 3L
cnt_f <- cnt[keep_gene, , drop = FALSE]
rd_f  <- rd[match(rownames(cnt_f), rownames(rd)), , drop = FALSE]
cat(sprintf("Genes after filter (counts>=10 in >=3 samples): %d of %d\n", nrow(cnt_f), nrow(cnt)))

BPPARAM <- MulticoreParam(workers = 2)
dds <- DESeqDataSetFromMatrix(countData = cnt_f, colData = meta, design = ~ Origin + Condition)
dds <- DESeq(dds, parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE)

coef_name <- "Condition_Tumor_vs_NonTumor"
res_wald <- results(dds, name = coef_name)
res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm",
                                       parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE))

dds_rep <- dds
if ("replaceCounts" %in% assayNames(dds_rep)) {
  counts(dds_rep) <- counts(dds, replaced = TRUE)
}
res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm",
                                       parallel = TRUE, BPPARAM = BPPARAM, quiet = TRUE))

stopifnot(identical(res_bug$padj, res_fix$padj))

# Independent comparator 1: limma-voom with exact same design (~ Origin + Condition)
mm <- model.matrix(~ Origin + Condition, data = meta)
dge <- calcNormFactors(DGEList(counts = counts(dds)))
v <- voom(dge, mm, plot = FALSE)
fit <- eBayes(lmFit(v, mm))
voom_tt <- topTable(fit, coef = "ConditionTumor", number = Inf, sort.by = "none")

# Independent comparator 2: Wilcoxon AUC on DESeq2 normalized counts
# Compute BOTH within-TCGA (COAD+READ Tumor vs Normal, where Condition is directly identified) and overall (Tumor vs NonTumor)
norm_cnt <- counts(dds, normalized = TRUE)
idx_pos_all  <- which(meta$Condition == "Tumor")
idx_neg_all  <- which(meta$Condition == "NonTumor")
idx_pos_tcga <- which(meta$Origin %in% c("TCGA_COAD", "TCGA_READ") & meta$Condition == "Tumor")
idx_neg_tcga <- which(meta$Origin %in% c("TCGA_COAD", "TCGA_READ") & meta$Condition == "NonTumor")

calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

raw_c <- counts(dds, replaced = FALSE)
rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

gname <- if ("gene_name" %in% colnames(rd_f)) as.character(rd_f$gene_name) else rownames(dds)
gtype <- if ("gene_type" %in% colnames(rd_f)) as.character(rd_f$gene_type) else NA_character_

df <- data.frame(
  gene_id   = rownames(dds),
  gene_name = gname,
  gene_type = gtype,
  baseMean  = res_wald$baseMean,
  mle_lfc   = res_wald$log2FoldChange,
  buggy_lfc = res_bug$log2FoldChange,
  fixed_lfc = res_fix$log2FoldChange,
  pvalue    = res_wald$pvalue,
  padj      = res_wald$padj,
  is_replaced = is_rep,
  voom_lfc  = voom_tt[rownames(dds), "logFC"],
  voom_padj = voom_tt[rownames(dds), "adj.P.Val"],
  stringsAsFactors = FALSE
)
df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
df$abs_delta <- abs(df$delta_lfc)
df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
df$sig05     <- df$tested & df$padj < 0.05
df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
df$sig_flip  <- df$sig05 & df$sign_flip
df$deg_bug   <- df$sig05 & abs(df$buggy_lfc) >= 1.0
df$deg_fix   <- df$sig05 & abs(df$fixed_lfc) >= 1.0

n_genes_tested   <- sum(df$tested)
n_sig05          <- sum(df$sig05)
n_replaced       <- sum(df$is_replaced)
n_total_flips    <- sum(df$sign_flip)
n_sig_flips      <- sum(df$sig_flip)
n_sig_delta_ge_1 <- sum(df$sig05 & df$abs_delta >= 1.0)
max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

add_details <- function(sub_df) {
  if (nrow(sub_df) == 0) return(sub_df)
  sub_df$wilcox_auc_tcga <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos_tcga, idx_neg_tcga))
  sub_df$wilcox_auc_all  <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_cnt[g, ], idx_pos_all, idx_neg_all))
  sub_df$voom_agrees_fixed        <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
  sub_df$wilcox_tcga_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc_tcga > 0.5, sub_df$wilcox_auc_tcga < 0.5)
  sub_df$wilcox_all_agrees_fixed  <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc_all > 0.5, sub_df$wilcox_auc_all < 0.5)
  sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
  sub_df$direction_label <- sprintf("buggy=%.3f (❌) vs fixed=%.3f (✅)", sub_df$buggy_lfc, sub_df$fixed_lfc)
  sub_df
}

sig_flips_df <- df[df$sig_flip, , drop = FALSE]
sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
sig_flips_df <- add_details(sig_flips_df)

voom_agree_n        <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
wilcox_tcga_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_tcga_agrees_fixed, na.rm = TRUE) else 0L
wilcox_all_agree_n  <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_all_agrees_fixed, na.rm = TRUE) else 0L

# Cross-check convergent core + Route A 26 candidates + Route B 10/10 stable genes
core_genes <- c("TRIP13", "CEMIP", "PUS7", "RPGRIP1L", "SLC22A3")
paper_genes <- unique(c(
  core_genes,
  "RFC3","PMAIP1","ATAD2","CHEK1","CAD","CDK4","CDK2","XPOT","MCM6","CBX3","NUP107","UTP20","CBFB","IPO7",
  "NOP58","DKC1","DDX10","CEP72","SLC6A6","SLC39A10","OSBPL3",
  "AJUBA","ARNTL2","BMAL2","ETV4","PPM1H","ATP11A","CDH3","DDIAS","GTF2IRD1","IFT56","TTC26",
  "LRP8","MTHFD1L","NFE2L3","SPTBN2","TGFBI","TNFSF15"
))
paper_sub <- add_details(df[df$gene_name %in% paper_genes, , drop = FALSE])
paper_sub <- paper_sub[order(-paper_sub$abs_delta), , drop = FALSE]
core_sub  <- paper_sub[paper_sub$gene_name %in% core_genes, , drop = FALSE]

classification <- if (n_replaced == 0L) {
  "REPLAYED_ZERO_REPLACED"
} else if (n_sig_flips > 0L) {
  "REPLAYED_SIG_FLIP"
} else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
  "REPLAYED_SHIFT_ONLY"
} else {
  "REPLAYED_NEARMISS"
}

cat(sprintf("\n=== PMC13704336 SUMMARY ===\n"))
cat(sprintf("Classification: %s\n", classification))
cat(sprintf("n_replaceable_samples=%d | n_genes_tested=%d | n_sig05=%d | n_replaced=%d\n",
            sum(dds$replaceable), n_genes_tested, n_sig05, n_replaced))
cat(sprintf("n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f | max_abs_delta_all=%.4f\n",
            n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig, max_abs_delta_all))
cat(sprintf("limma-voom agrees: %d/%d | Wilcoxon AUC (within-TCGA) agrees: %d/%d | Wilcoxon AUC (overall) agrees: %d/%d\n",
            voom_agree_n, n_sig_flips, wilcox_tcga_agree_n, n_sig_flips, wilcox_all_agree_n, n_sig_flips))
cat(sprintf("Paper DEG cutoff (padj<0.05 & |lfc|>=1.0): buggy=%d, fixed=%d, only_buggy=%d, only_fixed=%d\n",
            sum(df$deg_bug), sum(df$deg_fix), sum(df$deg_bug & !df$deg_fix), sum(!df$deg_bug & df$deg_fix)))

cat("\n5-gene convergent core check:\n")
print(core_sub[, c("gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","is_replaced","voom_lfc","wilcox_auc_tcga","n_samples_replaced")])

if (nrow(sig_flips_df) > 0) {
  cat("\nTop 15 sig flips:\n")
  print(head(sig_flips_df[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc_tcga","voom_agrees_fixed","wilcox_tcga_agrees_fixed","n_samples_replaced")], 15))
}

out_obj <- list(
  pmcid = "PMC13704336",
  doi = "10.3390/genes17101177",
  classification = classification,
  dataset = rds_path,
  design = "~ Origin + Condition (TCGA-COAD + TCGA-READ + GTEx COLON via recount3)",
  filter = "rowSums(counts >= 10) >= 3",
  shrinkage_type = "apeglm",
  n_samples = ncol(cnt_f),
  group_sizes = list(
    TCGA_COAD_Tumor = sum(meta$Origin == "TCGA_COAD" & meta$Condition == "Tumor"),
    TCGA_COAD_NonTumor = sum(meta$Origin == "TCGA_COAD" & meta$Condition == "NonTumor"),
    TCGA_READ_Tumor = sum(meta$Origin == "TCGA_READ" & meta$Condition == "Tumor"),
    TCGA_READ_NonTumor = sum(meta$Origin == "TCGA_READ" & meta$Condition == "NonTumor"),
    GTEx_NonTumor = sum(meta$Origin == "GTEx" & meta$Condition == "NonTumor"),
    Total_Tumor = sum(meta$Condition == "Tumor"),
    Total_NonTumor = sum(meta$Condition == "NonTumor")
  ),
  n_replaceable_samples = as.integer(sum(dds$replaceable)),
  n_genes_input = as.integer(nrow(cnt_f)),
  n_genes_tested = as.integer(n_genes_tested),
  n_sig05 = as.integer(n_sig05),
  n_replaced = as.integer(n_replaced),
  n_total_flips = as.integer(n_total_flips),
  n_sig_flips = as.integer(n_sig_flips),
  n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
  max_abs_delta_sig = round(max_abs_delta_sig, 6),
  max_abs_delta_all = round(max_abs_delta_all, 6),
  limma_voom_agree_sig_flips = sprintf("%d/%d", voom_agree_n, n_sig_flips),
  wilcoxon_auc_agree_sig_flips_within_tcga = sprintf("%d/%d", wilcox_tcga_agree_n, n_sig_flips),
  wilcoxon_auc_agree_sig_flips_overall = sprintf("%d/%d", wilcox_all_agree_n, n_sig_flips),
  paper_cutoff_check = list(
    cutoff = "padj < 0.05 & |log2FC| >= 1.0",
    n_deg_buggy = as.integer(sum(df$deg_bug)),
    n_deg_fixed = as.integer(sum(df$deg_fix)),
    n_only_buggy = as.integer(sum(df$deg_bug & !df$deg_fix)),
    n_only_fixed = as.integer(sum(!df$deg_bug & df$deg_fix)),
    n_sign_flips_at_cutoff = as.integer(sum(df$sig_flip & (df$deg_bug | df$deg_fix)))
  ),
  convergent_core_check = core_sub[, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","is_replaced","sig_flip","voom_lfc","wilcox_auc_tcga","wilcox_auc_all","n_samples_replaced","direction_label")],
  paper_candidates_affected = paper_sub[paper_sub$is_replaced | paper_sub$abs_delta >= 0.05, c("gene_id","gene_name","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","is_replaced","sig_flip","voom_lfc","wilcox_auc_tcga","n_samples_replaced","direction_label")],
  top_sig_flips = head(sig_flips_df[, c("gene_id","gene_name","gene_type","padj","buggy_lfc","fixed_lfc","mle_lfc","abs_delta","voom_lfc","wilcox_auc_tcga","wilcox_auc_all","voom_agrees_fixed","wilcox_tcga_agrees_fixed","wilcox_all_agrees_fixed","n_samples_replaced","direction_label")], 25),
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("DONE PMC13704336 ->", classification, "| Wrote:", out_json, "\n")
