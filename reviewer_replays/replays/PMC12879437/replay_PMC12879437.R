#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12879437)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12879437
# ---------------------------------------------------------------------------
# Standalone replay for PMC12879437 (Journal of Animal Science and Biotechnology, 2026; DOI: 10.1186/s40104-025-01334-2)
# Paper: "Genomic analysis reveals convergent signatures of selection for milk traits in sheep and goats"
# Data source: Additional file 1 (40104_2025_1334_MOESM1_ESM.xlsx) Tables S12, S13, S15, S16, S17, S18, S20
#   - Goat mammary RNA-seq: n = 42 across 4 lactation phases (peak_lactation=12, dry_period=12, early_lactation=10, late_lactation=8)
#     Design: ~ phase; 3 published contrasts: dry_period vs peak_lactation (S15), early vs late (S16), early vs peak (S17)
#   - Sheep mammary RNA-seq: n = 48 across 2 breed types (dairy=36, non-dairy=12)
#     Design: ~ type; 1 published contrast: dairy vs non-dairy (S20)
# Shrinkage: DESeq2 (paper v1.40.2, replay v1.46.0) + lfcShrink(type = "apeglm")
# Paper pre-filter: protein-coding genes with rowSums(counts(dds0) >= 10) >= (0.5 * ncol(dds0))
# Paper DEG cutoff: |log2FC| > 1 & Padj < 0.05

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()
data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12879437")
out_json <- file.path(data_dir, "replay_result.json")

# ---------------------------------------------------------------------------
# 1. Load metadata from Table S12
# ---------------------------------------------------------------------------
s12_lines <- readLines(file.path(data_dir, "Table_S12_metadata.tsv"))
s12_split <- strsplit(s12_lines[-c(1, 2)], "\t")

goat_meta <- do.call(rbind, lapply(s12_split, function(x) {
  if (length(x) >= 7 && nzchar(x[2])) {
    data.frame(sra = x[2], id = x[3], phase = x[4], breed = x[5], type = x[6], project = x[7], stringsAsFactors = FALSE)
  } else NULL
}))
rownames(goat_meta) <- goat_meta$id

sheep_meta <- do.call(rbind, lapply(s12_split, function(x) {
  if (length(x) >= 17 && nzchar(x[11])) {
    data.frame(sra = x[11], id = x[12], days = x[13], phase = x[14], breed = x[15], type = x[16], project = x[17], stringsAsFactors = FALSE)
  } else NULL
}))
rownames(sheep_meta) <- sheep_meta$id

cat(sprintf("Loaded Table S12: Goat n=%d | Sheep n=%d\n", nrow(goat_meta), nrow(sheep_meta)))
cat("Goat phase sizes:\n"); print(table(goat_meta$phase))
cat("Sheep type sizes:\n"); print(table(sheep_meta$type))

# ---------------------------------------------------------------------------
# Helper: Wilcoxon AUC (P(X_pos > X_neg) + 0.5*P(tie))
# ---------------------------------------------------------------------------
calc_wilcox_auc <- function(vals, p_idx, n_idx) {
  x <- vals[p_idx]; y <- vals[n_idx]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

# ---------------------------------------------------------------------------
# Helper: Audit one contrast against published DESeq2 + apeglm table
# ---------------------------------------------------------------------------
audit_contrast <- function(label, dds, coef_name, pos_idx, neg_idx, voom_lfc_vec, voom_padj_vec,
                           pub_df, paper_genes = c("CLASP1", "PDS5B", "ZNF831", "CCDC73")) {
  cat(sprintf("\n================ %s (%s) ================\n", label, coef_name))
  res_wald <- results(dds, name = coef_name)
  res_bug  <- suppressWarnings(lfcShrink(dds, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- suppressWarnings(lfcShrink(dds_rep, coef = coef_name, res = res_wald, type = "apeglm", quiet = TRUE))

  stopifnot(identical(res_bug$padj, res_fix$padj))

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if ("replaceCounts" %in% assayNames(dds)) counts(dds, replaced = TRUE) else raw_c
  norm_c <- counts(dds, normalized = TRUE)
  is_rep <- if ("replace" %in% colnames(mcols(dds))) !is.na(mcols(dds)$replace) & mcols(dds)$replace else rep(FALSE, nrow(dds))

  # Match published table (on unique gene names to avoid Excel-date duplicates like 45717/45718)
  dup_pub <- unique(pub_df$Gene[duplicated(pub_df$Gene)])
  pub_lfc_vec <- rep(NA_real_, nrow(dds))
  pub_padj_vec <- rep(NA_real_, nrow(dds))
  pub_bm_vec <- rep(NA_real_, nrow(dds))
  orig_gene <- mcols(dds)$orig_gene_id
  is_uniq <- !(orig_gene %in% dup_pub)
  m_pub <- match(orig_gene[is_uniq], pub_df$Gene)
  pub_lfc_vec[is_uniq]  <- as.numeric(pub_df$log2FoldChange[m_pub])
  pub_padj_vec[is_uniq] <- as.numeric(pub_df$Padj[m_pub])
  pub_bm_vec[is_uniq]   <- as.numeric(pub_df$baseMean[m_pub])

  df <- data.frame(
    gene_id      = rownames(dds),
    orig_gene_id = orig_gene,
    baseMean     = res_wald$baseMean,
    pub_baseMean = pub_bm_vec,
    pub_lfc      = pub_lfc_vec,
    pub_padj     = pub_padj_vec,
    mle_lfc      = res_wald$log2FoldChange,
    buggy_lfc    = res_bug$log2FoldChange,
    fixed_lfc    = res_fix$log2FoldChange,
    pvalue       = res_wald$pvalue,
    padj         = res_wald$padj,
    is_replaced  = is_rep,
    voom_lfc     = voom_lfc_vec[rownames(dds)],
    voom_padj    = voom_padj_vec[rownames(dds)],
    stringsAsFactors = FALSE
  )
  df$delta_lfc <- df$fixed_lfc - df$buggy_lfc
  df$abs_delta <- abs(df$delta_lfc)
  df$tested    <- !is.na(df$padj) & !is.na(df$buggy_lfc) & !is.na(df$fixed_lfc)
  df$sig05     <- df$tested & (df$padj < 0.05)
  df$sign_flip <- df$tested & (df$buggy_lfc * df$fixed_lfc < 0)
  df$sig_flip  <- df$sig05 & df$sign_flip
  df$deg_bug   <- df$sig05 & (abs(df$buggy_lfc) > 1.0)
  df$deg_fix   <- df$sig05 & (abs(df$fixed_lfc) > 1.0)

  # Published table match diagnostics
  valid_pub <- !is.na(df$pub_lfc) & df$tested
  pub_match <- list(
    n_unique_matched = as.integer(sum(valid_pub)),
    max_abs_baseMean_diff = round(max(abs(df$pub_baseMean[valid_pub] - df$baseMean[valid_pub]), na.rm = TRUE), 8),
    max_abs_padj_diff = round(max(abs(df$pub_padj[valid_pub] - df$padj[valid_pub]), na.rm = TRUE), 8),
    max_abs_pub_vs_buggy_lfc = round(max(abs(df$pub_lfc[valid_pub] - df$buggy_lfc[valid_pub]), na.rm = TRUE), 8),
    max_abs_pub_vs_fixed_lfc = round(max(abs(df$pub_lfc[valid_pub] - df$fixed_lfc[valid_pub]), na.rm = TRUE), 8),
    cor_pub_buggy = round(cor(df$pub_lfc[valid_pub], df$buggy_lfc[valid_pub], use = "complete.obs"), 8),
    cor_pub_fixed = round(cor(df$pub_lfc[valid_pub], df$fixed_lfc[valid_pub], use = "complete.obs"), 8),
    published_matches_buggy = isTRUE(max(abs(df$pub_lfc[valid_pub] - df$buggy_lfc[valid_pub]), na.rm = TRUE) < 1e-3)
  )

  n_genes_tested    <- sum(df$tested)
  n_sig05           <- sum(df$sig05)
  n_replaced        <- sum(df$is_replaced)
  n_total_flips     <- sum(df$sign_flip)
  n_sig_flips       <- sum(df$sig_flip)
  n_sig_delta_ge_1  <- sum(df$sig05 & df$abs_delta >= 1.0)
  max_abs_delta_sig <- if (any(df$sig05)) max(df$abs_delta[df$sig05], na.rm = TRUE) else 0
  max_abs_delta_all <- if (any(df$tested)) max(df$abs_delta[df$tested], na.rm = TRUE) else 0

  add_details <- function(sub_df) {
    if (nrow(sub_df) == 0) return(sub_df)
    sub_df$wilcox_auc <- sapply(sub_df$gene_id, function(g) calc_wilcox_auc(norm_c[g, ], pos_idx, neg_idx))
    sub_df$voom_agrees_fixed <- sign(sub_df$voom_lfc) == sign(sub_df$fixed_lfc)
    sub_df$wilcox_agrees_fixed <- ifelse(sub_df$fixed_lfc > 0, sub_df$wilcox_auc > 0.5, sub_df$wilcox_auc < 0.5)
    sub_df$n_samples_replaced <- sapply(sub_df$gene_id, function(g) sum(raw_c[g, ] != rep_c[g, ]))
    sub_df$replaced_samples <- sapply(sub_df$gene_id, function(g) {
      idx <- which(raw_c[g, ] != rep_c[g, ])
      if (length(idx) == 0) return("")
      paste(sprintf("%s:%d->%d", colnames(raw_c)[idx], raw_c[g, idx], rep_c[g, idx]), collapse = "; ")
    })
    sub_df$pub_matches_buggy_gene <- ifelse(!is.na(sub_df$pub_lfc), abs(sub_df$pub_lfc - sub_df$buggy_lfc) < 1e-3, NA)
    sub_df
  }

  sig_flips_df <- df[df$sig_flip, , drop = FALSE]
  sig_flips_df <- sig_flips_df[order(-sig_flips_df$abs_delta), , drop = FALSE]
  sig_flips_df <- add_details(sig_flips_df)

  sig_shift_df <- df[df$sig05 & df$abs_delta >= 1.0, , drop = FALSE]
  sig_shift_df <- sig_shift_df[order(-sig_shift_df$abs_delta), , drop = FALSE]
  sig_shift_df <- add_details(sig_shift_df)

  voom_agree_n   <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  wilcox_agree_n <- if (nrow(sig_flips_df) > 0) sum(sig_flips_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L

  paper_sub <- df[df$orig_gene_id %in% paper_genes, , drop = FALSE]
  paper_sub <- add_details(paper_sub)

  cat(sprintf("Published match: n=%d | max|baseMean|=%.2e | max|padj|=%.2e | max|pub-bug|=%.2e | max|pub-fix|=%.4f | cor_bug=%.8f\n",
              pub_match$n_unique_matched, pub_match$max_abs_baseMean_diff, pub_match$max_abs_padj_diff,
              pub_match$max_abs_pub_vs_buggy_lfc, pub_match$max_abs_pub_vs_fixed_lfc, pub_match$cor_pub_buggy))
  cat(sprintf("n_genes_tested=%d | n_sig05=%d | n_replaced=%d | n_total_flips=%d | n_sig_flips=%d | n_sig_delta_ge_1=%d | max_abs_delta_sig=%.4f\n",
              n_genes_tested, n_sig05, n_replaced, n_total_flips, n_sig_flips, n_sig_delta_ge_1, max_abs_delta_sig))
  cat(sprintf("limma-voom agrees fixed (sig_flips): %d/%d | Wilcoxon AUC agrees fixed (sig_flips): %d/%d\n",
              voom_agree_n, n_sig_flips, wilcox_agree_n, n_sig_flips))
  cat(sprintf("Paper cutoff (|LFC|>1 & Padj<0.05): deg_bug=%d | deg_fix=%d | only_bug=%d | only_fix=%d | sig_flips_at_cutoff=%d\n",
              sum(df$deg_bug), sum(df$deg_fix), sum(df$deg_bug & !df$deg_fix), sum(!df$deg_bug & df$deg_fix),
              sum(df$sig_flip & (df$deg_bug | df$deg_fix))))

  if (nrow(sig_flips_df) > 0) {
    cat("Significant sign flips (padj < 0.05):\n")
    print(sig_flips_df[, c("gene_id","pub_lfc","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced","replaced_samples")])
    write.table(sig_flips_df, file.path(data_dir, paste0("sig_flips_", label, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
  }

  cat("Headline convergent selection genes:\n")
  print(paper_sub[, c("gene_id","pub_lfc","buggy_lfc","fixed_lfc","padj","is_replaced","abs_delta","voom_lfc","wilcox_auc")])

  cls <- if (n_replaced == 0L) {
    "REPLAYED_ZERO_REPLACED"
  } else if (n_sig_flips > 0L) {
    "REPLAYED_SIG_FLIP"
  } else if (n_sig_delta_ge_1 > 0L || max_abs_delta_sig >= 0.5) {
    "REPLAYED_SHIFT_ONLY"
  } else {
    "REPLAYED_NEARMISS"
  }

  list(
    contrast = label,
    coef_name = coef_name,
    classification = cls,
    n_samples_total = ncol(dds),
    n_pos_group = length(pos_idx),
    n_neg_group = length(neg_idx),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(dds)),
    n_genes_tested = as.integer(n_genes_tested),
    n_sig05 = as.integer(n_sig05),
    n_replaced = as.integer(n_replaced),
    n_total_flips = as.integer(n_total_flips),
    n_sig_flips = as.integer(n_sig_flips),
    n_sig_delta_ge_1 = as.integer(n_sig_delta_ge_1),
    max_abs_delta_sig = round(max_abs_delta_sig, 6),
    max_abs_delta_all = round(max_abs_delta_all, 6),
    limma_voom_agree_sig_flips = sprintf("%d/%d", voom_agree_n, n_sig_flips),
    wilcoxon_auc_agree_sig_flips = sprintf("%d/%d", wilcox_agree_n, n_sig_flips),
    published_table_match = pub_match,
    paper_cutoff_check = list(
      cutoff = "Padj < 0.05 & |log2FC| > 1.0",
      n_deg_buggy = as.integer(sum(df$deg_bug)),
      n_deg_fixed = as.integer(sum(df$deg_fix)),
      n_only_buggy = as.integer(sum(df$deg_bug & !df$deg_fix)),
      n_only_fixed = as.integer(sum(!df$deg_bug & df$deg_fix)),
      n_sign_flips_at_cutoff = as.integer(sum(df$sig_flip & (df$deg_bug | df$deg_fix))),
      n_sign_flips_both_deg = as.integer(sum(df$sig_flip & df$deg_bug & df$deg_fix))
    ),
    sig_flips = if (nrow(sig_flips_df) > 0) sig_flips_df[, c("gene_id","orig_gene_id","baseMean","pub_lfc","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","voom_padj","wilcox_auc","voom_agrees_fixed","wilcox_agrees_fixed","n_samples_replaced","replaced_samples","deg_bug","deg_fix")] else list(),
    top_sig_shifts = head(sig_shift_df[, c("gene_id","orig_gene_id","baseMean","pub_lfc","buggy_lfc","fixed_lfc","mle_lfc","padj","abs_delta","voom_lfc","wilcox_auc","n_samples_replaced","replaced_samples","sign_flip","deg_bug","deg_fix")], 20),
    paper_named_genes_check = paper_sub[, c("gene_id","pub_lfc","buggy_lfc","fixed_lfc","padj","is_replaced","abs_delta","voom_lfc","wilcox_auc")]
  )
}

# ===========================================================================
# 2. GOAT MODEL (Table S13 counts, Tables S15/S16/S17 published results)
# ===========================================================================
g_cnt <- read.delim(file.path(data_dir, "Table_S13_goat_counts.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
s15 <- read.delim(file.path(data_dir, "Table_S15_goat_dry_vs_peak.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
s16 <- read.delim(file.path(data_dir, "Table_S16_goat_early_vs_late.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
s17 <- read.delim(file.path(data_dir, "Table_S17_goat_early_vs_peak.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)

g_mat_all <- as.matrix(g_cnt[, goat_meta$id, drop = FALSE])
storage.mode(g_mat_all) <- "integer"
keep_g <- rowSums(g_mat_all >= 10L) >= (0.5 * ncol(g_mat_all))
g_keep_idx <- which(keep_g & (g_cnt[[1]] %in% s15$Gene))
stopifnot(length(g_keep_idx) == nrow(s15))

g_mat <- g_mat_all[g_keep_idx, , drop = FALSE]
g_orig_names <- g_cnt[[1]][g_keep_idx]
rownames(g_mat) <- make.unique(g_orig_names)

# Goat model ref = peak_lactation (for S15 dry vs peak, S17 early vs peak)
goat_col_peak <- goat_meta
goat_col_peak$phase <- factor(goat_col_peak$phase, levels = c("peak_lactation", "dry_period", "early_lactation", "late_lactation"))
dds_goat_peak <- DESeqDataSetFromMatrix(countData = g_mat, colData = goat_col_peak, design = ~ phase)
mcols(dds_goat_peak)$orig_gene_id <- g_orig_names
dds_goat_peak <- DESeq(dds_goat_peak, quiet = TRUE)

# limma-voom for goat (ref = peak_lactation)
mm_gp <- model.matrix(~ phase, data = goat_col_peak)
dge_g <- calcNormFactors(DGEList(counts = g_mat))
v_gp <- voom(dge_g, mm_gp, plot = FALSE)
fit_gp <- eBayes(lmFit(v_gp, mm_gp))
tt_g_dry_peak   <- topTable(fit_gp, coef = "phasedry_period", number = Inf, sort.by = "none")
tt_g_early_peak <- topTable(fit_gp, coef = "phaseearly_lactation", number = Inf, sort.by = "none")

res_s15 <- audit_contrast(
  label = "goat_dry_vs_peak_S15",
  dds = dds_goat_peak,
  coef_name = "phase_dry_period_vs_peak_lactation",
  pos_idx = which(goat_col_peak$phase == "dry_period"),
  neg_idx = which(goat_col_peak$phase == "peak_lactation"),
  voom_lfc_vec = setNames(tt_g_dry_peak$logFC, rownames(tt_g_dry_peak)),
  voom_padj_vec = setNames(tt_g_dry_peak$adj.P.Val, rownames(tt_g_dry_peak)),
  pub_df = s15
)

res_s17 <- audit_contrast(
  label = "goat_early_vs_peak_S17",
  dds = dds_goat_peak,
  coef_name = "phase_early_lactation_vs_peak_lactation",
  pos_idx = which(goat_col_peak$phase == "early_lactation"),
  neg_idx = which(goat_col_peak$phase == "peak_lactation"),
  voom_lfc_vec = setNames(tt_g_early_peak$logFC, rownames(tt_g_early_peak)),
  voom_padj_vec = setNames(tt_g_early_peak$adj.P.Val, rownames(tt_g_early_peak)),
  pub_df = s17
)

# Goat model ref = late_lactation (for S16 early vs late)
goat_col_late <- goat_meta
goat_col_late$phase <- factor(goat_col_late$phase, levels = c("late_lactation", "early_lactation", "peak_lactation", "dry_period"))
dds_goat_late <- DESeqDataSetFromMatrix(countData = g_mat, colData = goat_col_late, design = ~ phase)
mcols(dds_goat_late)$orig_gene_id <- g_orig_names
dds_goat_late <- DESeq(dds_goat_late, quiet = TRUE)

mm_gl <- model.matrix(~ phase, data = goat_col_late)
v_gl <- voom(dge_g, mm_gl, plot = FALSE)
fit_gl <- eBayes(lmFit(v_gl, mm_gl))
tt_g_early_late <- topTable(fit_gl, coef = "phaseearly_lactation", number = Inf, sort.by = "none")

res_s16 <- audit_contrast(
  label = "goat_early_vs_late_S16",
  dds = dds_goat_late,
  coef_name = "phase_early_lactation_vs_late_lactation",
  pos_idx = which(goat_col_late$phase == "early_lactation"),
  neg_idx = which(goat_col_late$phase == "late_lactation"),
  voom_lfc_vec = setNames(tt_g_early_late$logFC, rownames(tt_g_early_late)),
  voom_padj_vec = setNames(tt_g_early_late$adj.P.Val, rownames(tt_g_early_late)),
  pub_df = s16
)

# ===========================================================================
# 3. SHEEP MODEL (Table S18 counts, Table S20 published results)
# ===========================================================================
s_cnt <- read.delim(file.path(data_dir, "Table_S18_sheep_counts.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)
s20 <- read.delim(file.path(data_dir, "Table_S20_sheep_dairy_vs_nondairy.tsv"), skip = 1, check.names = FALSE, stringsAsFactors = FALSE)

s_mat_all <- as.matrix(s_cnt[, sheep_meta$id, drop = FALSE])
storage.mode(s_mat_all) <- "integer"
keep_s <- rowSums(s_mat_all >= 10L) >= (0.5 * ncol(s_mat_all))
s_keep_idx <- which(keep_s & (s_cnt[[1]] %in% s20$Gene))
stopifnot(length(s_keep_idx) == nrow(s20))

s_mat <- s_mat_all[s_keep_idx, , drop = FALSE]
s_orig_names <- s_cnt[[1]][s_keep_idx]
rownames(s_mat) <- make.unique(s_orig_names)

sheep_col <- sheep_meta
sheep_col$type <- factor(sheep_col$type, levels = c("non-dairy", "dairy"))
dds_sheep <- DESeqDataSetFromMatrix(countData = s_mat, colData = sheep_col, design = ~ type)
mcols(dds_sheep)$orig_gene_id <- s_orig_names
dds_sheep <- DESeq(dds_sheep, quiet = TRUE)

mm_s <- model.matrix(~ type, data = sheep_col)
dge_s <- calcNormFactors(DGEList(counts = s_mat))
v_s <- voom(dge_s, mm_s, plot = FALSE)
fit_s <- eBayes(lmFit(v_s, mm_s))
tt_s <- topTable(fit_s, coef = "typedairy", number = Inf, sort.by = "none")

res_s20 <- audit_contrast(
  label = "sheep_dairy_vs_nondairy_S20",
  dds = dds_sheep,
  coef_name = "type_dairy_vs_non.dairy",
  pos_idx = which(sheep_col$type == "dairy"),
  neg_idx = which(sheep_col$type == "non-dairy"),
  voom_lfc_vec = setNames(tt_s$logFC, rownames(tt_s)),
  voom_padj_vec = setNames(tt_s$adj.P.Val, rownames(tt_s)),
  pub_df = s20
)

# ===========================================================================
# 4. Aggregate overall summary & save JSON
# ===========================================================================
all_contrasts <- list(
  goat_dry_vs_peak_S15 = res_s15,
  goat_early_vs_late_S16 = res_s16,
  goat_early_vs_peak_S17 = res_s17,
  sheep_dairy_vs_nondairy_S20 = res_s20
)

total_sig_flips <- sum(sapply(all_contrasts, function(x) x$n_sig_flips))
overall_cls <- if (total_sig_flips > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"

out_obj <- list(
  pmcid = "PMC12879437",
  doi = "10.1186/s40104-025-01334-2",
  classification = overall_cls,
  deseq2_version_replay = as.character(packageVersion("DESeq2")),
  apeglm_version_replay = as.character(packageVersion("apeglm")),
  limma_version_replay = as.character(packageVersion("limma")),
  shrinkage_type = "apeglm",
  total_sig_flips_across_4_contrasts = as.integer(total_sig_flips),
  contrasts = all_contrasts,
  elapsed_sec = round((proc.time() - t0)[["elapsed"]], 2)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out_obj, out_json, auto_unbox = TRUE, pretty = TRUE)
cat("\n=== DONE! Wrote:", out_json, "in", out_obj$elapsed_sec, "sec ===\n")
