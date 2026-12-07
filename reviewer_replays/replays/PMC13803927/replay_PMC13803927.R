#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13803927)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13803927
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC13803927 (IJMS, 2026-11-11, doi:10.3390/ijms272210097)
# Dataset: GEO GSE292772 (small RNA: GSE292772_counts_matrix.txt.gz; large RNA: GSE292772_raw_counts_epididymis.csv.gz)
# Author GitHub: SergioSetrock/epididymis-{large,small}-rna/scripts/downstream/run_deseq2_final.R & qc_and_outliers.py
# Models: Model A (~ Group: iAs_F1 vs Control_F1, iAs_F2 vs Control_F2) & Model B (~ Generation + Treatment: iAs vs Control)

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- Sys.getenv(
  "DESEQ2_DATA_DIR",
  unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13803927")
)
sm_path <- file.path(data_dir, "GSE292772_series_matrix.txt.gz")
small_path <- file.path(data_dir, "GSE292772_counts_matrix.txt.gz")
large_path <- file.path(data_dir, "GSE292772_raw_counts_epididymis.csv.gz")
out_json <- file.path(data_dir, "replay_result.json")

# Parse GEO series_matrix metadata (46 GSMs = 23 Large + 23 Small)
sm_lines <- readLines(gzfile(sm_path))
parse_sm <- function(prefix, grep_pat = NULL) {
  idx <- which(startsWith(sm_lines, prefix))
  if (!is.null(grep_pat)) idx <- idx[grepl(grep_pat, sm_lines[idx])]
  vals <- strsplit(sm_lines[idx[1]], "\t", fixed = TRUE)[[1]][-1]
  gsub('^"|"$', "", vals)
}
s_title <- parse_sm("!Sample_title")
s_trt <- sub("^treatment:\\s*", "", parse_sm("!Sample_characteristics_ch1", "treatment:"))
s_gen <- sub("^batch:\\s*", "", parse_sm("!Sample_characteristics_ch1", "batch:"))

idx_large <- which(grepl("_Large$", s_title))
idx_small <- which(grepl("_Small$", s_title))
stopifnot(length(idx_large) == 23L, length(idx_small) == 23L)

meta_large_all <- data.frame(
  Sample = paste0("NT-", seq_len(23)),
  Title = s_title[idx_large],
  Treatment = factor(s_trt[idx_large], levels = c("Control", "iAs")),
  Generation = factor(s_gen[idx_large], levels = c("F1", "F2")),
  stringsAsFactors = FALSE
)
rownames(meta_large_all) <- meta_large_all$Sample

meta_small_all <- data.frame(
  Sample = sprintf("S%02d", seq_len(23)),
  Title = s_title[idx_small],
  Treatment = factor(s_trt[idx_small], levels = c("Control", "iAs")),
  Generation = factor(s_gen[idx_small], levels = c("F1", "F2")),
  stringsAsFactors = FALSE
)
rownames(meta_small_all) <- meta_small_all$Sample

# Load Small RNA count matrix (featureCounts format)
df_s <- read.delim(gzfile(small_path), comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
cnt_small_all <- as.matrix(df_s[, 7:ncol(df_s)])
rownames(cnt_small_all) <- df_s[[1]]
colnames(cnt_small_all) <- meta_small_all$Sample
storage.mode(cnt_small_all) <- "integer"

# Load Large RNA count matrix
df_l <- read.csv(gzfile(large_path), check.names = FALSE, stringsAsFactors = FALSE)
cnt_large_all <- as.matrix(df_l[, meta_large_all$Sample])
rownames(cnt_large_all) <- df_l[[1]]
storage.mode(cnt_large_all) <- "integer"

# Exact LOF outlier detection matching author's qc_and_outliers.py (k=5, Euclidean on z-scored log2(CPM+1) of sum>10)
compute_lof_order <- function(cnt_mat, k = 5L) {
  cf <- cnt_mat[rowSums(cnt_mat) > 10, , drop = FALSE]
  cpm <- sweep(cf, 2, colSums(cf), "/") * 1e6
  lcpm <- log2(cpm + 1)
  # StandardScaler (population sd = sqrt(mean((x-mu)^2)))
  X <- t(lcpm)
  mu <- colMeans(X)
  sd_pop <- sqrt(colMeans(sweep(X, 2, mu, "-")^2))
  sd_pop[sd_pop == 0] <- 1
  Xs <- sweep(sweep(X, 2, mu, "-"), 2, sd_pop, "/")
  D <- as.matrix(dist(Xs, method = "euclidean"))
  n <- nrow(Xs)
  nbrs <- lapply(seq_len(n), function(i) order(D[i, ])[2:(k + 1L)])
  kdist <- sapply(seq_len(n), function(i) D[i, nbrs[[i]][k]])
  lrd <- sapply(seq_len(n), function(i) {
    nb <- nbrs[[i]]
    rd <- pmax(kdist[nb], D[i, nb])
    k / sum(rd)
  })
  lof <- sapply(seq_len(n), function(i) mean(lrd[nbrs[[i]]]) / lrd[i])
  names(lof) <- rownames(Xs)
  sort(lof, decreasing = TRUE)
}

lof_small <- compute_lof_order(cnt_small_all)
lof_large <- compute_lof_order(cnt_large_all)
cat("Small RNA top-5 LOF:\n"); print(round(head(lof_small, 5), 4))
cat("Large RNA top-5 LOF:\n"); print(round(head(lof_large, 5), 4))

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]; y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x); n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_author_suite <- function(cnt_mat, meta_df, label, drop_samples = character(0)) {
  keep_s <- setdiff(rownames(meta_df), drop_samples)
  m <- meta_df[keep_s, , drop = FALSE]
  cmat <- cnt_mat[, keep_s, drop = FALSE]
  # Keep expressed features (rowSums > 0; author's run_deseq2_final.R passes filtered/clean counts directly)
  cmat <- cmat[rowSums(cmat) > 0, , drop = FALSE]

  m$Group <- factor(paste(m$Treatment, m$Generation, sep = "_"))
  m$Treatment <- factor(m$Treatment, levels = c("Control", "iAs"))
  m$Generation <- factor(m$Generation, levels = c("F1", "F2"))

  # Helper to evaluate one contrast
  eval_pair <- function(dds_obj, cf_name, design_mat, lm_coef_name, idx_pos, idx_neg, tag) {
    res_w <- results(dds_obj, name = cf_name)
    res_b <- lfcShrink(dds_obj, coef = cf_name, res = res_w, type = "apeglm", quiet = TRUE)
    dds_r <- dds_obj
    if ("replaceCounts" %in% assayNames(dds_r)) {
      counts(dds_r) <- counts(dds_obj, replaced = TRUE)
    }
    res_f <- lfcShrink(dds_r, coef = cf_name, res = res_w, type = "apeglm", quiet = TRUE)

    lb <- res_b$log2FoldChange; lf <- res_f$log2FoldChange; pj <- res_w$padj
    delta <- abs(lb - lf)
    tested <- !is.na(pj) & !is.na(lb) & !is.na(lf)
    sig05 <- tested & (pj < 0.05)
    sig10_pub <- tested & (pj < 0.1) & (abs(lb) > 0.58)
    rep_flag <- if ("replaceCounts" %in% assayNames(dds_obj)) {
      rowSums(counts(dds_obj, replaced = FALSE) != counts(dds_obj, replaced = TRUE)) > 0
    } else {
      rep(FALSE, nrow(cmat))
    }
    mcols_rep_flag <- if ("replace" %in% colnames(mcols(dds_obj))) !is.na(mcols(dds_obj)$replace) & mcols(dds_obj)$replace else rep(FALSE, nrow(cmat))

    fl_all <- tested & (lb * lf < 0)
    fl_sig05 <- sig05 & (lb * lf < 0)
    fl_pub <- tested & (pj < 0.1) & (lb * lf < 0)
    d1_sig05 <- sig05 & (delta >= 1)

    dge <- calcNormFactors(DGEList(counts = cmat))
    fit <- eBayes(lmFit(voom(dge, design_mat, plot = FALSE), design_mat))
    lm_lfc <- fit$coefficients[, lm_coef_name]
    nc <- counts(dds_obj, normalized = TRUE)

    flip_list <- list(); lm_ag_n <- 0L; wc_ag_n <- 0L
    if (sum(fl_sig05) > 0) {
      fi <- which(fl_sig05); fi <- fi[order(-delta[fi])]
      for (gi in fi) {
        auc <- calc_wilcox_auc(nc[gi, ], idx_pos, idx_neg)
        lm_ag <- sign(lm_lfc[gi]) == sign(lf[gi])
        wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lf[gi]))
        if (isTRUE(lm_ag)) lm_ag_n <- lm_ag_n + 1L
        if (isTRUE(wc_ag)) wc_ag_n <- wc_ag_n + 1L
        flip_list[[length(flip_list) + 1L]] <- list(
          gene = rownames(cmat)[gi],
          padj = pj[gi],
          lfc_wald = res_w$log2FoldChange[gi],
          lfc_bug = lb[gi],
          lfc_fix = lf[gi],
          abs_delta = delta[gi],
          replaced = isTRUE(rep_flag[gi]),
          limma_lfc = unname(lm_lfc[gi]),
          limma_agrees_fix = isTRUE(lm_ag),
          wilcox_auc = auc,
          wilcox_agrees_fix = isTRUE(wc_ag),
          direction_label = sprintf("bug=%.4f ❌ vs fix=%.4f ✅", lb[gi], lf[gi])
        )
      }
    }

    pub_up <- sum(tested & pj < 0.1 & lb > 0.58)
    pub_dn <- sum(tested & pj < 0.1 & lb < -0.58)

    rec <- list(
      tag = tag,
      contrast = cf_name,
      n_replaceable_samples = as.integer(sum(dds_obj$replaceable)),
      n_genes_tested = as.integer(sum(tested)),
      n_sig_padj_005 = as.integer(sum(sig05)),
      pub_deg_fdr01_lfc058 = sprintf("%d (%d up, %d dn)", pub_up + pub_dn, pub_up, pub_dn),
      n_replaced = as.integer(sum(rep_flag)),
      n_mcols_replace_flagged = as.integer(sum(mcols_rep_flag)),
      n_total_flips = as.integer(sum(fl_all)),
      n_sig_flips = as.integer(sum(fl_sig05)),
      n_fdr01_flips = as.integer(sum(fl_pub)),
      n_sig_delta_ge_1 = as.integer(sum(d1_sig05)),
      max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
      max_abs_delta_all = max(delta[tested], na.rm = TRUE),
      limma_voom_agreement = if (sum(fl_sig05) > 0) sprintf("%d/%d", lm_ag_n, sum(fl_sig05)) else "0/0",
      wilcoxon_auc_agreement = if (sum(fl_sig05) > 0) sprintf("%d/%d", wc_ag_n, sum(fl_sig05)) else "0/0",
      sig_flip_genes = flip_list
    )
    cat(sprintf(
      "  %-28s | repl=%d | tested=%5d | pub_DE=%-16s | rep=%3d | tot_fl=%2d | sig05_fl=%2d | d>=1=%2d | maxd_sig=%.4f | maxd_all=%.4f | voom=%s auc=%s\n",
      tag, rec$n_replaceable_samples, rec$n_genes_tested, rec$pub_deg_fdr01_lfc058,
      rec$n_replaced, rec$n_total_flips, rec$n_sig_flips, rec$n_sig_delta_ge_1,
      rec$max_abs_delta_sig, rec$max_abs_delta_all, rec$limma_voom_agreement, rec$wilcoxon_auc_agreement
    ))
    rec
  }

  cat(sprintf("\n=== %s (dropped=%d: %s) ===\n", label, length(drop_samples), paste(drop_samples, collapse = ",")))
  print(table(m$Group))

  # Model A: ~ Group
  dds_g <- DESeqDataSetFromMatrix(countData = cmat, colData = m, design = ~ Group)
  dds_g$Group <- relevel(dds_g$Group, ref = "Control_F1")
  dds_g <- DESeq(dds_g, quiet = TRUE)
  dm_f1 <- model.matrix(~ Group, data = data.frame(Group = relevel(m$Group, ref = "Control_F1")))
  r_f1 <- eval_pair(dds_g, "Group_iAs_F1_vs_Control_F1", dm_f1, "GroupiAs_F1",
                    which(m$Group == "iAs_F1"), which(m$Group == "Control_F1"), "ModelA_F1_iAs_vs_Ctrl")

  dds_g2 <- dds_g
  dds_g2$Group <- relevel(dds_g2$Group, ref = "Control_F2")
  dds_g2 <- nbinomWaldTest(dds_g2, quiet = TRUE)
  dm_f2 <- model.matrix(~ Group, data = data.frame(Group = relevel(m$Group, ref = "Control_F2")))
  r_f2 <- eval_pair(dds_g2, "Group_iAs_F2_vs_Control_F2", dm_f2, "GroupiAs_F2",
                    which(m$Group == "iAs_F2"), which(m$Group == "Control_F2"), "ModelA_F2_iAs_vs_Ctrl")

  # Model B: ~ Generation + Treatment
  dds_m <- DESeqDataSetFromMatrix(countData = cmat, colData = m, design = ~ Generation + Treatment)
  dds_m <- DESeq(dds_m, quiet = TRUE)
  dm_m <- model.matrix(~ Generation + Treatment, data = m)
  r_ov <- eval_pair(dds_m, "Treatment_iAs_vs_Control", dm_m, "TreatmentiAs",
                    which(m$Treatment == "iAs"), which(m$Treatment == "Control"), "ModelB_Overall_iAs_vs_Ctrl")

  list(
    label = label,
    dropped = drop_samples,
    cell_counts = as.list(table(m$Group)),
    ModelA_F1 = r_f1,
    ModelA_F2 = r_f2,
    ModelB_Overall = r_ov
  )
}

# Run Small RNA (post-LOF top-3 [contamination=0.10 of 23 = 3], post-LOF top-2, and all-23)
res_s_drop3 <- run_author_suite(cnt_small_all, meta_small_all, "SmallRNA_postLOF_drop3", names(lof_small)[1:3])
res_s_drop2 <- run_author_suite(cnt_small_all, meta_small_all, "SmallRNA_postLOF_drop2", names(lof_small)[1:2])
res_s_all23 <- run_author_suite(cnt_small_all, meta_small_all, "SmallRNA_all23", character(0))

# Run Large RNA (post-LOF top-3 -> iAs_F1 drops to 5 so 0 replaceable!, and all-23 sensitivity)
res_l_drop3 <- run_author_suite(cnt_large_all, meta_large_all, "LargeRNA_postLOF_drop3", names(lof_large)[1:3])
res_l_all23 <- run_author_suite(cnt_large_all, meta_large_all, "LargeRNA_all23", character(0))

all_suites <- list(
  SmallRNA_postLOF_drop3 = res_s_drop3,
  SmallRNA_postLOF_drop2 = res_s_drop2,
  SmallRNA_all23 = res_s_all23,
  LargeRNA_postLOF_drop3 = res_l_drop3,
  LargeRNA_all23 = res_l_all23
)

# Determine overall classification across primary post-LOF suites
prim_sig_flips <- sum(
  res_s_drop3$ModelA_F1$n_sig_flips, res_s_drop3$ModelA_F2$n_sig_flips, res_s_drop3$ModelB_Overall$n_sig_flips,
  res_l_drop3$ModelA_F1$n_sig_flips, res_l_drop3$ModelA_F2$n_sig_flips, res_l_drop3$ModelB_Overall$n_sig_flips
)
prim_rep <- sum(
  res_s_drop3$ModelA_F1$n_replaced, res_s_drop3$ModelB_Overall$n_replaced,
  res_l_drop3$ModelA_F1$n_replaced, res_l_drop3$ModelB_Overall$n_replaced
)
classification <- if (prim_rep == 0L) "REPLAYED_ZERO_REPLACED" else if (prim_sig_flips > 0L) "REPLAYED_SIG_FLIP" else "REPLAYED_SHIFT_ONLY"
cat("\nOverall Classification (post-LOF primary):", classification, "\n")

out <- list(
  pmcid = "PMC13803927",
  gse = "GSE292772",
  classification = classification,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  lof_top5_small = as.list(head(lof_small, 5)),
  lof_top5_large = as.list(head(lof_large, 5)),
  suites = all_suites
)
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("Wrote:", out_json, "\n")
