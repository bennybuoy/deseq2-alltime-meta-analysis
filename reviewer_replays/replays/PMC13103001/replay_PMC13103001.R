# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13103001)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13103001
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13103001")

# Load exact raw counts and metadata (matching OverallCohort.R lines 42-70)
meta <- read.csv(file.path(data_dir, "metadata.csv"), stringsAsFactors = FALSE)
rownames(meta) <- paste0("X", meta$SampleID)

counts_raw <- read.csv(gzfile(file.path(data_dir, "GSE316098_raw.counts.linear.formatted.csv.gz")),
                       row.names = 1, check.names = TRUE)
# Verify alignment
stopifnot(all(rownames(meta) %in% colnames(counts_raw)))
counts <- counts_raw[, rownames(meta)]

# Exact CV filter from OverallCohort.R lines 66-70
row.sd <- apply(counts, 1, sd)
row.mean <- apply(counts, 1, mean)
row.cv <- row.sd / (row.mean + 1e-6)
counts.filt <- counts[row.cv > 1, ]
cat(sprintf("Total genes: %d | After CV > 1 filter: %d\n", nrow(counts), nrow(counts.filt)))

read_pub <- function(fname) {
  lines <- readLines(file.path(data_dir, fname))
  # Prepend "row_gene\t" because R write.csv left rowname header blank
  lines[1] <- paste0("row_gene\t", lines[1])
  dt <- fread(text = paste(lines, collapse = "\n"), sep = "\t", na.strings = c("NA", ""))
  dt
}

calc_auc <- function(x1, x0) {
  r <- rank(c(x1, x0))
  n1 <- length(x1); n0 <- length(x0)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_contrast <- function(label, sub_cnt, sub_meta, design_formula, relevel_col, relevel_ref,
                         coef_name, pub_file, grp1_idx, grp0_idx, voom_design_fn) {
  sub_cnt <- as.matrix(sub_cnt)
  storage.mode(sub_cnt) <- "integer"
  sub_meta[[relevel_col]] <- factor(sub_meta[[relevel_col]])
  if (!is.null(relevel_ref)) {
    sub_meta[[relevel_col]] <- relevel(sub_meta[[relevel_col]], ref = relevel_ref)
  }
  if ("CaseID" %in% all.vars(design_formula)) {
    sub_meta$CaseID <- factor(sub_meta$CaseID)
  }

  dds <- DESeqDataSetFromMatrix(countData = sub_cnt, colData = sub_meta, design = design_formula)
  dds <- DESeq(dds, quiet = TRUE)
  res_wald <- DESeq2::results(dds, name = coef_name)
  res_bug  <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)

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
  df$flip <- !is.na(df$bug_lfc) & !is.na(df$fix_lfc) & (sign(df$bug_lfc) != sign(df$fix_lfc)) & (df$bug_lfc != 0) & (df$fix_lfc != 0)
  df$sig <- !is.na(df$padj) & df$padj < 0.05

  pub <- read_pub(pub_file)
  m_pub <- merge(df, pub[, .(gene = row_gene, pub_lfc = as.numeric(log2FoldChange),
                             pub_padj = as.numeric(padj), pub_tsbh = as.numeric(padjTSBH))],
                 by = "gene", all.x = TRUE)
  vp <- m_pub[!is.na(m_pub$pub_lfc) & !is.na(m_pub$bug_lfc), ]
  max_pub_diff <- if (nrow(vp) > 0) max(abs(vp$bug_lfc - vp$pub_lfc)) else NA
  med_pub_diff <- if (nrow(vp) > 0) median(abs(vp$bug_lfc - vp$pub_lfc)) else NA
  cor_pub <- if (nrow(vp) > 5) cor(vp$bug_lfc, vp$pub_lfc) else NA

  sig_flips <- m_pub[m_pub$sig & m_pub$flip, ]
  voom_agree <- 0L
  wilcox_agree <- 0L
  top_flips <- list()

  if (nrow(sig_flips) > 0) {
    dge <- DGEList(counts = sub_cnt)
    dge <- calcNormFactors(dge)
    dmat <- voom_design_fn(sub_meta)
    v <- voom(dge, dmat, plot = FALSE)
    fit <- eBayes(lmFit(v, dmat))
    vcol <- which(colnames(dmat) == gsub("_vs_.*", "", sub(paste0("^", relevel_col, "_"), relevel_col, coef_name)))
    if (length(vcol) == 0) vcol <- 2
    voom_lfc <- fit$coefficients[, vcol]
    norm_cnt <- counts(dds, normalized = TRUE)

    sig_flips <- sig_flips[order(-sig_flips$abs_delta), ]
    for (i in seq_len(nrow(sig_flips))) {
      g <- sig_flips$gene[i]
      vl <- unname(voom_lfc[g])
      auc <- calc_auc(norm_cnt[g, grp1_idx], norm_cnt[g, grp0_idx])
      fix_sign <- sign(sig_flips$fix_lfc[i])
      if (!is.na(vl) && sign(vl) == fix_sign) voom_agree <- voom_agree + 1L
      if (!is.na(auc) && sign(auc - 0.5) == fix_sign) wilcox_agree <- wilcox_agree + 1L
      if (i <= 25) {
        top_flips[[length(top_flips) + 1]] <- list(
          gene = g,
          bug_lfc = sig_flips$bug_lfc[i],
          fix_lfc = sig_flips$fix_lfc[i],
          wald_lfc = sig_flips$wald_lfc[i],
          padj = sig_flips$padj[i],
          voom_lfc = vl,
          auc = auc,
          pub_lfc = sig_flips$pub_lfc[i],
          pub_padj = sig_flips$pub_padj[i],
          pub_tsbh = sig_flips$pub_tsbh[i]
        )
      }
    }
  }

  n_sig_flips <- nrow(sig_flips)
  n_total_flips <- sum(df$flip, na.rm = TRUE)
  n_sig_delta_ge_1 <- sum(df$sig & df$abs_delta >= 1, na.rm = TRUE)
  max_abs_delta_sig <- if (any(df$sig)) max(df$abs_delta[df$sig], na.rm = TRUE) else 0
  max_abs_delta_all <- max(df$abs_delta, na.rm = TRUE)

  cat(sprintf("\n[%s] n=%d | tested=%d replaced=%d (mcol=%d) | flips: total=%d sig(0.05)=%d | sig|d|>=1: %d | max|d|_sig=%.3f max|d|_all=%.3f | voom=%d/%d wilcox=%d/%d | pub_n=%d pub_r=%.6f pub_med_diff=%.2e pub_max_diff=%.2e\n",
              label, ncol(sub_cnt), nrow(df), n_rep, n_rep_mcol,
              n_total_flips, n_sig_flips, n_sig_delta_ge_1,
              max_abs_delta_sig, max_abs_delta_all, voom_agree, n_sig_flips, wilcox_agree, n_sig_flips,
              nrow(vp), ifelse(is.na(cor_pub), -9, cor_pub),
              ifelse(is.na(med_pub_diff), -1, med_pub_diff),
              ifelse(is.na(max_pub_diff), -1, max_pub_diff)))
  if (length(top_flips) > 0) {
    for (tf in top_flips) {
      cat(sprintf("   FLIP %s: bug=%.4f ❌ -> fix=%.4f ✅ (wald=%.4f, padj=%.3g, voom=%.3f, auc=%.3f, pub_lfc=%s, pub_tsbh=%s)\n",
                  tf$gene, tf$bug_lfc, tf$fix_lfc, tf$wald_lfc, tf$padj, tf$voom_lfc, tf$auc,
                  ifelse(is.na(tf$pub_lfc), "NA", sprintf("%.4f", tf$pub_lfc)),
                  ifelse(is.na(tf$pub_tsbh), "NA", sprintf("%.3g", tf$pub_tsbh))))
    }
  }

  list(
    contrast = label,
    n_samples = ncol(sub_cnt),
    n_genes_tested = nrow(df),
    n_replaced = n_rep,
    n_total_flips = n_total_flips,
    n_sig_flips = n_sig_flips,
    n_sig_delta_ge_1 = n_sig_delta_ge_1,
    max_abs_delta_sig = max_abs_delta_sig,
    max_abs_delta_all = max_abs_delta_all,
    voom_agree = voom_agree,
    wilcox_agree = wilcox_agree,
    pub_matched = nrow(vp),
    pub_pearson = cor_pub,
    pub_med_diff = med_pub_diff,
    pub_max_diff = max_pub_diff,
    top_flips = top_flips
  )
}

res_all <- list()

# 1. Overall EPI: ~ Risk + CaseID (MOESM3 AllHighvsLowRisk_EPI)
m_epi <- meta[meta$Compartment == "epi", ]
c_epi <- counts.filt[, rownames(m_epi)]
res_all[["AllHighvsLowRisk_EPI"]] <- run_contrast(
  "AllHighvsLowRisk_EPI", c_epi, m_epi, ~ Risk + CaseID, "Risk", "Low",
  "Risk_High_vs_Low", "pub_MOESM3_AllHighvsLowRisk_EPI.tsv",
  which(m_epi$Risk == "High"), which(m_epi$Risk == "Low"),
  function(m) model.matrix(~ Risk + CaseID, data = m)
)

# 2. Overall SIME: ~ Risk + CaseID (MOESM3 AllHighvsLowRisk_SIME)
m_str <- meta[meta$Compartment == "stroma", ]
c_str <- counts.filt[, rownames(m_str)]
res_all[["AllHighvsLowRisk_SIME"]] <- run_contrast(
  "AllHighvsLowRisk_SIME", c_str, m_str, ~ Risk + CaseID, "Risk", "Low",
  "Risk_High_vs_Low", "pub_MOESM3_AllHighvsLowRisk_SIME.tsv",
  which(m_str$Risk == "High"), which(m_str$Risk == "Low"),
  function(m) model.matrix(~ Risk + CaseID, data = m)
)

# 3. WU-03 C vs A EPI (A=8, C=10, normal=4)
m_w3e <- meta[meta$CaseID == "WU-03" & meta$Compartment == "epi", ]
res_all[["WU03CvAEpi"]] <- run_contrast(
  "WU03CvAEpi", counts.filt[, rownames(m_w3e)], m_w3e, ~ Silva, "Silva", "A",
  "Silva_C_vs_A", "pub_MOESM4_WU03CvAEpi.tsv",
  which(m_w3e$Silva == "C"), which(m_w3e$Silva == "A"),
  function(m) model.matrix(~ Silva, data = m)
)

# 4. WU-03 C vs A SIME
m_w3s <- meta[meta$CaseID == "WU-03" & meta$Compartment == "stroma", ]
res_all[["WU03CvASIME"]] <- run_contrast(
  "WU03CvASIME", counts.filt[, rownames(m_w3s)], m_w3s, ~ Silva, "Silva", "A",
  "Silva_C_vs_A", "pub_MOESM4_WU03CvASIME.tsv",
  which(m_w3s$Silva == "C"), which(m_w3s$Silva == "A"),
  function(m) model.matrix(~ Silva, data = m)
)

# 5. WU-05 C vs B EPI (B=7, C=8, normal=2)
m_w5e <- meta[meta$CaseID == "WU-05" & meta$Compartment == "epi", ]
res_all[["WU05CvBEpi"]] <- run_contrast(
  "WU05CvBEpi", counts.filt[, rownames(m_w5e)], m_w5e, ~ Silva, "Silva", "B",
  "Silva_C_vs_B", "pub_MOESM4_WU05CvBEpi.tsv",
  which(m_w5e$Silva == "C"), which(m_w5e$Silva == "B"),
  function(m) model.matrix(~ Silva, data = m)
)

# 6. WU-05 C vs B SIME
m_w5s <- meta[meta$CaseID == "WU-05" & meta$Compartment == "stroma", ]
res_all[["WU05CvBSIME"]] <- run_contrast(
  "WU05CvBSIME", counts.filt[, rownames(m_w5s)], m_w5s, ~ Silva, "Silva", "B",
  "Silva_C_vs_B", "pub_MOESM4_WU05CvBSIME.tsv",
  which(m_w5s$Silva == "C"), which(m_w5s$Silva == "B"),
  function(m) model.matrix(~ Silva, data = m)
)

# 7. WU-01 B vs A EPI (normal=8, A=5, B=4)
m_w1e <- meta[meta$CaseID == "WU-01" & meta$Compartment == "epi", ]
res_all[["WU01BvAEpi"]] <- run_contrast(
  "WU01BvAEpi", counts.filt[, rownames(m_w1e)], m_w1e, ~ Silva, "Silva", "A",
  "Silva_B_vs_A", "pub_MOESM4_WU01BvAEpi.tsv",
  which(m_w1e$Silva == "B"), which(m_w1e$Silva == "A"),
  function(m) model.matrix(~ Silva, data = m)
)

# 8. WU-01 B vs A SIME
m_w1s <- meta[meta$CaseID == "WU-01" & meta$Compartment == "stroma", ]
res_all[["WU01BvASIME"]] <- run_contrast(
  "WU01BvASIME", counts.filt[, rownames(m_w1s)], m_w1s, ~ Silva, "Silva", "A",
  "Silva_B_vs_A", "pub_MOESM4_WU01BvASIME.tsv",
  which(m_w1s$Silva == "B"), which(m_w1s$Silva == "A"),
  function(m) model.matrix(~ Silva, data = m)
)

write_json(res_all, file.path(data_dir, "replay_results.json"), auto_unbox = TRUE, pretty = TRUE)
cat("\nSaved results to", file.path(data_dir, "replay_results.json"), "\n")
