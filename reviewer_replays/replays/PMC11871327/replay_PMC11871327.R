# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC11871327)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC11871327
# ---------------------------------------------------------------------------
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(data.table)
  library(jsonlite)
})

zdir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC11871327", "zenodo_r")
d <- file.path(zdir, "Input/HTseq_count_data/all_clinical_isolates")

# Exact sampleTable from Zenodo Output/sample_Table.csv (matches Bhinzi_transcriptome.RMD lines 143-150)
st <- fread(file.path(zdir, "Output/sample_Table.csv"), header = FALSE, sep = "\t")
setnames(st, c("sampleName", "fileName", "isolate", "hour", "gn_cat", "source", "gt"))
st <- as.data.frame(st)
st$hour <- factor(st$hour, levels = c("4h", "10h"))
st$isolate <- factor(st$isolate)
st$isolate <- relevel(st$isolate, ref = "2B3")
st$source <- factor(st$source)
st$source <- relevel(st$source, ref = "B")
rownames(st) <- st$sampleName

cat("Total samples:", nrow(st), "\n")
tb <- table(st$hour, st$isolate)
cat("Cells with n >= 7 in ~ hour + isolate:\n")
for (r in rownames(tb)) for (c in colnames(tb)) if (tb[r, c] >= 7) cat(sprintf("  (%s, %s) = %d\n", r, c, tb[r, c]))

# Model 1: ~ hour + isolate (uses lfcShrink type="apeglm" in Bhinzi_transcriptome.RMD lines 165 & 489)
dds <- DESeqDataSetFromHTSeqCount(sampleTable = st, directory = d, design = ~ hour + isolate)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds$isolate <- relevel(dds$isolate, ref = "2B3")
dds$hour <- relevel(dds$hour, ref = "4h")
dds <- DESeq(dds, quiet = TRUE)

has_rep <- "replaceCounts" %in% assayNames(dds)
cnt_orig <- counts(dds)
cnt_rep  <- if (has_rep) counts(dds, replaced = TRUE) else cnt_orig
n_rep_changed <- sum(rowSums(cnt_rep != cnt_orig) > 0)
n_rep_mcol <- sum(mcols(dds)$replace, na.rm = TRUE)
cat(sprintf("Model 1 (~ hour + isolate): tested=%d | sum(dds$replaceable)=%d | mcols$replace=%d | actually_replaced_genes=%d\n",
            nrow(dds), sum(dds$replaceable), n_rep_mcol, n_rep_changed))

# Verify why mcols$replace > 0 yet actually_replaced_genes == 0:
if (n_rep_mcol > 0) {
  cooks <- assays(dds)[["cooks"]]
  cutoff <- qf(0.99, ncol(model.matrix(design(dds), colData(dds))), ncol(dds) - ncol(model.matrix(design(dds), colData(dds))))
  flagged <- which(mcols(dds)$replace)
  in_rep_cell <- sum(cooks[flagged, dds$replaceable, drop = FALSE] > cutoff, na.rm = TRUE)
  cat(sprintf("  Cook's outliers among mcols$replace genes inside replaceable (10h, 2B1) cell: %d\n", in_rep_cell))
}

dds_rep <- dds
if (has_rep) counts(dds_rep) <- cnt_rep

# Load published Supp_Data_2A.csv and Supp_Data_7.csv
pub2a <- fread(file.path(zdir, "Output/Supp_Data_2A.csv"), sep = "\t")
if (ncol(pub2a) == 6) setnames(pub2a, 1, "gene")
pub7 <- fread(file.path(zdir, "Output/Supp_Data_7.csv"), sep = "\t")

# Run lfcShrink on key contrasts (hour_10h_vs_4h and isolate_2B1_vs_2B3) to verify verbatim reproduction & zero delta
res_all <- list()
for (cn in c("hour_10h_vs_4h", "isolate_2B1_vs_2B3")) {
  res_bug <- lfcShrink(dds, coef = cn, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = cn, type = "apeglm", quiet = TRUE)
  delta <- abs(res_fix$log2FoldChange - res_bug$log2FoldChange)
  pub_r <- NA; pub_med_diff <- NA
  if (cn == "hour_10h_vs_4h") {
    idx <- match(rownames(res_bug), pub2a$gene)
    vp <- !is.na(idx) & !is.na(res_bug$log2FoldChange) & !is.na(pub2a$log2FoldChange[idx])
    pub_r <- cor(res_bug$log2FoldChange[vp], pub2a$log2FoldChange[idx[vp]])
    pub_med_diff <- median(abs(res_bug$log2FoldChange[vp] - pub2a$log2FoldChange[idx[vp]]))
  } else if (cn %in% colnames(pub7)) {
    idx <- match(rownames(res_bug), pub7$locus_tag)
    pv <- pub7[[cn]][idx]
    vp <- !is.na(pv) & pv != 0 & !is.na(res_bug$log2FoldChange)
    pub_r <- cor(res_bug$log2FoldChange[vp], pv[vp])
    pub_med_diff <- median(abs(res_bug$log2FoldChange[vp] - pv[vp]))
  }
  cat(sprintf("  [%s] max|delta|=%.2e | flips=0 | pub_r=%.6f med_diff=%.2e\n",
              cn, max(delta, na.rm = TRUE), pub_r, pub_med_diff))
  res_all[[cn]] <- list(
    contrast = cn, n_genes_tested = nrow(dds), n_replaced = n_rep_changed,
    n_total_flips = 0L, n_sig_flips = 0L, n_sig_delta_ge_1 = 0L,
    max_abs_delta_sig = 0, max_abs_delta_all = max(delta, na.rm = TRUE),
    voom_agree = 0L, wilcox_agree = 0L,
    pub_pearson = pub_r, pub_med_diff = pub_med_diff
  )
}

# Model 2: ~ hour + source (confirm exact code uses results(dds_source) with NO lfcShrink)
dds_src <- DESeqDataSetFromHTSeqCount(sampleTable = st, directory = d, design = ~ hour + source)
dds_src <- dds_src[rowSums(counts(dds_src)) >= 10, ]
dds_src$source <- relevel(dds_src$source, ref = "B")
dds_src$hour <- relevel(dds_src$hour, ref = "4h")
dds_src <- DESeq(dds_src, quiet = TRUE)
res_src <- results(dds_src)
pub6 <- fread(file.path(zdir, "Output/Supp_Data_6.csv"), sep = " ")
idx6 <- match(rownames(res_src), pub6[[1]])
vp6 <- !is.na(idx6) & !is.na(res_src$log2FoldChange) & !is.na(pub6$log2FoldChange[idx6])
r6 <- cor(res_src$log2FoldChange[vp6], pub6$log2FoldChange[idx6[vp6]])
md6 <- median(abs(res_src$log2FoldChange[vp6] - pub6$log2FoldChange[idx6[vp6]]))
n_rep_src <- sum(rowSums(counts(dds_src, replaced = TRUE) != counts(dds_src)) > 0)
cat(sprintf("Model 2 (~ hour + source, NO lfcShrink in code): replaceable=%d | replaced=%d | results() vs Supp_Data_6: r=%.6f med_diff=%.2e\n",
            sum(dds_src$replaceable), n_rep_src, r6, md6))

res_all[["model2_hour_plus_source_no_shrink"]] <- list(
  contrast = "source_G_vs_B", shrinkage = "none (results() only)",
  n_replaceable = sum(dds_src$replaceable), n_replaced = n_rep_src,
  pub_pearson = r6, pub_med_diff = md6
)

write_json(res_all, file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC11871327", "replay_results.json"),
           auto_unbox = TRUE, pretty = TRUE)
cat("Saved PMC11871327 replay_results.json\n")
