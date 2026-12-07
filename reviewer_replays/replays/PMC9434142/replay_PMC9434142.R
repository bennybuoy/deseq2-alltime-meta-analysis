#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9434142)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9434142
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone Replay Script: PMC9434142
# Citation : Gfrerer E et al., G3: Genes|Genomes|Genetics (2022) 12(9):jkac175
# DOI      : 10.1093/g3journal/jkac175
# Title    : Transcriptomic analysis of deceptively pollinated Arum maculatum
#            (Araceae) reveals association between terpene synthase expression
#            in floral trap chamber and species-specific pollinator attraction
# Accession: Zenodo 6806366 (evi_deseq2.zip; PRJNA856436)
#            Verbatim author script: evi_deseq2/evi_DESeq2.R
#            Input files: input/samples.txt + input/counts_extracted/counts/*_RSEM.isoforms.results
#            Published tables: output/obj3_LFC_MFL_{GAV,NORTH,GAV2,SOUTH}_p05.txt
# Design   : Verbatim Objective 3 (male floret anthesis across geographic regions):
#              dds_obj3 <- dds[, 8:23]; design(dds_obj3) <- ~ REGION
#              Cells: Gavre_FR = 5 (ref), North = 7 (>= 7!), South = 4
#            (Note: Obj 1 ~ CONDITION + POPULATION has max_cell_n = 5 < 7;
#             Obj 2 ~ ID.N + CONDITION is paired with max_cell_n = 1 < 7)
# Shrinkage: lfcShrink(dds_obj3, coef = "REGION_North_vs_Gavre_FR" |
#            "REGION_South_vs_Gavre_FR", type = "apeglm") [verbatim in evi_DESeq2.R]
# Fix      : dds_rep <- dds_obj3
#            if ("replaceCounts" %in% assayNames(dds_rep))
#              counts(dds_rep) <- counts(dds_obj3, replaced = TRUE)
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(jsonlite)
})

cat(sprintf("Versions: DESeq2=%s, apeglm=%s, limma=%s\n",
            as.character(packageVersion("DESeq2")),
            as.character(packageVersion("apeglm")),
            as.character(packageVersion("limma"))))

edir <- Sys.getenv("PMC9434142_DATA_DIR",
                   unset = file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9434142", "extracted/evi_deseq2"))
out_json <- Sys.getenv("PMC9434142_OUT_JSON",
                       unset = file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC9434142", "replay_PMC9434142_out.json"))
dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

samples <- read.table(file.path(edir, "input/samples.txt"),
                      header = TRUE, sep = "\t", stringsAsFactors = FALSE)
files <- file.path(edir, "input/counts_extracted/counts",
                   paste0(samples$ID, "_RSEM.isoforms.results"))
stopifnot(all(file.exists(files)))

# Exact tximport(type="rsem", txIn=TRUE, txOut=TRUE) construction
r1 <- read.delim(files[1], stringsAsFactors = FALSE)
tx_ids <- r1$transcript_id
n_tx <- length(tx_ids); n_s <- length(files)
cnt <- matrix(0, nrow = n_tx, ncol = n_s, dimnames = list(tx_ids, paste0("sample", 1:n_s)))
len <- matrix(0, nrow = n_tx, ncol = n_s, dimnames = list(tx_ids, paste0("sample", 1:n_s)))
for (j in seq_along(files)) {
  d <- read.delim(files[j], stringsAsFactors = FALSE)
  stopifnot(identical(d$transcript_id, tx_ids))
  cnt[, j] <- d$expected_count
  len[, j] <- d$effective_length
}
len[len == 0] <- 1
txi <- list(counts = cnt, length = len, countsFromAbundance = "no")

sampleTable <- samples[, -1, drop = FALSE]
for (cn in colnames(sampleTable)) sampleTable[[cn]] <- factor(sampleTable[[cn]])
rownames(sampleTable) <- paste0("sample", 1:n_s)

# Verbatim prefiltering from evi_DESeq2.R -> exact published 49,779 transcripts
dds <- DESeqDataSetFromTximport(txi, sampleTable, design = ~ CONDITION)
keep <- rowSums(fpm(dds) >= 0.75) >= 7
dds <- dds[keep, ]
cat(sprintf("Prefiltered transcripts (published = 49779): %d\n", nrow(dds)))

# Verbatim Objective 3: dds[, 8:23], design = ~ REGION (Gavre_FR=5, North=7, South=4)
dds_obj3 <- dds[, 8:23]
dds_obj3$CONDITION <- droplevels(dds_obj3$CONDITION)
dds_obj3$POPULATION <- droplevels(dds_obj3$POPULATION)
dds_obj3$REGION <- droplevels(dds_obj3$REGION)
print(table(dds_obj3$REGION))
design(dds_obj3) <- ~ REGION
dds_obj3 <- DESeq(dds_obj3, quiet = TRUE)

has_rep <- "replaceCounts" %in% assayNames(dds_obj3)
n_rep <- if (has_rep) sum(mcols(dds_obj3)$replace, na.rm = TRUE) else 0L
cat(sprintf("has_replaceCounts=%s, n_replaced=%d\n", has_rep, n_rep))

dds_rep <- dds_obj3
if (has_rep) counts(dds_rep) <- counts(dds_obj3, replaced = TRUE)

# Orthogonal comparators on Objective 3 counts
cnt_obj3 <- counts(dds_obj3, normalized = FALSE)
des_mat <- model.matrix(~ REGION, data = as.data.frame(colData(dds_obj3)))
v <- voom(cnt_obj3, design = des_mat, plot = FALSE)
fit <- eBayes(lmFit(v, des_mat))
norm_cts <- counts(dds_obj3, normalized = TRUE)

calc_wilcox_auc <- function(x_num, x_den) {
  n1 <- length(x_num); n0 <- length(x_den)
  r <- rank(c(x_num, x_den))
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# Published Zenodo output tables for exact parity verification
pub_gav  <- read.table(file.path(edir, "output/obj3_LFC_MFL_GAV_p05.txt"), header = TRUE, sep = "\t")
pub_nor  <- read.table(file.path(edir, "output/obj3_LFC_MFL_NORTH_p05.txt"), header = TRUE, sep = "\t")
pub_gav2 <- read.table(file.path(edir, "output/obj3_LFC_MFL_GAV2_p05.txt"), header = TRUE, sep = "\t")
pub_sou  <- read.table(file.path(edir, "output/obj3_LFC_MFL_SOUTH_p05.txt"), header = TRUE, sep = "\t")

eval_coef <- function(coef_name, voom_col, num_lvl, pub_up, pub_dn) {
  res <- results(dds_obj3, name = coef_name)
  b <- lfcShrink(dds_obj3, coef = coef_name, type = "apeglm", quiet = TRUE)
  f <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  sig05 <- !is.na(b$padj) & b$padj < 0.05
  delta_all <- abs(b$log2FoldChange - f$log2FoldChange)
  flips_all <- which(!is.na(b$log2FoldChange) & !is.na(f$log2FoldChange) &
                       sign(b$log2FoldChange) != sign(f$log2FoldChange) &
                       b$log2FoldChange != 0 & f$log2FoldChange != 0)
  flips_sig <- intersect(flips_all, which(sig05))
  d1_sig <- sum(sig05 & delta_all >= 1, na.rm = TRUE)
  maxd_sig <- if (any(sig05)) max(delta_all[sig05], na.rm = TRUE) else 0
  maxd_all <- max(delta_all, na.rm = TRUE)

  idx_num <- which(dds_obj3$REGION == num_lvl)
  idx_den <- which(dds_obj3$REGION == "Gavre_FR")
  vlfc <- fit$coefficients[, voom_col]

  # Top shifted significant genes (e.g. |delta| >= 1)
  sig_shifted <- which(sig05 & delta_all >= 0.5)
  top_sig_shifts <- list()
  if (length(sig_shifted) > 0) {
    ord <- sig_shifted[order(-delta_all[sig_shifted])]
    for (g in head(ord, 10)) {
      gid <- rownames(b)[g]
      top_sig_shifts[[length(top_sig_shifts) + 1L]] <- list(
        transcript = gid,
        replaced = isTRUE(mcols(dds_obj3)$replace[g]),
        baseMean = round(b$baseMean[g], 2),
        unshrunk_lfc = signif(res$log2FoldChange[g], 6),
        buggy_lfc = signif(b$log2FoldChange[g], 6),
        fixed_lfc = signif(f$log2FoldChange[g], 6),
        abs_delta = signif(delta_all[g], 6),
        padj = signif(b$padj[g], 6),
        voom_lfc = signif(unname(vlfc[gid]), 6),
        wilcox_auc = round(calc_wilcox_auc(norm_cts[gid, idx_num], norm_cts[gid, idx_den]), 4),
        in_published_up = gid %in% rownames(pub_up),
        in_published_dn = gid %in% rownames(pub_dn)
      )
    }
  }

  # Published parity check (paper uses padj < 0.05 & |LFC| > 0.75)
  up_ids <- rownames(b)[sig05 & b$log2FoldChange > 0.75]
  dn_ids <- rownames(b)[sig05 & b$log2FoldChange < -0.75]
  common_up <- intersect(rownames(pub_up), rownames(b))
  max_pub_diff_up <- if (length(common_up) > 0) max(abs(pub_up[common_up, "log2FoldChange"] - b[common_up, "log2FoldChange"])) else NA_real_

  cat(sprintf("[%s] tested=%d rep=%d padj<.05=%d | up>0.75=%d (pub=%d ov=%d) dn<-0.75=%d (pub=%d ov=%d) max_pub_diff=%.5f | flips_all=%d sig05=%d d>=1_sig=%d max|d|_sig=%.4f max|d|_all=%.4f\n",
              coef_name, sum(!is.na(res$padj)), n_rep, sum(sig05),
              length(up_ids), nrow(pub_up), length(intersect(rownames(pub_up), up_ids)),
              length(dn_ids), nrow(pub_dn), length(intersect(rownames(pub_dn), dn_ids)),
              max_pub_diff_up,
              length(flips_all), length(flips_sig), d1_sig, maxd_sig, maxd_all))
  for (ts in top_sig_shifts) {
    cat(sprintf("   SIG_SHIFT %s (rep=%s): unshr=%.4f bug=%.4f fix=%.4f |d|=%.4f padj=%.3g pub_up=%s pub_dn=%s\n",
                ts$transcript, ts$replaced, ts$unshrunk_lfc, ts$buggy_lfc, ts$fixed_lfc,
                ts$abs_delta, ts$padj, ts$in_published_up, ts$in_published_dn))
  }

  list(
    coef = coef_name,
    n_numerator = length(idx_num),
    n_denominator = length(idx_den),
    n_genes_tested = sum(!is.na(res$padj)),
    n_padj_lt_05 = sum(sig05),
    n_replaced = n_rep,
    n_total_flips = length(flips_all),
    n_sig_flips = length(flips_sig),
    n_sig_delta_ge_1 = d1_sig,
    max_abs_delta_sig = round(maxd_sig, 4),
    max_abs_delta_all = round(maxd_all, 4),
    voom_fixed = 0L,
    voom_total = 0L,
    wilcox_fixed = 0L,
    wilcox_total = 0L,
    published_up_n = nrow(pub_up),
    published_up_overlap = length(intersect(rownames(pub_up), up_ids)),
    published_dn_n = nrow(pub_dn),
    published_dn_overlap = length(intersect(rownames(pub_dn), dn_ids)),
    max_abs_lfc_diff_vs_published_up = round(max_pub_diff_up, 5),
    top_sig_shifts = top_sig_shifts
  )
}

results <- list(
  pmcid = "PMC9434142",
  prefiltered_transcripts = nrow(dds),
  versions = list(
    DESeq2 = as.character(packageVersion("DESeq2")),
    apeglm = as.character(packageVersion("apeglm")),
    limma = as.character(packageVersion("limma"))
  ),
  REGION_North_vs_Gavre_FR = eval_coef("REGION_North_vs_Gavre_FR", 2, "North", pub_gav, pub_nor),
  REGION_South_vs_Gavre_FR = eval_coef("REGION_South_vs_Gavre_FR", 3, "South", pub_gav2, pub_sou)
)

write_json(results, out_json, auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved:", out_json, "\n")
