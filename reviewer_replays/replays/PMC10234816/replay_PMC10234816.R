#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC10234816)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC10234816
# ---------------------------------------------------------------------------
# Replay audit of PMC10234816 (Nature Microbiology 2023, DOI: 10.1038/s41564-023-01393-z)
# Title: Atlas of mRNA translation and decay for bacteria
# Data & Code: GitHub lilit-nersisyan/Atlas-of-mRNA-translation-and-decay-for-bacteria
#   (gsea/tr_descriptors.zip, gsea/go/{ecol,bsub}/ref/transcript_assembly.txt, verbatim gsea/stress_FPI-DEG.Rmd)
# Design: ~ Group per species:
#   - E. coli (ecol): ctr n=9 (>=7!), cam n=6, frag n=3, hs n=3, mup n=3 (24 samples; ctr replaceable)
#   - B. subtilis (bsub): ctr n=8 (>=7!), cam n=5, frag n=3, salt n=3, stat24 n=3, stat48 n=3, statd8 n=3, hs n=3, mup n=2 (33 samples; ctr replaceable)
# Shrinkage: lfcShrink(dds, coef=paste0("Group_", expr_group, "_vs_", ctrl_group), type="apeglm", lfcThreshold=log2(2))

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC10234816")
out_json <- if (length(args) >= 2) args[2] else file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC10234816", "replay_output.json")

cat("=== Replay PMC10234816 (Nat Microbiol 2023; verbatim gsea/stress_FPI-DEG.Rmd) ===\n")
cat("R:", R.version.string, "DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")),
    "limma:", as.character(packageVersion("limma")), "\n")

calc_auc <- function(x_case, x_ctrl) {
  r <- rank(c(x_case, x_ctrl))
  n1 <- length(x_case); n0 <- length(x_ctrl)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

run_species <- function(sp, ctrl_group = "ctr") {
  cat("\n============================================================\n")
  cat("Species:", sp, "\n")
  ta_path <- file.path(data_dir, "go", sp, "ref", "transcript_assembly.txt")
  ta <- read.table(ta_path, check.names = FALSE, sep = "\t", header = TRUE)
  genes <- unlist(lapply(rownames(ta), function(x) sub("_", "", sub("gene-", "", x))))
  # Also read genes.txt if available for protein/gene symbols
  gmap_path <- file.path(data_dir, "go", sp, "ref", "genes.txt")
  sym_map <- setNames(genes, genes)
  if (file.exists(gmap_path)) {
    gm <- read.table(gmap_path, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE, quote = "")
    if ("gene" %in% colnames(gm)) {
      s <- ifelse(is.na(gm$gene) | gm$gene == "", rownames(gm), as.character(gm$gene))
      sym_map <- setNames(s, rownames(gm))
    }
  }

  files <- sort(list.files(file.path(data_dir, "tr_descriptors", sp),
                           pattern = "transcript_descriptors.txt$", recursive = TRUE, full.names = TRUE))
  snames <- sapply(files, function(f) basename(dirname(dirname(f))))
  cnt <- matrix(0L, nrow = length(genes), ncol = length(files), dimnames = list(genes, snames))
  for (j in seq_along(files)) {
    tdf <- read.table(files[j], sep = "\t", header = TRUE)
    stopifnot(nrow(tdf) == length(genes))
    cnt[, j] <- as.integer(tdf$NumOfReadsDownsampled)
  }

  grp_raw <- sapply(snames, function(x) sub("-", "", strsplit(x, "_")[[1]][2]))
  col_df <- data.frame(sample = snames, Group = relevel(factor(grp_raw), ref = ctrl_group),
                       row.names = snames, stringsAsFactors = FALSE)
  tab <- table(col_df$Group)
  cat("Group sizes:\n"); print(tab)

  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = col_df, design = ~ Group)
  dds <- DESeq(dds, quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) counts(dds_rep) <- counts(dds, replaced = TRUE)

  raw_c <- counts(dds, replaced = FALSE)
  rep_c <- if (has_rep) counts(dds, replaced = TRUE) else raw_c
  replaced_flag <- rowSums(raw_c != rep_c) > 0
  norm_c <- counts(dds, normalized = TRUE)

  # limma-voom on full ~ Group design
  keep_v <- rowSums(raw_c) > 0
  dge <- calcNormFactors(DGEList(counts = raw_c[keep_v, , drop = FALSE]))
  des <- model.matrix(~ Group, data = col_df)
  v <- voom(dge, des, plot = FALSE)
  fit <- eBayes(lmFit(v, des))

  expr_groups <- setdiff(levels(col_df$Group), ctrl_group)
  contrasts_out <- list()
  for (eg in expr_groups) {
    coef_name <- paste0("Group_", eg, "_vs_", ctrl_group)
    stopifnot(coef_name %in% resultsNames(dds))
    res_mle <- results(dds, name = coef_name)
    # Exact stress_FPI-DEG.Rmd call: lfcShrink(..., type="apeglm", lfcThreshold=log2(2))
    res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", lfcThreshold = log2(2), quiet = TRUE)
    res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", lfcThreshold = log2(2), quiet = TRUE)

    tt <- topTable(fit, coef = paste0("Group", eg), number = Inf, sort.by = "none")
    voom_lfc <- setNames(rep(NA_real_, nrow(dds)), rownames(dds))
    voom_lfc[rownames(tt)] <- tt$logFC

    idx1 <- which(col_df$Group == eg)
    idx0 <- which(col_df$Group == ctrl_group)

    tested <- !is.na(res_mle$padj) & !is.na(res_bug$log2FoldChange) & !is.na(res_fix$log2FoldChange)
    sig05 <- tested & (res_mle$padj < 0.05)
    sval005 <- tested & !is.na(res_bug$svalue) & (res_bug$svalue < 0.005)
    delta <- res_fix$log2FoldChange - res_bug$log2FoldChange
    flips_all <- tested & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
    flips_sig <- sig05 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
    flips_sval <- sval005 & (sign(res_bug$log2FoldChange) * sign(res_fix$log2FoldChange) < 0)
    sig_d1 <- sig05 & (abs(delta) >= 1)

    flip_idx <- which(flips_sig)
    n_flips_sig <- length(flip_idx)
    voom_fix <- NA_integer_; wilcox_fix <- NA_integer_; wilcox_ties <- NA_integer_
    top_flips <- data.frame()

    if (n_flips_sig > 0) {
      aucs <- sapply(flip_idx, function(i) calc_auc(norm_c[i, idx1], norm_c[i, idx0]))
      s_fix <- sign(res_fix$log2FoldChange[flip_idx])
      s_voom <- sign(voom_lfc[flip_idx])
      s_auc <- sign(aucs - 0.5)
      voom_fix <- sum(s_voom == s_fix, na.rm = TRUE)
      wilcox_fix <- sum(s_auc == s_fix, na.rm = TRUE)
      wilcox_ties <- sum(s_auc == 0, na.rm = TRUE)
      gids <- rownames(dds)[flip_idx]
      top_flips <- data.frame(
        gene = gids,
        symbol = unname(sym_map[gids]),
        baseMean = as.numeric(res_mle$baseMean[flip_idx]),
        mle_lfc = as.numeric(res_mle$log2FoldChange[flip_idx]),
        buggy_lfc = as.numeric(res_bug$log2FoldChange[flip_idx]),
        fixed_lfc = as.numeric(res_fix$log2FoldChange[flip_idx]),
        delta_lfc = as.numeric(delta[flip_idx]),
        padj = as.numeric(res_mle$padj[flip_idx]),
        svalue_buggy = as.numeric(res_bug$svalue[flip_idx]),
        svalue_fixed = as.numeric(res_fix$svalue[flip_idx]),
        voom_lfc = as.numeric(voom_lfc[flip_idx]),
        wilcox_auc = as.numeric(aucs),
        stringsAsFactors = FALSE
      )
      top_flips <- top_flips[order(top_flips$padj, -abs(top_flips$delta_lfc)), ]
    }

    max_d_sig <- if (any(sig05)) max(abs(delta[sig05]), na.rm = TRUE) else 0
    max_d_all <- if (any(tested)) max(abs(delta[tested]), na.rm = TRUE) else 0

    cat(sprintf("  [%s vs %s (%dv%d)] tested=%d sig05=%d repl=%d flips_all=%d flips_sig05=%d flips_sval005=%d sig_d>=1=%d max|d|_sig=%.4f max|d|_all=%.4f voom=%s/%d auc=%s/%d\n",
                eg, ctrl_group, length(idx1), length(idx0), sum(tested), sum(sig05), sum(replaced_flag),
                sum(flips_all), n_flips_sig, sum(flips_sval), sum(sig_d1), max_d_sig, max_d_all,
                as.character(voom_fix), n_flips_sig, as.character(wilcox_fix), n_flips_sig))
    if (n_flips_sig > 0) print(head(top_flips, 10))

    contrasts_out[[paste0(eg, "_vs_", ctrl_group)]] <- list(
      coef = coef_name,
      n_case = length(idx1),
      n_ctrl = length(idx0),
      n_genes_tested = sum(tested),
      n_sig05 = sum(sig05),
      n_replaced = sum(replaced_flag),
      n_total_flips = sum(flips_all),
      n_sig_flips = n_flips_sig,
      n_sval005_flips = sum(flips_sval),
      n_sig_delta_ge_1 = sum(sig_d1),
      max_abs_delta_sig = max_d_sig,
      max_abs_delta_all = max_d_all,
      voom_fixed = voom_fix,
      voom_total = n_flips_sig,
      wilcox_fixed = wilcox_fix,
      wilcox_total = n_flips_sig,
      wilcox_ties = wilcox_ties,
      top_sig_flips = head(top_flips, 20)
    )
  }

  list(
    species = sp,
    n_samples = ncol(dds),
    n_genes_input = nrow(dds),
    group_counts = as.list(tab),
    has_replace_counts = has_rep,
    n_replaced = sum(replaced_flag),
    contrasts = contrasts_out
  )
}

res_ecol <- run_species("ecol", "ctr")
res_bsub <- run_species("bsub", "ctr")

out <- list(
  pmcid = "PMC10234816",
  doi = "10.1038/s41564-023-01393-z",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  species = list(ecol = res_ecol, bsub = res_bsub)
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)
write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)
cat("\nWrote", out_json, "\n")
