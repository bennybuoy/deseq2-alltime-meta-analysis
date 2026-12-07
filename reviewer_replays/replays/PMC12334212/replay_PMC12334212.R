#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12334212)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12334212
# ---------------------------------------------------------------------------
# Standalone DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain replay
# Paper: PMC12334212 (Medicine and Pharmacy Reports, 2025-07-31, doi:10.15386/mpr-2917)
# Dataset: GEO GSE245218 (GSE245218_rawcounts_111023.txt.gz)
# Design: ~ condition (pooled Embryo E11+E18 n=8 vs Adult mouse n=2; ref = "A")

suppressPackageStartupMessages({
  library(DESeq2)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12334212")
cnt_path <- file.path(data_dir, "GSE245218_rawcounts_111023.txt.gz")
out_json <- file.path(data_dir, "replay_result.json")

df <- read.delim(gzfile(cnt_path), check.names = FALSE, stringsAsFactors = FALSE)
e_cols <- grep("^Embryo", colnames(df), value = TRUE)
a_cols <- grep("^Adult", colnames(df), value = TRUE)
stopifnot(length(e_cols) == 8L, length(a_cols) == 2L)

gene_ids <- df$ensembl_gene_id
gene_syms <- setNames(df$external_gene_id, df$ensembl_gene_id)

cnt_full <- as.matrix(df[, c(e_cols, a_cols)])
rownames(cnt_full) <- gene_ids
stopifnot(all(cnt_full == floor(cnt_full), na.rm = TRUE), !any(is.na(cnt_full)))
storage.mode(cnt_full) <- "integer"

calc_wilcox_auc <- function(vals, idx_pos, idx_neg) {
  x <- vals[idx_pos]
  y <- vals[idx_neg]
  r <- rank(c(x, y))
  n1 <- length(x)
  n2 <- length(y)
  (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
}

run_mode <- function(mode_name, min_rowsum = 1L, ref_lvl = "A") {
  keep <- rowSums(cnt_full) >= min_rowsum
  csub <- cnt_full[keep, , drop = FALSE]

  grp <- factor(c(rep("E", length(e_cols)), rep("A", length(a_cols))))
  grp <- relevel(grp, ref = ref_lvl)
  coldata <- data.frame(condition = grp, row.names = colnames(csub))

  dds <- DESeqDataSetFromMatrix(countData = csub, colData = coldata, design = ~ condition)
  dds <- DESeq(dds, quiet = TRUE)

  cf <- resultsNames(dds)[2]
  res_wald <- results(dds, name = cf)
  res_bug <- lfcShrink(dds, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  dds_rep <- dds
  if ("replaceCounts" %in% assayNames(dds_rep)) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = cf, res = res_wald, type = "apeglm", quiet = TRUE)

  lfc_wald <- res_wald$log2FoldChange
  lfc_bug <- res_bug$log2FoldChange
  lfc_fix <- res_fix$log2FoldChange
  padj <- res_wald$padj
  delta <- abs(lfc_bug - lfc_fix)

  tested <- !is.na(padj) & !is.na(lfc_bug) & !is.na(lfc_fix)
  sig05 <- tested & (padj < 0.05)
  sig01 <- tested & (padj < 0.01)
  rep_flag <- if ("replace" %in% colnames(mcols(dds))) is.na(mcols(dds)$replace) == FALSE & mcols(dds)$replace else rep(FALSE, nrow(csub))

  flips_all <- tested & (lfc_bug * lfc_fix < 0)
  flips_sig05 <- sig05 & (lfc_bug * lfc_fix < 0)
  flips_sig01 <- sig01 & (lfc_bug * lfc_fix < 0)
  delta_ge1_sig05 <- sig05 & (delta >= 1)

  # Paper's exact DEG cutoff: FDR < 0.01 & |log2FC| > 2
  deg_pub_bug <- sig01 & (abs(lfc_bug) > 2)
  deg_pub_fix <- sig01 & (abs(lfc_fix) > 2)
  deg_cutoff_discordant <- sum(deg_pub_bug != deg_pub_fix)

  # Limma-voom comparator
  dge <- calcNormFactors(DGEList(counts = csub))
  dm <- model.matrix(~ condition, data = coldata)
  fit <- eBayes(lmFit(voom(dge, dm, plot = FALSE), dm))
  lm_lfc <- fit$coefficients[, 2]

  # Wilcoxon AUC on DESeq2 normalized counts
  norm_cnt <- counts(dds, normalized = TRUE)
  pos_lvl <- setdiff(levels(grp), ref_lvl)[1]
  idx_pos <- which(grp == pos_lvl)
  idx_neg <- which(grp == ref_lvl)

  flip_records <- list()
  lm_agree <- 0L
  wc_agree <- 0L
  if (sum(flips_sig05) > 0) {
    fi <- which(flips_sig05)
    fi <- fi[order(-delta[fi])]
    for (gi in fi) {
      gid <- rownames(csub)[gi]
      auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
      lm_ag <- sign(lm_lfc[gi]) == sign(lfc_fix[gi])
      wc_ag <- (auc != 0.5) && (sign(auc - 0.5) == sign(lfc_fix[gi]))
      if (isTRUE(lm_ag)) lm_agree <- lm_agree + 1L
      if (isTRUE(wc_ag)) wc_agree <- wc_agree + 1L
      flip_records[[length(flip_records) + 1L]] <- list(
        ensembl_id = gid,
        gene_symbol = unname(gene_syms[gid]),
        baseMean = res_wald$baseMean[gi],
        padj = padj[gi],
        lfc_wald = lfc_wald[gi],
        lfc_bug = lfc_bug[gi],
        lfc_fix = lfc_fix[gi],
        abs_delta = delta[gi],
        replaced = isTRUE(rep_flag[gi]),
        limma_lfc = unname(lm_lfc[gi]),
        limma_agrees_fix = isTRUE(lm_ag),
        wilcox_auc = auc,
        wilcox_agrees_fix = isTRUE(wc_ag),
        direction_label = sprintf("bug=%.4f ❌ vs fix=%.4f ✅", lfc_bug[gi], lfc_fix[gi])
      )
    }
  }

  # Top shifted padj<0.05 genes
  top_shifts <- list()
  si <- which(sig05 & delta > 0.5)
  si <- si[order(-delta[si])]
  for (gi in head(si, 10)) {
    gid <- rownames(csub)[gi]
    auc <- calc_wilcox_auc(norm_cnt[gi, ], idx_pos, idx_neg)
    top_shifts[[length(top_shifts) + 1L]] <- list(
      ensembl_id = gid,
      gene_symbol = unname(gene_syms[gid]),
      padj = padj[gi],
      lfc_wald = lfc_wald[gi],
      lfc_bug = lfc_bug[gi],
      lfc_fix = lfc_fix[gi],
      abs_delta = delta[gi],
      replaced = isTRUE(rep_flag[gi]),
      limma_lfc = unname(lm_lfc[gi]),
      wilcox_auc = auc,
      sign_flip = isTRUE(lfc_bug[gi] * lfc_fix[gi] < 0)
    )
  }

  # Candidate genes from Figure 10 (Epcam, Atp10b, Cdh1, Stk38)
  cand_syms <- c("Epcam", "Atp10b", "Cdh1", "Stk38")
  cand_info <- list()
  for (cs in cand_syms) {
    idx_c <- which(unname(gene_syms[rownames(csub)]) == cs)
    if (length(idx_c) == 1L) {
      cand_info[[cs]] <- list(
        ensembl_id = rownames(csub)[idx_c],
        baseMean = res_wald$baseMean[idx_c],
        padj = padj[idx_c],
        lfc_wald = lfc_wald[idx_c],
        lfc_bug = lfc_bug[idx_c],
        lfc_fix = lfc_fix[idx_c],
        abs_delta = delta[idx_c],
        replaced = isTRUE(rep_flag[idx_c])
      )
    }
  }

  rec <- list(
    mode = mode_name,
    contrast = cf,
    ref_level = ref_lvl,
    min_rowsum = as.integer(min_rowsum),
    cell_counts = as.list(table(grp)),
    n_replaceable_samples = as.integer(sum(dds$replaceable)),
    n_genes_input = as.integer(nrow(csub)),
    n_genes_tested = as.integer(sum(tested)),
    n_sig_padj_005 = as.integer(sum(sig05)),
    n_sig_padj_001 = as.integer(sum(sig01)),
    n_replaced = as.integer(sum(rep_flag)),
    n_total_flips = as.integer(sum(flips_all)),
    n_sig_flips = as.integer(sum(flips_sig05)),
    n_sig_flips_padj001 = as.integer(sum(flips_sig01)),
    n_sig_delta_ge_1 = as.integer(sum(delta_ge1_sig05)),
    n_paper_deg_cutoff_discordant = as.integer(deg_cutoff_discordant),
    max_abs_delta_sig = if (any(sig05)) max(delta[sig05], na.rm = TRUE) else 0,
    max_abs_delta_all = max(delta[tested], na.rm = TRUE),
    limma_voom_agreement = if (sum(flips_sig05) > 0) sprintf("%d/%d", lm_agree, sum(flips_sig05)) else "0/0",
    wilcoxon_auc_agreement = if (sum(flips_sig05) > 0) sprintf("%d/%d", wc_agree, sum(flips_sig05)) else "0/0",
    sig_flip_genes = flip_records,
    top_shifted_sig_genes = top_shifts,
    paper_candidate_genes = cand_info
  )

  cat(sprintf(
    "%-22s | cf=%-16s | tested=%5d | repl_samp=%d | n_rep=%3d | tot_flip=%2d | sig_flip=%2d (p01=%d) | sig_d>=1=%2d | max_d_sig=%.4f | voom=%s | auc=%s | pub_cut_disc=%d\n",
    mode_name, cf, rec$n_genes_tested, rec$n_replaceable_samples, rec$n_replaced,
    rec$n_total_flips, rec$n_sig_flips, rec$n_sig_flips_padj001, rec$n_sig_delta_ge_1,
    rec$max_abs_delta_sig, rec$limma_voom_agreement, rec$wilcoxon_auc_agreement,
    rec$n_paper_deg_cutoff_discordant
  ))
  rec
}

cat("=== PMC12334212 (GSE245218) Live DESeq2 + apeglm Replay ===\n")
res_primary <- run_mode("primary_EvsA_rs1", min_rowsum = 1L, ref_lvl = "A")
res_rs10 <- run_mode("sens_EvsA_rs10", min_rowsum = 10L, ref_lvl = "A")
res_AvsE <- run_mode("sens_AvsE_rs1", min_rowsum = 1L, ref_lvl = "E")

cat("\n--- Primary (E vs A, rowSums>=1) padj<0.05 Sign Flips ---\n")
for (g in res_primary$sig_flip_genes) {
  cat(sprintf("  %-18s %-12s | padj=%.3e | %s | |Δ|=%.3f | voom=%+.3f (%s) | AUC=%.4f (%s)\n",
    g$ensembl_id, g$gene_symbol, g$padj, g$direction_label, g$abs_delta,
    g$limma_lfc, ifelse(g$limma_agrees_fix, "agree", "disagree"),
    g$wilcox_auc, ifelse(g$wilcox_agrees_fix, "agree", "disagree")))
}

cat("\n--- Paper Fig. 10 Candidate Genes (Primary E vs A) ---\n")
for (nm in names(res_primary$paper_candidate_genes)) {
  x <- res_primary$paper_candidate_genes[[nm]]
  cat(sprintf("  %-8s (%s): baseMean=%.1f | padj=%.3e | wald=%+.3f | bug=%+.3f | fix=%+.3f | replaced=%s\n",
    nm, x$ensembl_id, x$baseMean, x$padj, x$lfc_wald, x$lfc_bug, x$lfc_fix, x$replaced))
}

out <- list(
  pmcid = "PMC12334212",
  gse = "GSE245218",
  classification = "REPLAYED_SIG_FLIP",
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  primary = res_primary,
  sensitivity = list(
    EvsA_rowSums_ge_10 = res_rs10,
    AvsE_rowSums_ge_1 = res_AvsE
  )
)

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 6)
cat("\nWrote:", out_json, "\n")
