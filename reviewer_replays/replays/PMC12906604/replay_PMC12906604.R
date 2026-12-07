#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12906604)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12906604
# ---------------------------------------------------------------------------
# Standalone replay audit of PMC12906604 (Turk & Kirchhof, J Cutan Med Surg 2025)
# DOI: 10.1177/12034754251355199
# DESeq2 lfcShrink(type = "apeglm") Cook's-replacement split-brain audit
#
# Datasets (5 of 6 GEO series with open raw integer counts; GSE230200 only has 8 healthy controls as TPM/Voom):
#   Model A (Sensitivity 1 - Pure GEO author-deposited integer counts, zero recount3 scaling):
#     - GSE121212_readcount.txt.gz (n = 93: 38 healthy, 28 lesional, 27 non_lesional), ~ sex + condition, all 3 contrasts
#   Model B (Primary - Uniform recount3 GENCODE v26 3-cohort QC-pass: >=15M input reads & >=70% uniquely mapped):
#     - GSE63980 (SRP035988 + SRP050971) + GSE121212 (SRP165679) + GSE107871 (SRP126422, skin biopsies)
#     - n = 242 (101 healthy, 103 lesional, 38 non_lesional), ~ sex + condition, all 3 contrasts
#   Model C (Sensitivity 2 - Study-adjusted on Uniform recount3 QC-pass):
#     - n = 242, ~ study + sex + condition (lesional vs healthy)
#   (Note: GSE142582_mRNA_counts.txt.gz contains coding mRNAs only [lncRNAs incl. XIST in separate file];
#    GSE193309_count_matrix.csv.gz contributes healthy controls only; GSE230200 provides TPM/Voom floats only.)
#
# Sex annotation: XIST-inferred categorical sex (XIST CPM >= 10 -> female, < 10 -> male), matching PMC12906604.

suppressPackageStartupMessages({
  library(data.table)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

t0 <- proc.time()[3]
log_msg <- function(...) {
  cat(sprintf("[%6.1fs] ", proc.time()[3] - t0), paste0(...), "\n", sep = "")
  flush.console()
}

base_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12906604")

# --- Helper: Parse GEO series matrix ---
parse_sm <- function(path) {
  lines <- readLines(gzfile(path), warn = FALSE)
  get_row <- function(pref) {
    idx <- grep(paste0("^", pref, "\t"), lines)
    if (length(idx) == 0) return(NULL)
    lapply(idx, function(i) gsub('^"|"$', "", strsplit(lines[i], "\t")[[1]][-1]))
  }
  gsms <- get_row("!Sample_geo_accession")[[1]]
  titles <- get_row("!Sample_title")[[1]]
  chars <- get_row("!Sample_characteristics_ch1")
  dt <- data.table(gsm = gsms, title = titles)
  for (k in seq_along(chars)) dt[[paste0("char", k)]] <- chars[[k]]
  copy(dt)
}

# --- Parse GENCODE v26 GTF gene_id -> gene_name ---
gtf <- fread(file.path(base_dir, "human.gene_sums.G026.gtf.gz"), sep = "\t", header = FALSE)
gmap <- data.table(
  gene_id = sub('.*gene_id "([^"]+)".*', "\\1", gtf$V9),
  gene_name = sub('.*gene_name "([^"]+)".*', "\\1", gtf$V9)
)
gmap_vec <- setNames(gmap$gene_name, gmap$gene_id)

# --- Helper: Load recount3 SRPs and convert bp gene_sums to integer fragment/read counts ---
load_r3_gsm <- function(srps) {
  mats <- list()
  metas <- list()
  for (srp in srps) {
    gs <- fread(file.path(base_dir, paste0("recount3_", srp, "_gene_sums.gz")), skip = 2)
    qc <- fread(file.path(base_dir, paste0("recount3_", srp, "_recount_qc.gz")))
    sra <- fread(file.path(base_dir, paste0("recount3_", srp, "_sra.gz")))
    m <- merge(
      sra[, .(external_id, sample_title, experiment_title, library_layout)],
      qc[, .(
        external_id,
        in_reads = `star.number_of_input_reads`,
        uniq_pct = `star.uniquely_mapped_reads_%`,
        avg_map  = `star.average_mapped_length`
      )],
      by = "external_id"
    )
    m[, gsm := sub("^(GSM\\d+):.*", "\\1", experiment_title)]
    srrs <- intersect(m$external_id, names(gs))
    m <- m[match(srrs, external_id)]
    mat <- as.matrix(gs[, ..srrs])
    rownames(mat) <- gs$gene_id
    # Official recount3 fragment/read count conversion: round(bp_coverage_sum / avg_mapped_length)
    mat <- round(sweep(mat, 2, m$avg_map, "/"))
    storage.mode(mat) <- "integer"
    mats[[srp]] <- mat
    metas[[srp]] <- m
  }
  mat_all <- do.call(cbind, mats)
  meta_all <- rbindlist(metas)
  ugsm <- unique(meta_all$gsm)
  if (length(ugsm) < ncol(mat_all)) {
    grp <- match(meta_all$gsm, ugsm)
    mat_gsm <- t(rowsum(t(mat_all), group = grp))
    colnames(mat_gsm) <- ugsm
    storage.mode(mat_gsm) <- "integer"
    meta_gsm <- meta_all[, .(
      in_reads = sum(in_reads, na.rm = TRUE),
      uniq_pct = weighted.mean(uniq_pct, in_reads, na.rm = TRUE),
      library_layout = library_layout[1]
    ), by = gsm]
    meta_gsm <- meta_gsm[match(ugsm, gsm)]
  } else {
    mat_gsm <- mat_all
    colnames(mat_gsm) <- meta_all$gsm
    meta_gsm <- meta_all[, .(gsm, in_reads, uniq_pct, library_layout)]
  }
  list(mat = mat_gsm, meta = copy(meta_gsm))
}

# --- Helper: Run complete buggy vs fixed DESeq2 + apeglm + limma-voom + Wilcoxon AUC audit ---
audit_contrast <- function(dds, dds_rep, coef_name, grp_num, grp_den, cond_col = "condition",
                           design_formula = ~ sex + condition, gene_sym_map = NULL) {
  log_msg("  Running lfcShrink(apeglm) buggy vs fixed for ", coef_name, " ...")
  res_raw <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, type = "apeglm", quiet = TRUE)
  res_fix <- lfcShrink(dds_rep, coef = coef_name, type = "apeglm", quiet = TRUE)

  tested <- !is.na(res_raw$padj)
  n_tested <- sum(tested)
  n_rep <- if ("replaceCounts" %in% assayNames(dds)) sum(mcols(dds)$replace, na.rm = TRUE) else 0L
  n_rep_tested <- if ("replaceCounts" %in% assayNames(dds)) sum(mcols(dds)$replace & tested, na.rm = TRUE) else 0L

  lfc_b <- res_bug$log2FoldChange
  lfc_f <- res_fix$log2FoldChange
  padj  <- res_raw$padj
  delta <- lfc_f - lfc_b

  total_flips <- tested & !is.na(lfc_b) & !is.na(lfc_f) & (sign(lfc_b) != sign(lfc_f)) & (lfc_b != 0) & (lfc_f != 0)
  sig_flips   <- total_flips & (padj < 0.05)
  sig_d1      <- tested & (padj < 0.05) & !is.na(delta) & (abs(delta) >= 1)
  sig_idx     <- which(tested & padj < 0.05 & !is.na(delta))
  max_abs_d_sig <- if (length(sig_idx) > 0) max(abs(delta[sig_idx])) else 0
  max_abs_d_all <- max(abs(delta[tested & !is.na(delta)]), na.rm = TRUE)

  flip_idx <- which(sig_flips)
  voom_agree_fix <- 0L
  voom_agree_bug <- 0L
  wilcox_agree_fix <- 0L
  wilcox_agree_bug <- 0L
  flip_table <- data.frame()

  if (length(flip_idx) > 0) {
    # limma-voom with exact same design matrix
    dge <- DGEList(counts = counts(dds, normalized = FALSE))
    dge <- calcNormFactors(dge)
    mm <- model.matrix(design_formula, data = as.data.frame(colData(dds)))
    v <- voom(dge, mm, plot = FALSE)
    fit <- eBayes(lmFit(v, mm))
    mm_col <- paste0(cond_col, grp_num)
    voom_lfc <- fit$coefficients[flip_idx, mm_col]

    # Wilcoxon AUC on counts(dds, normalized = TRUE)
    nc <- counts(dds, normalized = TRUE)
    idx_num <- which(as.character(colData(dds)[[cond_col]]) == grp_num)
    idx_den <- which(as.character(colData(dds)[[cond_col]]) == grp_den)
    n1 <- length(idx_num)
    n0 <- length(idx_den)
    aucs <- vapply(flip_idx, function(i) {
      x <- nc[i, idx_num]
      y <- nc[i, idx_den]
      r <- rank(c(x, y))
      u <- sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2
      u / (n1 * n0)
    }, numeric(1))

    voom_dir <- sign(voom_lfc)
    wilcox_dir <- sign(aucs - 0.5)
    fix_dir <- sign(lfc_f[flip_idx])
    bug_dir <- sign(lfc_b[flip_idx])

    voom_agree_fix <- sum(voom_dir == fix_dir, na.rm = TRUE)
    voom_agree_bug <- sum(voom_dir == bug_dir, na.rm = TRUE)
    wilcox_agree_fix <- sum(wilcox_dir == fix_dir, na.rm = TRUE)
    wilcox_agree_bug <- sum(wilcox_dir == bug_dir, na.rm = TRUE)

    gids <- rownames(dds)[flip_idx]
    syms <- if (!is.null(gene_sym_map)) unname(gene_sym_map[gids]) else gids
    syms[is.na(syms)] <- gids[is.na(syms)]

    raw_c <- counts(dds, normalized = FALSE)[flip_idx, , drop = FALSE]
    rep_c <- counts(dds, replaced = TRUE)[flip_idx, , drop = FALSE]
    max_raw <- apply(raw_c, 1, max)
    max_rep <- apply(rep_c, 1, max)
    n_cells_rep <- rowSums(raw_c != rep_c)

    flip_table <- data.frame(
      gene_id = gids,
      symbol = syms,
      padj = padj[flip_idx],
      lfc_mle = res_raw$log2FoldChange[flip_idx],
      lfc_buggy = lfc_b[flip_idx],
      lfc_fixed = lfc_f[flip_idx],
      abs_delta = abs(delta[flip_idx]),
      voom_lfc = as.numeric(voom_lfc),
      wilcox_auc = as.numeric(aucs),
      voom_agrees_fixed = (voom_dir == fix_dir),
      wilcox_agrees_fixed = (wilcox_dir == fix_dir),
      n_samples_replaced = as.integer(n_cells_rep),
      max_raw_count = as.integer(max_raw),
      max_replaced_count = as.integer(max_rep),
      stringsAsFactors = FALSE
    )
    flip_table <- flip_table[order(-flip_table$abs_delta), ]
  }

  log_msg(sprintf("  [%-35s] tested=%5d rep=%4d flips=%4d sig05_flips=%3d sig|d|>=1=%3d max|d|_sig=%7.4f voom=%d/%d wilcox=%d/%d",
                  coef_name, n_tested, n_rep, sum(total_flips), sum(sig_flips), sum(sig_d1),
                  max_abs_d_sig, voom_agree_fix, sum(sig_flips), wilcox_agree_fix, sum(sig_flips)))
  if (nrow(flip_table) > 0) {
    print(head(flip_table[, c("symbol", "padj", "lfc_buggy", "lfc_fixed", "abs_delta", "voom_lfc", "wilcox_auc", "n_samples_replaced", "max_raw_count", "max_replaced_count")], 6), row.names = FALSE)
    flush.console()
  }

  list(
    coef = coef_name,
    n_genes_tested = as.integer(n_tested),
    n_replaced = as.integer(n_rep),
    n_replaced_tested = as.integer(n_rep_tested),
    n_total_flips = as.integer(sum(total_flips)),
    n_sig_flips = as.integer(sum(sig_flips)),
    n_sig_delta_ge_1 = as.integer(sum(sig_d1)),
    max_abs_delta_sig = round(max_abs_d_sig, 4),
    max_abs_delta_all = round(max_abs_d_all, 4),
    voom_agree_fixed = as.integer(voom_agree_fix),
    voom_agree_buggy = as.integer(voom_agree_bug),
    wilcox_agree_fixed = as.integer(wilcox_agree_fix),
    wilcox_agree_buggy = as.integer(wilcox_agree_bug),
    res_raw = res_raw,
    res_bug = res_bug,
    res_fix = res_fix,
    top_flips = head(flip_table, 15)
  )
}

run_model <- function(mat, meta, label, design_formula = ~ sex + condition,
                      gene_sym_map = NULL, all_three_contrasts = TRUE) {
  log_msg("====================================================================")
  log_msg("MODEL: ", label, " | N = ", ncol(mat))
  print(table(meta$sex, meta$condition))
  flush.console()

  keep <- rowSums(mat >= 10) >= 5
  mat_f <- mat[keep, , drop = FALSE]
  log_msg("Genes passing rowSums(counts>=10)>=5: ", nrow(mat_f))

  cd <- as.data.frame(meta)
  rownames(cd) <- colnames(mat_f)
  cd$sex <- factor(cd$sex, levels = c("male", "female"))
  if ("study" %in% names(cd)) cd$study <- factor(cd$study)

  cd$condition <- factor(cd$condition, levels = c("healthy", "non_lesional", "lesional"))
  log_msg("Fitting DESeq2 (ref = healthy) ...")
  dds_h <- DESeqDataSetFromMatrix(mat_f, cd, design = design_formula)
  dds_h <- DESeq(dds_h, quiet = TRUE)
  dds_h_rep <- dds_h
  if ("replaceCounts" %in% assayNames(dds_h_rep)) {
    counts(dds_h_rep) <- counts(dds_h, replaced = TRUE)
  }

  c_lh <- audit_contrast(dds_h, dds_h_rep, "condition_lesional_vs_healthy", "lesional", "healthy",
                         design_formula = design_formula, gene_sym_map = gene_sym_map)

  c_nlh <- NULL
  c_lnl <- NULL
  if (all_three_contrasts) {
    c_nlh <- audit_contrast(dds_h, dds_h_rep, "condition_non_lesional_vs_healthy", "non_lesional", "healthy",
                            design_formula = design_formula, gene_sym_map = gene_sym_map)
    cd$condition <- factor(cd$condition, levels = c("non_lesional", "healthy", "lesional"))
    log_msg("Fitting DESeq2 (ref = non_lesional) ...")
    dds_nl <- DESeqDataSetFromMatrix(mat_f, cd, design = design_formula)
    dds_nl <- DESeq(dds_nl, quiet = TRUE)
    dds_nl_rep <- dds_nl
    if ("replaceCounts" %in% assayNames(dds_nl_rep)) {
      counts(dds_nl_rep) <- counts(dds_nl, replaced = TRUE)
    }
    c_lnl <- audit_contrast(dds_nl, dds_nl_rep, "condition_lesional_vs_non_lesional", "lesional", "non_lesional",
                            design_formula = design_formula, gene_sym_map = gene_sym_map)
  }

  # Published endocannabinoid receptor target gene cross-check
  targets <- c("CNR2", "GPR12", "PPARG", "PPARA", "PPARD", "TRPV4", "TRPV3", "TRPA1", "HTR1A", "HTR3A", "HTR3B", "GPR18", "ADORA2A")
  if (!is.null(gene_sym_map)) {
    r_syms <- unname(gene_sym_map[rownames(c_lh$res_bug)])
    t_idx <- match(targets, r_syms)
  } else {
    t_idx <- match(targets, rownames(c_lh$res_bug))
  }
  valid <- !is.na(t_idx)
  tgt_df <- data.frame(
    gene = targets[valid],
    LH_bug  = round(c_lh$res_bug$log2FoldChange[t_idx[valid]], 3),
    LH_fix  = round(c_lh$res_fix$log2FoldChange[t_idx[valid]], 3),
    LH_padj = signif(c_lh$res_raw$padj[t_idx[valid]], 3),
    LNL_bug = if (!is.null(c_lnl)) round(c_lnl$res_bug$log2FoldChange[t_idx[valid]], 3) else NA_real_,
    LNL_fix = if (!is.null(c_lnl)) round(c_lnl$res_fix$log2FoldChange[t_idx[valid]], 3) else NA_real_,
    LNL_padj = if (!is.null(c_lnl)) signif(c_lnl$res_raw$padj[t_idx[valid]], 3) else NA_real_,
    NLH_padj = if (!is.null(c_nlh)) signif(c_nlh$res_raw$padj[t_idx[valid]], 3) else NA_real_,
    replaced = as.logical(mcols(dds_h)$replace[t_idx[valid]]),
    stringsAsFactors = FALSE
  )
  cat("  Published Endocannabinoid Target Gene Cross-Check:\n")
  print(tgt_df, row.names = FALSE)
  flush.console()

  strip_res <- function(x) if (is.null(x)) NULL else x[setdiff(names(x), c("res_raw", "res_bug", "res_fix"))]
  list(
    label = label,
    n_samples = ncol(mat_f),
    cell_counts = as.list(as.data.frame.matrix(table(meta$sex, meta$condition))),
    condition_counts = as.list(table(meta$condition)),
    contrasts = list(
      lesional_vs_healthy = strip_res(c_lh),
      lesional_vs_non_lesional = strip_res(c_lnl),
      non_lesional_vs_healthy = strip_res(c_nlh)
    ),
    target_genes = tgt_df
  )
}

# ====================================================================
# MODEL A (Sensitivity 1): Pure GEO GSE121212_readcount.txt.gz (n=93)
# ====================================================================
log_msg("Loading GSE121212 pure GEO author counts...")
sm12 <- parse_sm(file.path(base_dir, "GSE121212_series_matrix.txt.gz"))
sm12 <- copy(sm12[char1 %in% c("patient's condition: CTRL", "patient's condition: PSO")])
sm12[, condition := fifelse(grepl("healthy", char2), "healthy",
                    fifelse(grepl("non-lesional", char2), "non_lesional", "lesional"))]
sm12[, study := "GSE121212"]

geo12 <- fread(file.path(base_dir, "GSE121212_readcount.txt.gz"))
setnames(geo12, 1, "gene_name")
geo12_agg <- geo12[, lapply(.SD, sum), by = gene_name]
cols12 <- intersect(sm12$title, names(geo12_agg))
mat12 <- as.matrix(geo12_agg[, ..cols12])
rownames(mat12) <- geo12_agg$gene_name
storage.mode(mat12) <- "integer"
m12 <- copy(sm12[match(cols12, title)])
xist12 <- mat12["XIST", ] / colSums(mat12) * 1e6
log_msg(sprintf("XIST CPM check (GSE121212 n=93): <5: %d, 5-20: %d, >20: %d",
                sum(xist12 < 5), sum(xist12 >= 5 & xist12 <= 20), sum(xist12 > 20)))
m12[, sex := factor(ifelse(xist12 >= 10, "female", "male"), levels = c("male", "female"))]

out_geo12 <- run_model(mat12, m12, "Sensitivity 1: Pure GEO GSE121212_readcount.txt.gz n=93 (~ sex + condition)",
                       design_formula = ~ sex + condition, gene_sym_map = NULL, all_three_contrasts = TRUE)

# ====================================================================
# MODEL B (Primary): Uniform recount3 3-cohort QC-pass (n=242)
# ====================================================================
log_msg("Loading uniform recount3 3-cohort GENCODE v26 data (GSE63980 + GSE121212 + GSE107871)...")
r63 <- load_r3_gsm(c("SRP035988", "SRP050971"))
r12 <- load_r3_gsm("SRP165679")
r10 <- load_r3_gsm("SRP126422")

sm63 <- parse_sm(file.path(base_dir, "GSE63980_series_matrix.txt.gz"))
sm63[, condition := fifelse(grepl("normal", char1, ignore.case = TRUE), "healthy",
                    fifelse(grepl("uninvolved", char1, ignore.case = TRUE), "non_lesional", "lesional"))]
sm63[, study := "GSE63980"]

sm10 <- parse_sm(file.path(base_dir, "GSE107871_series_matrix.txt.gz"))
sm10 <- copy(sm10[grepl("Skin biopsy", char1)])
sm10[, condition := fifelse(grepl("normal", char2), "healthy",
                    fifelse(grepl("uninvolved", char2), "non_lesional", "lesional"))]
sm10[, study := "GSE107871"]

m_r3 <- rbind(
  merge(sm63[, .(gsm, study, condition)], r63$meta, by = "gsm"),
  merge(sm12[, .(gsm, study, condition)], r12$meta, by = "gsm"),
  merge(sm10[, .(gsm, study, condition)], r10$meta, by = "gsm")
)
mat_r3 <- cbind(
  r63$mat[, m_r3[study == "GSE63980", gsm]],
  r12$mat[, m_r3[study == "GSE121212", gsm]],
  r10$mat[, m_r3[study == "GSE107871", gsm]]
)
m_r3 <- copy(m_r3[match(colnames(mat_r3), gsm)])
m_r3[, pass_qc := (in_reads >= 15e6) & (uniq_pct >= 70)]

xist_id <- gmap[gene_name == "XIST", gene_id][1]
xist_cpm <- mat_r3[xist_id, ] / colSums(mat_r3) * 1e6
log_msg(sprintf("XIST CPM check (recount3 n=321): <5: %d, 5-20: %d, >20: %d",
                sum(xist_cpm < 5), sum(xist_cpm >= 5 & xist_cpm <= 20), sum(xist_cpm > 20)))
m_r3[, sex := factor(ifelse(xist_cpm >= 10, "female", "male"), levels = c("male", "female"))]

idx_qc <- which(m_r3$pass_qc)
out_r3_qc <- run_model(mat_r3[, idx_qc], m_r3[idx_qc],
                       "Primary: Uniform recount3 3-cohort QC-pass n=242 (~ sex + condition)",
                       design_formula = ~ sex + condition, gene_sym_map = gmap_vec, all_three_contrasts = TRUE)

# ====================================================================
# MODEL C (Sensitivity 2): Study-adjusted (~ study + sex + condition) on QC-pass (n=242)
# ====================================================================
out_r3_study <- run_model(mat_r3[, idx_qc], m_r3[idx_qc],
                          "Sensitivity 2: Uniform recount3 QC-pass n=242 (~ study + sex + condition)",
                          design_formula = ~ study + sex + condition, gene_sym_map = gmap_vec, all_three_contrasts = FALSE)

# Save structured JSON summary
summary_out <- list(
  pmcid = "PMC12906604",
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  primary_recount3_qc = out_r3_qc,
  sensitivity_pure_geo_GSE121212 = out_geo12,
  sensitivity_recount3_study_adj = out_r3_study
)
write_json(summary_out, file.path(base_dir, "replay_PMC12906604_summary.json"),
           auto_unbox = TRUE, pretty = TRUE, digits = 6)
log_msg("DONE. Wrote ", file.path(base_dir, "replay_PMC12906604_summary.json"))
