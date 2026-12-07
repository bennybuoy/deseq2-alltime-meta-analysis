#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12589138)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12589138
# ---------------------------------------------------------------------------
# Standalone DESeq2 Cook's-replacement split-brain replay for PMC12589138
# Paper: Kaplan et al., Nature 2025 (DOI: 10.1038/s41586-025-08603-0, PMID: 40044853)
#        Peer-reviewed version of bioRxiv preprint PMC10849564.
# Author pipeline: https://github.com/harriskap/POA-development
#        08__sexDEG_analysis/excitatory_plusCtrls_pseudo.Rmd (L144-175, L200-242, L355-430)
#        08__sexDEG_analysis/inhibitory_plusCtrls_pseudo.Rmd (L144-175, L200-242, L355-430)
# Raw data: GEO GSE280964 (20 Seurat .RDS objects: 10 excitatory + 10 inhibitory)
#
# Exact author DESeq2 + apeglm specification:
#   - Filter out y_chromosome_and_x_inactivation_genes.csv, ^mt-, and ^Rps|Rrpl
#   - Group ages into e16-e18-p0, p4-p10, p18-p28, p65
#   - Aggregate raw integer UMI counts per (age_window + cell_type, sample_id)
#   - Per cluster (n_samples >= 4):
#       dds <- DESeqDataSetFromMatrix(cluster_counts, colData = cluster_metadata, design = ~ group_id)
#       dds <- DESeq(dds)
#       res <- results(dds, name = "group_id_male_vs_female", alpha = 0.05)
#       res_bug <- lfcShrink(dds, coef = "group_id_male_vs_female", res = res, type = "apeglm")
#   - Fixed control:
#       dds_rep <- dds
#       counts(dds_rep) <- counts(dds, replaced = TRUE)
#       res_fix <- lfcShrink(dds_rep, coef = "group_id_male_vs_female", res = res, type = "apeglm")
#
# Published primary cohort (Extended Data Fig. 9b legend: "N = 6-7 female and 6 male samples at each age,
#   excepting P65 with 3 female and 5 male samples"; Extended Data Fig. 9g pixel-verified 6F/6M columns at
#   P4+P10 and P18+P28; Fig. 4e 14-cluster sexDEG totals E16-P0=63, P4-P10=613 [+550 vs pub +547], P18-P28=336):
#   - cohort_2023_no_oct_nov: E16-E18-P0 = 7F vs 6M (crosses n>=7 across 124 clusters!), P4-P10 = 6F vs 6M, P18-P28 = 6F vs 6M
# Sensitivity cohorts (additional late-2023 and May-2024 revision control samples deposited in GSE280964):
#   - cohort_2023_plusCtrls:  adds oct23 trpc2 P10 & nov23 piezo2 P18 ctrls (E16-P0 7F/6M, P4-P10 7F/7M, P18-P28 8F/6M)
#   - cohort_all_2023_2024:   adds May-2024 darkrear normal_reared & cnga2 ctrls (E16-P0 7F/6M, P4-P10 8F/10M, P18-P28 9F/9M)

suppressPackageStartupMessages({
  library(Matrix)
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(parallel)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else if (dir.exists(file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12589138"))) {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12589138")
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC12589138")
}
out_json <- if (length(args) >= 2 && nzchar(args[2])) {
  args[2]
} else {
  file.path(data_dir, "replay_PMC12589138_out.json")
}
n_workers <- if (length(args) >= 3 && nzchar(args[3])) as.integer(args[3]) else 14L

dir.create(dirname(out_json), recursive = TRUE, showWarnings = FALSE)

cat(sprintf("PMC12589138 replay | data_dir=%s | out_json=%s | workers=%d\n", data_dir, out_json, n_workers))
flush.console()

# Optional cache builder from raw GEO GSE280964 .RDS files if caches do not yet exist
build_cache_if_needed <- function(modality, file_specs) {
  cache_path <- file.path(data_dir, paste0(modality, "_pseudobulk_cache.rds"))
  if (file.exists(cache_path)) return(cache_path)
  rm_genes <- trimws(read.csv(file.path(data_dir, "y_chromosome_and_x_inactivation_genes.csv"),
                              header = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8-BOM")$V1)
  align_pb <- function(mat, genes) {
    idx <- match(rownames(mat), genes)
    keep <- !is.na(idx)
    mat <- mat[keep, , drop = FALSE]; idx <- idx[keep]
    sm <- summary(as(mat, "TsparseMatrix"))
    sparseMatrix(i = idx[sm$i], j = sm$j, x = sm$x,
                 dims = c(length(genes), ncol(mat)), dimnames = list(genes, colnames(mat)))
  }
  pb_list <- list(); meta_list <- list(); all_genes <- character(0)
  for (k in seq_len(nrow(file_specs))) {
    fname <- file_specs$file[k]; cohort <- file_specs$cohort[k]; filter_ctrl <- file_specs$filter_ctrl[k]
    obj <- readRDS(file.path(data_dir, fname))
    counts <- attr(attr(obj, "assays")[["RNA"]], "counts")
    md <- attr(obj, "meta.data")
    stopifnot(all(counts@x == floor(counts@x)))
    ct_col <- if ("my.cell.type" %in% colnames(md)) "my.cell.type" else "cell.type"
    ct <- as.character(md[[ct_col]])
    keep_cell <- !is.na(ct) & nzchar(ct) & ct != "NA"
    if (filter_ctrl) keep_cell <- keep_cell & grepl("ctrl|normal_reared", tolower(as.character(md$geno)))
    md <- md[keep_cell, , drop = FALSE]; counts <- counts[, keep_cell, drop = FALSE]; ct <- as.character(md[[ct_col]])
    age_raw <- tolower(as.character(md$age))
    age_win <- rep(NA_character_, length(age_raw))
    age_win[age_raw %in% c("e16", "e18", "p0")] <- "e16-e18-p0"
    age_win[age_raw %in% c("p4", "p10")] <- "p4-p10"
    age_win[age_raw %in% c("p18", "p28")] <- "p18-p28"
    age_win[age_raw %in% c("p65")] <- "p65"
    ok <- !is.na(age_win)
    md <- md[ok, , drop = FALSE]; counts <- counts[, ok, drop = FALSE]
    ct <- ct[ok]; age_raw <- age_raw[ok]; age_win <- age_win[ok]
    samp_raw <- as.character(md$sample)
    sex_vec <- if ("sex" %in% colnames(md) && !all(is.na(md$sex))) tolower(as.character(md$sex)) else {
      ifelse(grepl("(e[0-9]+|p[0-9]+)f([^a-z]|$)", tolower(samp_raw)), "female",
             ifelse(grepl("(e[0-9]+|p[0-9]+)m([^a-z]|$)", tolower(samp_raw)), "male", NA_character_))
    }
    stopifnot(!any(is.na(sex_vec)))
    samp_clean <- gsub("_", "-", samp_raw)
    cluster_id <- paste0(age_win, "+", ct)
    col_key <- paste0(cluster_id, "___", samp_clean)
    grp_fac <- factor(col_key)
    G <- sparseMatrix(i = seq_len(ncol(counts)), j = as.integer(grp_fac), x = 1,
                      dims = c(ncol(counts), nlevels(grp_fac)), dimnames = list(NULL, levels(grp_fac)))
    pb <- counts %*% G
    idx_first <- match(levels(grp_fac), col_key)
    ncells <- as.integer(tabulate(as.integer(grp_fac), nbins = nlevels(grp_fac)))
    geno_vec <- if ("geno" %in% colnames(md)) as.character(md$geno)[idx_first] else rep("wt_b6", length(idx_first))
    cmeta <- data.frame(
      col_key = levels(grp_fac), cluster_id = cluster_id[idx_first], age_window = age_win[idx_first],
      cell_type = ct[idx_first], sample_id = samp_clean[idx_first], sample_raw = samp_raw[idx_first],
      sex = sex_vec[idx_first], age = age_raw[idx_first], geno = geno_vec,
      source_file = fname, cohort_tag = cohort, n_cells = ncells, stringsAsFactors = FALSE
    )
    all_genes <- union(all_genes, rownames(pb))
    pb_list[[k]] <- pb; meta_list[[k]] <- cmeta
    rm(obj, counts, md, G, pb); gc(FALSE)
  }
  keep_genes <- setdiff(all_genes, rm_genes)
  keep_genes <- keep_genes[!grepl("^mt-", keep_genes)]
  keep_genes <- keep_genes[!grepl("^Rps|Rrpl", keep_genes)]
  combined_counts <- do.call(cbind, lapply(pb_list, align_pb, genes = keep_genes))
  combined_meta <- do.call(rbind, meta_list); rownames(combined_meta) <- NULL
  cache <- list(modality = modality, counts = combined_counts, col_meta = combined_meta,
                n_union_genes = length(all_genes), n_kept_genes = length(keep_genes))
  saveRDS(cache, cache_path, compress = "gzip")
  cache_path
}

excit_specs <- data.frame(
  file = c(
    "GSE280964_e16_to_p65_C57Bl6j_snRNAseq_excitatory.RDS",
    "GSE280964_july23_trpc2_p0_gex_excitatory_IDd.rds",
    "GSE280964_june23_piezo2_p10_gex_excitatory_IDd.rds",
    "GSE280964_trpc2_july23oct23_p10_gex_excitatory_noNA.RDS",
    "GSE280964_june23_trpc2_p18_gex_excitatory_IDd.rds",
    "GSE280964_nov23_piezo2_p18_fm_merged_gex_excitatory_IDd.rds",
    "GSE280964_may24_darkrear_p10_gex_excitatory_IDd_noNA.RDS",
    "GSE280964_sep23apr24_cnga2_p10_gex_excitatory_IDd.rds",
    "GSE280964_may24_darkrear_p18_gex_excitatory_IDd_noNA.RDS",
    "GSE280964_sep23apr24_cnga2_p18_gex_excitatory_IDd.RDS"
  ),
  cohort = c("b6", rep("2023_ctrl", 5), rep("2024_ctrl", 4)),
  filter_ctrl = c(FALSE, rep(TRUE, 9)), stringsAsFactors = FALSE
)
inhib_specs <- data.frame(
  file = c(
    "GSE280964_e16_to_p65_C57Bl6j_snRNAseq_inhibitory.RDS",
    "GSE280964_july23_trpc2_p0_gex_inhibitory_IDd.rds",
    "GSE280964_june23_piezo2_p10_gex_inhibitory_IDd.rds",
    "GSE280964_trpc2_july23oct23_p10_gex_inhibitory_noNA.RDS",
    "GSE280964_june23_trpc2_p18_gex_inhibitory_IDd.rds",
    "GSE280964_nov23_piezo2_p18_fm_merged_gex_inhibitory_IDd.rds",
    "GSE280964_may24_darkrear_p10_gex_inhibitory_IDd_noNA.RDS",
    "GSE280964_sep23apr24_cnga2_p10_gex_inhibitory_IDd.rds",
    "GSE280964_may24_darkrear_p18_gex_inhibitory_IDd_noNA.RDS",
    "GSE280964_sep23apr24_cnga2_p18_gex_inhibitory_IDd.rds"
  ),
  cohort = c("b6", rep("2023_ctrl", 5), rep("2024_ctrl", 4)),
  filter_ctrl = c(FALSE, rep(TRUE, 9)), stringsAsFactors = FALSE
)

exc_path <- build_cache_if_needed("excitatory", excit_specs)
inh_path <- build_cache_if_needed("inhibitory", inhib_specs)
exc_meta <- readRDS(exc_path)$col_meta
inh_meta <- readRDS(inh_path)$col_meta

# Cohort filters
f_2023_no_oct_nov <- function(m) m$cohort_tag %in% c("b6", "2023_ctrl") & !grepl("oct23|nov23", tolower(m$sample_raw))
f_2023_plusCtrls  <- function(m) m$cohort_tag %in% c("b6", "2023_ctrl")
f_all_2023_2024   <- function(m) rep(TRUE, nrow(m))

pub17 <- c("i-B1","i-B2","i-B13","i-S8","i-M1","i-M3","i-M4","i-M5","i-M11","i-M12","i-X14","e-M1","e-M2","e-N3","e-P2","e-P4","i-S5")
pub14 <- c("i-B1","i-B2","i-B13","i-S8","i-M1","i-M3","i-M4","i-M5","i-M11","i-M12","i-X14","e-M1","e-M2","e-N3")

# Build deduplicated task list:
#  1) Primary full-atlas sweep: ALL 124 eligible n>=7 clusters in e16-e18-p0 (identical across all 3 cohorts)
#  2) Fig. 4e 17-cluster benchmark in p4-p10 & p18-p28 for 2023_no_oct_nov (6F/6M)
#  3) Sensitivity 1 (2023_plusCtrls, 7F/7M & 8F/6M) across all 17 published sex-diff cell types in p4-p10 & p18-p28
#  4) Sensitivity 2 (all_2023_2024, 8F/10M & 9F/9M) across all 17 published sex-diff cell types in p4-p10 & p18-p28
tasks <- list()
add_tasks <- function(tag, filter_fn, windows, cell_types = NULL, require_ge7 = TRUE) {
  for (mp in list(list("excitatory", exc_meta), list("inhibitory", inh_meta))) {
    mod <- mp[[1]]; cm <- mp[[2]]
    mask <- filter_fn(cm) & (cm$age_window %in% windows)
    if (!is.null(cell_types)) mask <- mask & (cm$cell_type %in% cell_types)
    rows <- which(mask)
    by_cl <- split(rows, cm$cluster_id[rows])
    for (cln in sort(names(by_cl))) {
      idx <- by_cl[[cln]]
      nF <- sum(cm$sex[idx] == "female"); nM <- sum(cm$sex[idx] == "male")
      if (length(idx) >= 4 && nF >= 2 && nM >= 2 && (!require_ge7 || max(nF, nM) >= 7)) {
        tasks[[length(tasks) + 1]] <<- list(tag = tag, mod = mod, cl = cln, idx = idx)
      }
    }
  }
}

add_tasks("primary_e16_p0_all",      f_2023_no_oct_nov, c("e16-e18-p0"),       NULL,  TRUE)
add_tasks("primary_pub17_p4_p28",    f_2023_no_oct_nov, c("p4-p10","p18-p28"), pub17, FALSE)
add_tasks("sens_2023_pub17_p4_p28",  f_2023_plusCtrls,  c("p4-p10","p18-p28"), pub17, TRUE)
add_tasks("sens_all24_pub17_p4_p28", f_all_2023_2024,   c("p4-p10","p18-p28"), pub17, TRUE)

cat(sprintf("Total deduplicated DESeq2 tasks: %d across %d PSOCK workers\n", length(tasks), n_workers))
flush.console()

psock_cl <- makeCluster(n_workers, type = "PSOCK")
on.exit(stopCluster(psock_cl), add = TRUE)
clusterExport(psock_cl, varlist = c("exc_path", "inh_path"), envir = environment())

invisible(clusterEvalQ(psock_cl, {
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
  suppressPackageStartupMessages({
    library(Matrix); library(DESeq2); library(apeglm); library(limma); library(edgeR)
  })
  exc <<- readRDS(exc_path)
  inh <<- readRDS(inh_path)

  wilcox_auc <<- function(vals, grp_male_bool) {
    x <- vals[grp_male_bool]; y <- vals[!grp_male_bool]
    r <- rank(c(x, y)); n1 <- length(x); n2 <- length(y)
    (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n2)
  }

  run_one <<- function(tk) {
    cache <- if (tk$mod == "excitatory") exc else inh
    cm <- cache$col_meta[tk$idx, , drop = FALSE]
    nF <- sum(cm$sex == "female"); nM <- sum(cm$sex == "male")
    sub_c <- as.matrix(cache$counts[, tk$idx, drop = FALSE])
    storage.mode(sub_c) <- "integer"
    colnames(sub_c) <- cm$sample_id; rownames(cm) <- cm$sample_id
    cm$group_id <- factor(cm$sex, levels = c("female", "male"))

    dds <- suppressMessages(DESeqDataSetFromMatrix(sub_c, colData = cm, design = ~ group_id))
    dds <- suppressMessages(DESeq(dds))
    res <- results(dds, name = "group_id_male_vs_female", alpha = 0.05)

    has_rep <- "replaceCounts" %in% assayNames(dds)
    rep_flag <- if (has_rep) {
      rf <- mcols(dds)$replace
      if (is.null(rf)) rep(FALSE, nrow(dds)) else (!is.na(rf) & rf)
    } else rep(FALSE, nrow(dds))
    n_rep <- sum(rep_flag)
    n_tested <- sum(!is.na(res$pvalue))
    n_sig05 <- sum(!is.na(res$padj) & res$padj < 0.05)

    pdzrn4 <- if (cm$cell_type[1] == "i-M5" && "Pdzrn4" %in% rownames(res)) {
      list(wald_lfc = as.numeric(res["Pdzrn4", "log2FoldChange"]),
           padj = as.numeric(res["Pdzrn4", "padj"]),
           baseMean = as.numeric(res["Pdzrn4", "baseMean"]))
    } else NULL

    if (n_rep == 0L) {
      return(list(
        tag = tk$tag, modality = tk$mod, cluster_id = tk$cl,
        age_window = cm$age_window[1], cell_type = cm$cell_type[1],
        n_female = nF, n_male = nM, n_genes_tested = n_tested, n_sig05 = n_sig05,
        n_replaced = 0L, n_replaced_sig05 = 0L, n_total_flips = 0L, n_sig_flips = 0L,
        n_sig_delta_ge_1 = 0L, max_abs_delta_all = 0, max_abs_delta_sig = 0,
        pdzrn4 = pdzrn4, sig_flips = list(), sig_shifts = list(), top_nonsig_flips = list()
      ))
    }

    res_bug <- suppressMessages(lfcShrink(dds, coef = "group_id_male_vs_female", res = res, type = "apeglm"))
    dds_rep <- dds
    counts(dds_rep) <- counts(dds, replaced = TRUE)
    res_fix <- suppressMessages(lfcShrink(dds_rep, coef = "group_id_male_vs_female", res = res, type = "apeglm"))

    if (!is.null(pdzrn4)) {
      pdzrn4$buggy_lfc <- as.numeric(res_bug["Pdzrn4", "log2FoldChange"])
      pdzrn4$fixed_lfc <- as.numeric(res_fix["Pdzrn4", "log2FoldChange"])
    }

    bug <- res_bug$log2FoldChange; fix <- res_fix$log2FoldChange
    wald <- res$log2FoldChange; padj <- res$padj; pval <- res$pvalue
    delta <- abs(fix - bug)
    valid <- !is.na(bug) & !is.na(fix)
    flip_all <- valid & (bug != 0) & (fix != 0) & (sign(bug) != sign(fix))
    sig_mask <- !is.na(padj) & padj < 0.05
    flip_sig <- flip_all & sig_mask
    n_rep_sig <- sum(rep_flag & sig_mask)

    max_da <- if (any(valid)) max(delta[valid], na.rm = TRUE) else 0
    max_ds <- if (any(valid & sig_mask)) max(delta[valid & sig_mask], na.rm = TRUE) else 0
    n_sd1  <- sum(valid & sig_mask & delta >= 1.0, na.rm = TRUE)

    # Collect comparators (limma-voom + Wilcoxon AUC on DESeq2 normalized counts) for:
    #   - any sig05 flip or sig05 shift (delta >= 0.05)
    #   - top non-sig flips with delta >= 1.5 (for audit examples)
    sig_idx <- which(flip_sig | (valid & sig_mask & delta >= 0.05))
    ns_idx  <- which(flip_all & !sig_mask & delta >= 1.5)
    all_int <- unique(c(sig_idx, ns_idx))

    sig_flips_list <- list(); sig_shifts_list <- list(); top_ns_list <- list()
    if (length(all_int) > 0) {
      keep_v <- rowSums(sub_c > 0) >= 2
      dge <- calcNormFactors(DGEList(counts = sub_c[keep_v, , drop = FALSE]))
      design_v <- model.matrix(~ group_id, data = cm)
      fit_v <- eBayes(lmFit(voom(dge, design_v, plot = FALSE), design_v))
      tt_v <- topTable(fit_v, coef = "group_idmale", number = Inf, sort.by = "none")
      norm_c <- counts(dds, normalized = TRUE)
      rep_c  <- counts(dds, replaced = TRUE)
      is_male <- cm$group_id == "male"

      for (gi in all_int) {
        g <- rownames(dds)[gi]
        vl <- if (g %in% rownames(tt_v)) as.numeric(tt_v[g, "logFC"]) else NA_real_
        vp <- if (g %in% rownames(tt_v)) as.numeric(tt_v[g, "P.Value"]) else NA_real_
        au <- wilcox_auc(norm_c[g, ], is_male)
        rec <- list(
          modality = tk$mod, cluster_id = tk$cl, age_window = cm$age_window[1], cell_type = cm$cell_type[1],
          n_female = nF, n_male = nM, gene = g,
          baseMean = as.numeric(res$baseMean[gi]), pvalue = as.numeric(pval[gi]), padj = as.numeric(padj[gi]),
          wald_lfc = as.numeric(wald[gi]), buggy_lfc = as.numeric(bug[gi]), fixed_lfc = as.numeric(fix[gi]),
          abs_delta = as.numeric(delta[gi]), is_replaced = as.logical(rep_flag[gi]),
          voom_lfc = vl, voom_p = vp, voom_agrees_fixed = (!is.na(vl) && sign(vl) == sign(fix[gi])),
          wilcox_auc = au, auc_agrees_fixed = ((au > 0.5 && fix[gi] > 0) || (au < 0.5 && fix[gi] < 0)),
          raw_female = as.integer(sub_c[g, !is_male]), raw_male = as.integer(sub_c[g, is_male]),
          rep_female = as.integer(round(rep_c[g, !is_male])), rep_male = as.integer(round(rep_c[g, is_male]))
        )
        if (flip_sig[gi]) {
          sig_flips_list[[length(sig_flips_list) + 1]] <- rec
        } else if (sig_mask[gi]) {
          sig_shifts_list[[length(sig_shifts_list) + 1]] <- rec
        } else {
          top_ns_list[[length(top_ns_list) + 1]] <- rec
        }
      }
    }

    list(
      tag = tk$tag, modality = tk$mod, cluster_id = tk$cl,
      age_window = cm$age_window[1], cell_type = cm$cell_type[1],
      n_female = nF, n_male = nM, n_genes_tested = n_tested, n_sig05 = n_sig05,
      n_replaced = n_rep, n_replaced_sig05 = n_rep_sig,
      n_total_flips = sum(flip_all), n_sig_flips = sum(flip_sig),
      n_sig_delta_ge_1 = n_sd1, max_abs_delta_all = max_da, max_abs_delta_sig = max_ds,
      pdzrn4 = pdzrn4, sig_flips = sig_flips_list, sig_shifts = sig_shifts_list, top_nonsig_flips = top_ns_list
    )
  }
  TRUE
}))

t0 <- proc.time()[3]
all_res <- parLapplyLB(psock_cl, tasks, function(tk) run_one(tk))
elapsed <- proc.time()[3] - t0
cat(sprintf("All %d DESeq2 tasks completed in %.1fs\n", length(all_res), elapsed))

summarize_group <- function(sub_list) {
  fl <- unlist(lapply(sub_list, `[[`, "sig_flips"), recursive = FALSE)
  sh <- unlist(lapply(sub_list, `[[`, "sig_shifts"), recursive = FALSE)
  ns <- unlist(lapply(sub_list, `[[`, "top_nonsig_flips"), recursive = FALSE)
  if (length(sh) > 0) sh <- sh[order(vapply(sh, `[[`, numeric(1), "abs_delta"), decreasing = TRUE)]
  if (length(ns) > 0) ns <- head(ns[order(vapply(ns, `[[`, numeric(1), "abs_delta"), decreasing = TRUE)], 15)
  list(
    n_clusters = length(sub_list),
    n_clusters_with_replaced = sum(vapply(sub_list, function(x) x$n_replaced > 0, logical(1))),
    n_clusters_with_sig_flips = sum(vapply(sub_list, function(x) x$n_sig_flips > 0, logical(1))),
    n_genes_tested = sum(vapply(sub_list, `[[`, numeric(1), "n_genes_tested")),
    n_sig05_total = sum(vapply(sub_list, `[[`, numeric(1), "n_sig05")),
    n_replaced = sum(vapply(sub_list, `[[`, numeric(1), "n_replaced")),
    n_replaced_sig05 = sum(vapply(sub_list, `[[`, numeric(1), "n_replaced_sig05")),
    n_total_flips = sum(vapply(sub_list, `[[`, numeric(1), "n_total_flips")),
    n_sig_flips = sum(vapply(sub_list, `[[`, numeric(1), "n_sig_flips")),
    n_sig_delta_ge_1 = sum(vapply(sub_list, `[[`, numeric(1), "n_sig_delta_ge_1")),
    max_abs_delta_all = max(vapply(sub_list, `[[`, numeric(1), "max_abs_delta_all"), 0),
    max_abs_delta_sig = max(vapply(sub_list, `[[`, numeric(1), "max_abs_delta_sig"), 0),
    sig_flips = fl,
    sig_shifts = sh,
    top_nonsig_flips = ns
  )
}

prim_e16 <- Filter(function(x) x$tag == "primary_e16_p0_all", all_res)
prim_e16_pub17 <- Filter(function(x) x$cell_type %in% pub17, prim_e16)
prim_p4_p28_pub17 <- Filter(function(x) x$tag == "primary_pub17_p4_p28", all_res)
sens23_p4_p28 <- Filter(function(x) x$tag == "sens_2023_pub17_p4_p28", all_res)
sens24_p4_p28 <- Filter(function(x) x$tag == "sens_all24_pub17_p4_p28", all_res)

# Fig 4e benchmark (14 cell types in primary 2023_no_oct_nov)
fig4e_all <- c(prim_e16_pub17, prim_p4_p28_pub17)
fig4e_14  <- Filter(function(x) x$cell_type %in% pub14, fig4e_all)
fig4e_by_win <- list()
for (w in c("e16-e18-p0", "p4-p10", "p18-p28")) {
  sub_w <- Filter(function(x) x$age_window == w, fig4e_14)
  fig4e_by_win[[w]] <- list(
    n_clusters = length(sub_w),
    sum_sig05 = sum(vapply(sub_w, `[[`, numeric(1), "n_sig05")),
    per_cluster = setNames(lapply(sub_w, function(x) list(n_female = x$n_female, n_male = x$n_male, n_sig05 = x$n_sig05)),
                           vapply(sub_w, `[[`, character(1), "cell_type"))
  )
}

# Pdzrn4 anchor in i-M5
pdzrn4_summary <- list()
for (x in fig4e_all) {
  if (!is.null(x$pdzrn4)) pdzrn4_summary[[x$cluster_id]] <- x$pdzrn4
}

# Build output object
out <- list(
  pmcid = "PMC12589138",
  doi = "10.1038/s41586-025-08603-0",
  runtime_sec = elapsed,
  r_version = R.version.string,
  deseq2_version = as.character(packageVersion("DESeq2")),
  apeglm_version = as.character(packageVersion("apeglm")),
  limma_version = as.character(packageVersion("limma")),
  primary_2023_no_oct_nov_e16_p0_full_atlas = summarize_group(prim_e16),
  primary_2023_no_oct_nov_e16_p0_pub17 = summarize_group(prim_e16_pub17),
  sens_2023_plusCtrls_pub17_all_3_windows = summarize_group(c(prim_e16_pub17, sens23_p4_p28)),
  sens_2023_plusCtrls_pub17_p4_p28 = summarize_group(sens23_p4_p28),
  sens_all_2023_2024_pub17_all_3_windows = summarize_group(c(prim_e16_pub17, sens24_p4_p28)),
  sens_all_2023_2024_pub17_p4_p28 = summarize_group(sens24_p4_p28),
  fig4e_benchmark_14_cell_types = fig4e_by_win,
  pdzrn4_iM5_anchor = pdzrn4_summary
)

write_json(out, out_json, auto_unbox = TRUE, pretty = TRUE, digits = 8)

cat("\n=== SUMMARY ===\n")
cat(sprintf("PRIMARY (2023_no_oct_nov, e16-e18-p0 full atlas, n=%d clusters): tested=%d, cl_repl=%d, repl=%d (sig=%d), flips=%d, sig_flips=%d, max|d|_sig=%.4f, max|d|_all=%.4f\n",
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_clusters,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_genes_tested,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_clusters_with_replaced,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_replaced,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_replaced_sig05,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_total_flips,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$n_sig_flips,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$max_abs_delta_sig,
            out$primary_2023_no_oct_nov_e16_p0_full_atlas$max_abs_delta_all))
cat(sprintf("FIG 4e BENCHMARK (14 cell types): e16-e18-p0=%d, p4-p10=%d (+%d vs pub +547), p18-p28=%d\n",
            fig4e_by_win[["e16-e18-p0"]]$sum_sig05,
            fig4e_by_win[["p4-p10"]]$sum_sig05,
            fig4e_by_win[["p4-p10"]]$sum_sig05 - fig4e_by_win[["e16-e18-p0"]]$sum_sig05,
            fig4e_by_win[["p18-p28"]]$sum_sig05))
cat(sprintf("SENS 2023_plusCtrls (pub17 all 3 win): repl=%d (sig=%d), flips=%d, sig_flips=%d, max|d|_sig=%.4f, max|d|_all=%.4f\n",
            out$sens_2023_plusCtrls_pub17_all_3_windows$n_replaced,
            out$sens_2023_plusCtrls_pub17_all_3_windows$n_replaced_sig05,
            out$sens_2023_plusCtrls_pub17_all_3_windows$n_total_flips,
            out$sens_2023_plusCtrls_pub17_all_3_windows$n_sig_flips,
            out$sens_2023_plusCtrls_pub17_all_3_windows$max_abs_delta_sig,
            out$sens_2023_plusCtrls_pub17_all_3_windows$max_abs_delta_all))
cat(sprintf("SENS all_2023_2024 (pub17 all 3 win):  repl=%d (sig=%d), flips=%d, sig_flips=%d, max|d|_sig=%.4f, max|d|_all=%.4f\n",
            out$sens_all_2023_2024_pub17_all_3_windows$n_replaced,
            out$sens_all_2023_2024_pub17_all_3_windows$n_replaced_sig05,
            out$sens_all_2023_2024_pub17_all_3_windows$n_total_flips,
            out$sens_all_2023_2024_pub17_all_3_windows$n_sig_flips,
            out$sens_all_2023_2024_pub17_all_3_windows$max_abs_delta_sig,
            out$sens_all_2023_2024_pub17_all_3_windows$max_abs_delta_all))
cat("Wrote:", out_json, "\n")
