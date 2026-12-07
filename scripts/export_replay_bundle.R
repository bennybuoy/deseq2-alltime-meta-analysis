# ==============================================================================
# Standardized DESeq2 lfcShrink() Split-Brain Replay Bundle Exporter
# Public release utility — exports uniform per-gene tables, raw counts,
# exact design matrix, and contrast metadata for downstream 6-DB enrichment
# (fgseaMultilevel + Fisher ORA) and multi-method comparator audits.
# ==============================================================================

resolve_contrast_vector <- function(dds, mm, coef = NULL, contrast = NULL) {
  rnames <- DESeq2::resultsNames(dds)
  col_names <- colnames(mm)
  p <- ncol(mm)

  if (!is.null(contrast)) {
    if (is.numeric(contrast) && length(contrast) == p) {
      return(list(
        coef_name = paste0("contrast[", paste(round(contrast, 4), collapse = ","), "]"),
        contrast_vec = as.numeric(contrast)
      ))
    }
    if (is.character(contrast) && length(contrast) == 3L) {
      fac <- contrast[1]
      num <- contrast[2]
      den <- contrast[3]
      cname_direct <- paste0(fac, "_", num, "_vs_", den)
      cname_rev    <- paste0(fac, "_", den, "_vs_", num)
      if (cname_direct %in% rnames) {
        idx <- match(cname_direct, rnames)
        v <- numeric(p); v[idx] <- 1.0
        return(list(coef_name = cname_direct, contrast_vec = v))
      }
      if (cname_rev %in% rnames) {
        idx <- match(cname_rev, rnames)
        v <- numeric(p); v[idx] <- -1.0
        return(list(coef_name = cname_direct, contrast_vec = v))
      }
      # Non-reference vs non-reference level in same factor:
      # match "<fac>_<num>_vs_<ref>" and "<fac>_<den>_vs_<ref>"
      cd <- as.data.frame(SummarizedExperiment::colData(dds))
      if (fac %in% colnames(cd)) {
        fvals <- as.character(cd[[fac]])
        m_num <- which(fvals == num)
        m_den <- which(fvals == den)
        if (length(m_num) > 0L && length(m_den) > 0L) {
          # Difference of mean design rows for num vs den (projecting out non-factor covariates if balanced,
          # or finding columns matching fac + num / fac + den)
          pat_num <- paste0("^", fac, "_?", gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", num), "(_vs_|$)")
          pat_den <- paste0("^", fac, "_?", gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", den), "(_vs_|$)")
          i_num <- grep(pat_num, rnames)
          i_den <- grep(pat_den, rnames)
          if (length(i_num) == 0L) i_num <- grep(pat_num, col_names)
          if (length(i_den) == 0L) i_den <- grep(pat_den, col_names)
          v <- numeric(p)
          if (length(i_num) >= 1L) v[i_num[1]] <- v[i_num[1]] + 1.0
          if (length(i_den) >= 1L) v[i_den[1]] <- v[i_den[1]] - 1.0
          if (any(v != 0)) {
            return(list(coef_name = cname_direct, contrast_vec = v))
          }
          # Fallback: exact difference of column means for columns that vary between num and den
          diff_v <- colMeans(mm[m_num, , drop = FALSE]) - colMeans(mm[m_den, , drop = FALSE])
          diff_v[abs(diff_v) < 1e-8] <- 0
          if (any(diff_v != 0)) {
            return(list(coef_name = cname_direct, contrast_vec = as.numeric(diff_v)))
          }
        }
      }
      # Last resort: match clean names
      i1 <- grep(num, rnames, fixed = TRUE)
      i2 <- grep(den, rnames, fixed = TRUE)
      v <- numeric(p)
      if (length(i1) == 1L) v[i1] <- 1.0
      if (length(i2) == 1L && i2 != i1) v[i2] <- -1.0
      if (any(v != 0)) {
        return(list(coef_name = cname_direct, contrast_vec = v))
      }
    }
    if (is.list(contrast) && length(contrast) == 2L) {
      v <- numeric(p)
      for (nm in contrast[[1]]) {
        idx <- match(nm, rnames)
        if (!is.na(idx)) v[idx] <- v[idx] + 1.0 / length(contrast[[1]])
      }
      for (nm in contrast[[2]]) {
        idx <- match(nm, rnames)
        if (!is.na(idx)) v[idx] <- v[idx] - 1.0 / length(contrast[[2]])
      }
      if (any(v != 0)) {
        return(list(coef_name = paste0(paste(contrast[[1]], collapse = "+"), "_vs_", paste(contrast[[2]], collapse = "+")), contrast_vec = v))
      }
    }
  }

  if (!is.null(coef)) {
    if (is.numeric(coef) && length(coef) == 1L) {
      idx <- as.integer(coef)
      if (idx >= 1L && idx <= p) {
        v <- numeric(p); v[idx] <- 1.0
        cname <- if (idx <= length(rnames)) rnames[idx] else col_names[idx]
        return(list(coef_name = cname, contrast_vec = v))
      }
    }
    if (is.character(coef) && length(coef) == 1L) {
      idx <- match(coef, rnames)
      if (is.na(idx)) idx <- match(coef, col_names)
      if (is.na(idx)) idx <- match(make.names(coef), make.names(rnames))
      if (is.na(idx)) idx <- match(make.names(coef), make.names(col_names))
      if (!is.na(idx) && idx <= p) {
        v <- numeric(p); v[idx] <- 1.0
        return(list(coef_name = coef, contrast_vec = v))
      }
    }
  }

  # Ultimate fallback: second column (standard binary intercept + treatment)
  idx <- min(2L, p)
  v <- numeric(p); v[idx] <- 1.0
  cname <- if (idx <= length(rnames)) rnames[idx] else col_names[idx]
  list(coef_name = cname, contrast_vec = v)
}

export_replay_bundle <- function(
  out_dir,
  dds,
  res_buggy,
  res_fixed,
  coef = NULL,
  contrast = NULL,
  res_mle = NULL,
  shrinkage_type = "apeglm",
  extra_meta = list()
) {
  suppressPackageStartupMessages({
    library(DESeq2)
    library(jsonlite)
  })
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # 1. Raw UNREPLACED integer counts
  raw_counts <- counts(dds, replaced = FALSE)
  genes <- rownames(raw_counts)
  if (is.null(genes)) genes <- paste0("G", seq_len(nrow(raw_counts)))
  rownames(raw_counts) <- genes
  samples <- colnames(raw_counts)
  if (is.null(samples)) samples <- paste0("S", seq_len(ncol(raw_counts)))
  colnames(raw_counts) <- samples

  cnt_df <- data.frame(gene = genes, as.data.frame(raw_counts, check.names = FALSE), check.names = FALSE)
  con_cnt <- gzfile(file.path(out_dir, "counts.tsv.gz"), "wb")
  write.table(cnt_df, con_cnt, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con_cnt)

  # 2. Exact design matrix X
  mm <- attr(dds, "modelMatrix")
  if (is.null(mm)) {
    mm <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
  }
  mm <- as.matrix(mm)
  rownames(mm) <- samples
  col_names <- colnames(mm)
  if (is.null(col_names)) col_names <- paste0("X", seq_len(ncol(mm)))

  mm_df <- data.frame(sample = samples, as.data.frame(mm, check.names = FALSE), check.names = FALSE)
  write.table(mm_df, file.path(out_dir, "design_X.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # 3. Contrast vector & coefficient name
  resolved <- resolve_contrast_vector(dds, mm, coef = coef, contrast = contrast)
  coef_name <- resolved$coef_name
  contrast_vec <- resolved$contrast_vec
  rnames <- resultsNames(dds)

  # 4. Groups
  nz <- which(contrast_vec != 0)
  if (length(nz) == 1L && all(mm[, nz] %in% c(0, 1))) {
    groups_int <- as.integer(mm[, nz])
  } else {
    row_sig <- apply(round(mm, 6), 1, paste, collapse = "|")
    u_sig <- unique(row_sig)
    if (length(u_sig) <= max(2L, floor(ncol(raw_counts) / 3))) {
      groups_int <- match(row_sig, u_sig) - 1L
    } else {
      groups_int <- rep(0L, ncol(raw_counts))
    }
  }
  write.table(data.frame(sample = samples, group = groups_int),
              file.path(out_dir, "groups.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  # 5. Binary case_mask / ctrl_mask for Wilcoxon AUC
  case_mask <- NULL
  ctrl_mask <- NULL
  if (is.character(contrast) && length(contrast) == 3L) {
    cd <- as.data.frame(colData(dds))
    if (contrast[1] %in% colnames(cd)) {
      fvals <- as.character(cd[[contrast[1]]])
      cm <- fvals == contrast[2]
      km <- fvals == contrast[3]
      if (sum(cm) >= 1L && sum(km) >= 1L) {
        case_mask <- cm
        ctrl_mask <- km
      }
    }
  }
  if (is.null(case_mask) || is.null(ctrl_mask)) {
    if (length(nz) == 1L && all(mm[, nz] %in% c(0, 1))) {
      case_mask <- as.logical(mm[, nz] == 1)
      ctrl_mask <- as.logical(mm[, nz] == 0)
    } else if (length(nz) == 2L && all(abs(contrast_vec[nz]) == 1) && all(mm[, nz] %in% c(0, 1))) {
      pos_i <- nz[contrast_vec[nz] > 0][1]
      neg_i <- nz[contrast_vec[nz] < 0][1]
      case_mask <- as.logical(mm[, pos_i] == 1)
      ctrl_mask <- as.logical(mm[, neg_i] == 1)
    }
  }

  # 6. Compute limma-voom LFC
  voom_lfc <- tryCatch({
    suppressPackageStartupMessages(library(limma))
    v <- voom(raw_counts, mm, plot = FALSE)
    fit <- lmFit(v, mm)
    cm <- matrix(contrast_vec, ncol = 1, dimnames = list(colnames(mm), "target"))
    fit2 <- eBayes(contrasts.fit(fit, cm))
    tt <- topTable(fit2, coef = 1, number = Inf, sort.by = "none")
    as.numeric(tt[genes, "logFC"])
  }, error = function(e) rep(NA_real_, length(genes)))

  # 7. Compute Wilcoxon AUC on DESeq2 normalized counts
  wilcox_auc <- tryCatch({
    if (!is.null(case_mask) && !is.null(ctrl_mask) && sum(case_mask) >= 1L && sum(ctrl_mask) >= 1L) {
      nc <- counts(dds, normalized = TRUE)
      n1 <- sum(case_mask)
      n0 <- sum(ctrl_mask)
      i1 <- which(case_mask)
      i0 <- which(ctrl_mask)
      # Fast vectorized rank AUC
      mat <- nc[, c(i1, i0), drop = FALSE]
      apply(mat, 1, function(v) {
        r <- rank(v)
        (sum(r[seq_len(n1)]) - n1 * (n1 + 1) / 2) / (n1 * n0)
      })
    } else {
      rep(NA_real_, length(genes))
    }
  }, error = function(e) rep(NA_real_, length(genes)))

  # 8. Replaced flag (prefer exact assay diff if replaceCounts exists, else mcols$replace)
  if ("replaceCounts" %in% assayNames(dds)) {
    rep_counts <- counts(dds, replaced = TRUE)
    replaced <- as.logical(rowSums(rep_counts != raw_counts) > 0)
  } else if ("replace" %in% colnames(mcols(dds))) {
    replaced <- !is.na(mcols(dds)$replace) & as.logical(mcols(dds)$replace)
  } else {
    replaced <- rep(FALSE, length(genes))
  }

  # 9. Compute unshrunk MLE LFC if not supplied
  if (is.null(res_mle)) {
    res_mle <- tryCatch({
      if (!is.null(contrast)) {
        results(dds, contrast = contrast)
      } else if (!is.null(coef)) {
        results(dds, name = if (is.numeric(coef)) rnames[as.integer(coef)] else coef)
      } else {
        results(dds)
      }
    }, error = function(e) NULL)
  }

  # 10. Align DESeq2 results to `genes`
  rb <- as.data.frame(res_buggy)
  rf <- as.data.frame(res_fixed)
  if (is.null(rownames(rb))) rownames(rb) <- genes[seq_len(nrow(rb))]
  if (is.null(rownames(rf))) rownames(rf) <- genes[seq_len(nrow(rf))]
  rb <- rb[genes, , drop = FALSE]
  rf <- rf[genes, , drop = FALSE]

  if (is.null(res_mle)) {
    mle_lfc <- rep(NA_real_, length(genes))
  } else {
    rmle <- as.data.frame(res_mle)
    if (is.null(rownames(rmle))) rownames(rmle) <- genes[seq_len(nrow(rmle))]
    rmle <- rmle[genes, , drop = FALSE]
    mle_lfc <- as.numeric(rmle$log2FoldChange)
  }

  # Prefer padj from res_buggy, else res_mle, else svalue
  padj_col <- if ("padj" %in% colnames(rb) && any(!is.na(rb$padj))) {
    rb$padj
  } else if (!is.null(res_mle) && "padj" %in% colnames(as.data.frame(res_mle))) {
    as.data.frame(res_mle)[genes, "padj"]
  } else if ("svalue" %in% colnames(rb)) {
    rb$svalue
  } else {
    rep(NA_real_, length(genes))
  }

  gene_tbl <- data.frame(
    gene = genes,
    baseMean = as.numeric(rb$baseMean),
    padj = as.numeric(padj_col),
    replaced = replaced,
    buggy_lfc = as.numeric(rb$log2FoldChange),
    fixed_lfc = as.numeric(rf$log2FoldChange),
    mle_lfc = mle_lfc,
    voom_lfc = as.numeric(voom_lfc),
    auc = as.numeric(wilcox_auc),
    stringsAsFactors = FALSE
  )
  con_gt <- gzfile(file.path(out_dir, "deseq2_gene_table.tsv.gz"), "wb")
  write.table(gene_tbl, con_gt, sep = "\t", quote = FALSE, row.names = FALSE)
  close(con_gt)

  # Compute exact summary metrics directly from gene_tbl
  sig <- !is.na(gene_tbl$padj) & gene_tbl$padj < 0.05 &
         !is.na(gene_tbl$buggy_lfc) & !is.na(gene_tbl$fixed_lfc)
  dlfc <- abs(gene_tbl$buggy_lfc - gene_tbl$fixed_lfc)
  sig_flips <- sum(sig & (gene_tbl$buggy_lfc * gene_tbl$fixed_lfc < 0))
  sig_d1 <- sum(sig & (dlfc >= 1.0))
  sig_d05 <- sum(sig & (dlfc >= 0.5))
  max_d_sig <- if (any(sig)) max(dlfc[sig], na.rm = TRUE) else 0.0

  meta <- list(
    coef_name = coef_name,
    shrinkage_type = shrinkage_type,
    results_names = as.list(rnames),
    col_names = as.list(col_names),
    contrast = as.list(contrast_vec),
    n_genes = length(genes),
    n_samples = length(samples),
    n_replaced = sum(replaced),
    n_sig_flips = as.integer(sig_flips),
    n_sig_delta_ge_1 = as.integer(sig_d1),
    n_sig_delta_ge_05 = as.integer(sig_d05),
    max_abs_delta_sig = as.numeric(max_d_sig),
    case_mask = if (!is.null(case_mask)) as.list(as.logical(case_mask)) else NULL,
    ctrl_mask = if (!is.null(ctrl_mask)) as.list(as.logical(ctrl_mask)) else NULL,
    deseq2_version = as.character(packageVersion("DESeq2")),
    apeglm_version = tryCatch(as.character(packageVersion("apeglm")), error = function(e) NA_character_),
    extra = extra_meta
  )
  write_json(meta, file.path(out_dir, "contrast.json"), auto_unbox = TRUE, pretty = TRUE, null = "null")
  cat(sprintf("[export_replay_bundle] %s: %d genes x %d samples | replaced=%d | sig_flips=%d | sig_|dLFC|>=1=%d | max_sig_dLFC=%.3f | coef=%s\n",
              basename(out_dir), length(genes), length(samples), sum(replaced), sig_flips, sig_d1, max_d_sig, coef_name))
  invisible(meta)
}
