#!/usr/bin/env Rscript
# ==============================================================================
# Deterministic Standardized Replay Wrapper
# Runs any replay_<PMCID>.R script untouched while intercepting DESeq2::lfcShrink
# calls to automatically export the standardized per-gene bundle
# (deseq2_gene_table.tsv.gz, counts.tsv.gz, design_X.tsv, groups.tsv, contrast.json)
# without modifying the study's original DESeq2 modeling code.
#
# Usage:
#   Rscript run_standardized_replay.R <replay_script.R> <out_bundle_dir> [expected_json]
# ==============================================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("Usage: Rscript run_standardized_replay.R <replay_script.R> <out_bundle_dir> [expected_flips] [expected_replaced] [expected_shrinkage]")
}

replay_script <- normalizePath(args[1], mustWork = TRUE)
out_bundle_dir <- args[2]
exp_flips <- if (length(args) >= 3L && nzchar(args[3]) && args[3] != "NA") suppressWarnings(as.integer(args[3])) else NA_integer_
exp_replaced <- if (length(args) >= 4L && nzchar(args[4]) && args[4] != "NA") suppressWarnings(as.integer(args[4])) else NA_integer_
exp_shrink <- if (length(args) >= 5L && nzchar(args[5]) && args[5] != "NA") tolower(args[5]) else NA_character_

# Locate export_replay_bundle.R next to this script
cmd_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd_args, value = TRUE)
this_dir <- if (length(file_arg) > 0L) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
source(file.path(this_dir, "export_replay_bundle.R"))

suppressPackageStartupMessages({
  library(DESeq2)
  library(jsonlite)
})

# Capture store in a dedicated environment
.capture_env <- new.env(parent = emptyenv())
.capture_env$calls <- list()
.orig_lfcShrink <- DESeq2::lfcShrink

.key_for_call <- function(dds, coef, contrast, type) {
  rn <- paste(DESeq2::resultsNames(dds), collapse = ",")
  ck <- if (!is.null(coef)) paste0("coef:", paste(as.character(coef), collapse = ","))
        else if (!is.null(contrast)) paste0("contrast:", paste(as.character(unlist(contrast)), collapse = ","))
        else "default"
  paste0(nrow(dds), "x", ncol(dds), "|", rn, "|", ck, "|", tolower(as.character(type[1])))
}

.is_replaced_counts <- function(dds) {
  if (!("replaceCounts" %in% SummarizedExperiment::assayNames(dds))) return(NA)
  rc <- DESeq2::counts(dds, replaced = TRUE)
  raw <- DESeq2::counts(dds, replaced = FALSE)
  n_diff <- sum(rc != raw, na.rm = TRUE)
  # If raw == replaceCounts everywhere, either dds was already replaced OR zero Cook's replacements occurred
  n_diff == 0L
}

.wrapped_lfcShrink <- function(dds, coef, contrast, res, type = c("apeglm", "ashr", "normal"),
                               lfcThreshold = 0, svalue = FALSE, returnList = FALSE,
                               format = "DataFrame", apeAdapt = TRUE, apeMethod = "nbinomCR",
                               parallel = FALSE, BPPARAM = BiocParallel::bpparam(), quiet = FALSE, ...) {
  # Evaluate matched call arguments cleanly
  type_val <- match.arg(type)
  coef_val <- if (!missing(coef)) coef else NULL
  contrast_val <- if (!missing(contrast)) contrast else NULL
  res_in <- if (!missing(res)) res else NULL

  # Forward exact call to original DESeq2::lfcShrink
  fwd_args <- list(
    dds = dds,
    type = type_val,
    lfcThreshold = lfcThreshold,
    svalue = svalue,
    returnList = returnList,
    format = format,
    apeAdapt = apeAdapt,
    apeMethod = apeMethod,
    parallel = parallel,
    BPPARAM = BPPARAM,
    quiet = quiet
  )
  if (!is.null(coef_val)) fwd_args$coef <- coef_val
  if (!is.null(contrast_val)) fwd_args$contrast <- contrast_val
  if (!is.null(res_in)) fwd_args$res <- res_in
  dots <- list(...)
  if (length(dots) > 0L) fwd_args <- c(fwd_args, dots)

  out <- do.call(.orig_lfcShrink, fwd_args)

  # Snapshot counts/dds state BEFORE any in-place mutations by caller
  if (type_val %in% c("apeglm", "normal")) {
    is_rep <- .is_replaced_counts(dds)
    # Count how many genes have replaceCounts != counts(dds, replaced=FALSE)
    has_rep_assay <- "replaceCounts" %in% SummarizedExperiment::assayNames(dds)
    n_rep_flag <- if ("replace" %in% colnames(S4Vectors::mcols(dds))) {
      sum(!is.na(S4Vectors::mcols(dds)$replace) & as.logical(S4Vectors::mcols(dds)$replace))
    } else 0L

    idx <- length(.capture_env$calls) + 1L
    .capture_env$calls[[idx]] <- list(
      idx = idx,
      key = .key_for_call(dds, coef_val, contrast_val, type_val),
      dds = dds,
      coef = coef_val,
      contrast = contrast_val,
      type = type_val,
      res_in = res_in,
      res_out = out,
      is_rep_equal = is_rep,
      has_rep_assay = has_rep_assay,
      n_rep_flag = n_rep_flag
    )
  }
  out
}

# Install hook in both DESeq2 namespace and attached package environment
utils::assignInNamespace("lfcShrink", .wrapped_lfcShrink, ns = "DESeq2")
if ("package:DESeq2" %in% search()) {
  env_pkg <- as.environment("package:DESeq2")
  if (exists("lfcShrink", envir = env_pkg, inherits = FALSE)) {
    unlockBinding("lfcShrink", env_pkg)
    assign("lfcShrink", .wrapped_lfcShrink, envir = env_pkg)
    lockBinding("lfcShrink", env_pkg)
  }
}

# Prevent scripts from terminating R before post-hook export if they call quit()/q()
# Also isolate commandArgs() so inner scripts do not misread the wrapper's CLI args as their data_dir
.orig_quit <- base::quit
.orig_q <- base::q
.script_env <- new.env(parent = globalenv())
.script_env$q <- function(...) stop("__SCRIPT_CALLED_QUIT__")
.script_env$quit <- function(...) stop("__SCRIPT_CALLED_QUIT__")
.script_env$commandArgs <- function(trailingOnly = FALSE) {
  if (isTRUE(trailingOnly)) character(0) else c("Rscript", paste0("--file=", replay_script))
}

cat(sprintf("[wrapper] Running %s ...\n", replay_script))
run_err <- NULL
tryCatch({
  sys.source(replay_script, envir = .script_env, chdir = FALSE)
}, error = function(e) {
  msg <- conditionMessage(e)
  if (!grepl("__SCRIPT_CALLED_QUIT__", msg, fixed = TRUE)) {
    run_err <<- msg
    cat(sprintf("[wrapper] Script error (captured %d lfcShrink calls before error): %s\n",
                length(.capture_env$calls), msg))
  }
})

calls <- .capture_env$calls
cat(sprintf("[wrapper] Captured %d lfcShrink(apeglm|normal) calls.\n", length(calls)))
if (length(calls) < 2L) {
  stop(sprintf("Expected >= 2 lfcShrink calls to pair buggy vs fixed, got %d (script err: %s)",
               length(calls), ifelse(is.null(run_err), "none", run_err)))
}

# Group calls into (buggy, fixed) pairs by key (same dds dims, resultsNames, coef/contrast, type)
keys <- vapply(calls, `[[`, character(1), "key")
ukeys <- unique(keys)
pairs <- list()

for (k in ukeys) {
  idxs <- which(keys == k)
  if (length(idxs) < 2L) next
  # Identify buggy (is_rep_equal == FALSE) and fixed (is_rep_equal == TRUE) if distinguishable,
  # else pair call 1 as buggy and call 2 as fixed (e.g. near-miss with 0 replaced genes)
  sub <- calls[idxs]
  bug_candidates <- Filter(function(x) isFALSE(x$is_rep_equal), sub)
  fix_candidates <- Filter(function(x) isTRUE(x$is_rep_equal), sub)
  if (length(bug_candidates) >= 1L && length(fix_candidates) >= 1L) {
    bug_c <- bug_candidates[[1]]
    fix_c <- fix_candidates[[1]]
  } else {
    bug_c <- sub[[1]]
    fix_c <- sub[[2]]
  }
  rb <- as.data.frame(bug_c$res_out)
  rf <- as.data.frame(fix_c$res_out)
  if ("padj" %in% colnames(rb) && any(!is.na(rb$padj))) {
    padj_v <- rb$padj
  } else if (!is.null(bug_c$res_in) && "padj" %in% colnames(as.data.frame(bug_c$res_in))) {
    padj_v <- as.data.frame(bug_c$res_in)$padj
  } else {
    padj_v <- tryCatch({
      r0 <- if (!is.null(bug_c$contrast)) DESeq2::results(bug_c$dds, contrast = bug_c$contrast)
            else if (!is.null(bug_c$coef)) DESeq2::results(bug_c$dds, name = if (is.numeric(bug_c$coef)) DESeq2::resultsNames(bug_c$dds)[as.integer(bug_c$coef)] else bug_c$coef)
            else DESeq2::results(bug_c$dds)
      as.data.frame(r0)$padj
    }, error = function(e) if ("svalue" %in% colnames(rb)) rb$svalue else rep(NA_real_, nrow(rb)))
  }
  sig <- !is.na(padj_v) & padj_v < 0.05 & !is.na(rb$log2FoldChange) & !is.na(rf$log2FoldChange)
  dlfc <- abs(rb$log2FoldChange - rf$log2FoldChange)
  n_flips <- sum(sig & (rb$log2FoldChange * rf$log2FoldChange < 0))
  n_d1 <- sum(sig & (dlfc >= 1.0))
  n_rep <- if (bug_c$has_rep_assay) {
    sum(rowSums(DESeq2::counts(bug_c$dds, replaced = TRUE) != DESeq2::counts(bug_c$dds, replaced = FALSE)) > 0)
  } else bug_c$n_rep_flag

  pairs[[length(pairs) + 1L]] <- list(
    key = k,
    bug = bug_c,
    fix = fix_c,
    type = bug_c$type,
    n_genes = nrow(bug_c$dds),
    n_replaced = n_rep,
    n_sig_flips = n_flips,
    n_sig_d1 = n_d1,
    max_dlfc_sig = if (any(sig)) max(dlfc[sig], na.rm = TRUE) else 0.0
  )
}

# Fallback pairing if keys differed slightly (e.g. dds_rep rebuilt with slightly different resultsNames)
if (length(pairs) == 0L && length(calls) >= 2L) {
  bug_c <- calls[[1]]
  fix_c <- calls[[2]]
  rb <- as.data.frame(bug_c$res_out)
  rf <- as.data.frame(fix_c$res_out)
  if ("padj" %in% colnames(rb) && any(!is.na(rb$padj))) {
    padj_v <- rb$padj
  } else if (!is.null(bug_c$res_in) && "padj" %in% colnames(as.data.frame(bug_c$res_in))) {
    padj_v <- as.data.frame(bug_c$res_in)$padj
  } else {
    padj_v <- tryCatch({
      r0 <- if (!is.null(bug_c$contrast)) DESeq2::results(bug_c$dds, contrast = bug_c$contrast)
            else if (!is.null(bug_c$coef)) DESeq2::results(bug_c$dds, name = if (is.numeric(bug_c$coef)) DESeq2::resultsNames(bug_c$dds)[as.integer(bug_c$coef)] else bug_c$coef)
            else DESeq2::results(bug_c$dds)
      as.data.frame(r0)$padj
    }, error = function(e) if ("svalue" %in% colnames(rb)) rb$svalue else rep(NA_real_, nrow(rb)))
  }
  sig <- !is.na(padj_v) & padj_v < 0.05 & !is.na(rb$log2FoldChange) & !is.na(rf$log2FoldChange)
  dlfc <- abs(rb$log2FoldChange - rf$log2FoldChange)
  pairs[[1]] <- list(
    key = "fallback_1_2",
    bug = bug_c,
    fix = fix_c,
    type = bug_c$type,
    n_genes = nrow(bug_c$dds),
    n_replaced = bug_c$n_rep_flag,
    n_sig_flips = sum(sig & (rb$log2FoldChange * rf$log2FoldChange < 0)),
    n_sig_d1 = sum(sig & (dlfc >= 1.0)),
    max_dlfc_sig = if (any(sig)) max(dlfc[sig], na.rm = TRUE) else 0.0
  )
}

cat(sprintf("[wrapper] Formed %d paired (buggy, fixed) contrasts:\n", length(pairs)))
for (i in seq_along(pairs)) {
  p <- pairs[[i]]
  cat(sprintf("  [%d] type=%s genes=%d replaced=%d flips=%d d>=1=%d max_d=%.3f key=%s\n",
              i, p$type, p$n_genes, p$n_replaced, p$n_sig_flips, p$n_sig_d1, p$max_dlfc_sig, p$key))
}

# Choose primary pair matching expected metrics if provided, else highest impact
score_pair <- function(p) {
  sc <- 0
  if (!is.na(exp_shrink) && nzchar(exp_shrink)) {
    if (grepl(p$type, exp_shrink, fixed = TRUE)) sc <- sc + 1000
  }
  if (!is.na(exp_flips)) {
    if (p$n_sig_flips == exp_flips) sc <- sc + 5000
    else sc <- sc - abs(p$n_sig_flips - exp_flips)
  }
  if (!is.na(exp_replaced)) {
    if (p$n_replaced == exp_replaced) sc <- sc + 2000
    else sc <- sc - 0.1 * abs(p$n_replaced - exp_replaced)
  }
  # Tie-breaker: highest flips, then highest d>=1, then highest max_dlfc_sig, then n_replaced
  sc + p$n_sig_flips * 1e-2 + p$n_sig_d1 * 1e-4 + p$max_dlfc_sig * 1e-5 + p$n_replaced * 1e-7
}

scores <- vapply(pairs, score_pair, numeric(1))
best_idx <- which.max(scores)
best <- pairs[[best_idx]]

cat(sprintf("[wrapper] Selected primary pair [%d/%d] (score=%.2f)\n", best_idx, length(pairs), scores[best_idx]))

extra_meta <- list(
  source_script = basename(replay_script),
  n_contrasts_captured = length(pairs),
  selected_pair_index = best_idx,
  all_contrasts_summary = lapply(pairs, function(p) {
    list(
      type = p$type,
      n_genes = p$n_genes,
      n_replaced = p$n_replaced,
      n_sig_flips = p$n_sig_flips,
      n_sig_delta_ge_1 = p$n_sig_d1,
      max_abs_delta_sig = round(p$max_dlfc_sig, 4)
    )
  })
)

export_replay_bundle(
  out_dir = out_bundle_dir,
  dds = best$bug$dds,
  res_buggy = best$bug$res_out,
  res_fixed = best$fix$res_out,
  coef = best$bug$coef,
  contrast = best$bug$contrast,
  res_mle = best$bug$res_in,
  shrinkage_type = best$type,
  extra_meta = extra_meta
)
