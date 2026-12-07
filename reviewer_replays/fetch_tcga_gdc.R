#!/usr/bin/env Rscript
# Fetch live TCGA STAR raw integer counts from NCI GDC via TCGAbiolinks
# and save <PROJECT>_clean.rds into the target directory for portable reviewer replays.
#
# Usage:
#   Rscript reviewer_replays/fetch_tcga_gdc.R BRCA,LUAD,KIRC ./reviewer_replays/cache/tcga_clean_rds

suppressPackageStartupMessages({
  if (!requireNamespace("TCGAbiolinks", quietly = TRUE) ||
      !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Install Bioconductor packages TCGAbiolinks and SummarizedExperiment first.")
  }
  library(TCGAbiolinks)
  library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript fetch_tcga_gdc.R <PROJECT1,PROJECT2,...> [out_dir]")
}
projects <- strsplit(args[1], ",", fixed = TRUE)[[1]]
out_dir <- if (length(args) >= 2) args[2] else Sys.getenv("DESEQ2_TCGA_DIR", "./data/tcga_clean_rds")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
gdc_cache <- file.path(out_dir, "GDCdata")
dir.create(gdc_cache, recursive = TRUE, showWarnings = FALSE)

for (proj in projects) {
  proj <- toupper(trimws(proj))
  out_rds <- file.path(out_dir, paste0(proj, "_clean.rds"))
  if (file.exists(out_rds)) {
    message("[cached] ", out_rds)
    next
  }
  message("[GDC query] TCGA-", proj)
  q <- GDCquery(
    project = paste0("TCGA-", proj),
    data.category = "Transcriptome Profiling",
    data.type = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )
  GDCdownload(q, directory = gdc_cache)
  se <- GDCprepare(q, directory = gdc_cache)
  cnt <- assay(se, "unstranded")
  storage.mode(cnt) <- "integer"
  meta <- as.data.frame(colData(se))
  row_df <- as.data.frame(rowData(se))
  obj <- list(
    counts = cnt,
    sample_meta = meta,
    gene_info = row_df,
    colData = meta,
    rowData = row_df,
    project = paste0("TCGA-", proj)
  )
  saveRDS(obj, out_rds)
  message("[saved] ", out_rds, " (", nrow(cnt), " genes x ", ncol(cnt), " samples)")
}
