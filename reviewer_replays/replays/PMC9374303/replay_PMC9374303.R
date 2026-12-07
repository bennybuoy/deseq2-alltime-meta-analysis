#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC9374303)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC9374303
# ---------------------------------------------------------------------------
# Standalone replay script for PMC9374303 (Frontiers in Immunology 2022, DOI: 10.3389/fimmu.2022.886468)
# Title: Crohn's disease recurrence updates: first surgery vs. surgical relapse patients display different profiles
#        of ileal microbiota and systemic microbial-associated inflammatory factors
# Accessions: GEO GSE162844 (GSE162844_otu_tax.txt.gz, 20 samples / 10 patients) +
#             GEO GSE198329 (GSE198329_otu_tax.txt.gz, 26 samples / 13 patients) -> 46 ileal mucosa samples (23 CD patients)
# Design per XML Methods & Fig 9:
#   - DESeq2 (v1.22.2) + lfcShrink (testing both type="normal" [v1.22 default] and type="apeglm")
#   - Unpaired First Surgery vs Surgical Relapse within Inflamed (15 vs 8), within NotInflamed (15 vs 8), and pooled (30 vs 16)
#   - Tested at both OTU level and Genus level (tax_glom sum by Genus) with sfType="poscounts" (standard sparse 16S) and "ratio"
# Usage: Rscript replay_PMC9374303.R [data_dir]

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(limma)
  library(edgeR)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
data_dir <- if (length(args) >= 1 && nzchar(args[1])) {
  args[1]
} else {
  file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC9374303")
}

cat(sprintf("PMC9374303 replay | DESeq2 %s | apeglm %s | limma %s\n",
            packageVersion("DESeq2"), packageVersion("apeglm"), packageVersion("limma")))

parse_gse_meta <- function(gse) {
  sm <- readLines(gzfile(file.path(data_dir, paste0(gse, "_series_matrix.txt.gz"))))
  gv <- function(line) gsub('^"|"$', "", strsplit(line, "\t")[[1]][-1])
  titles <- gv(grep("^!Sample_title\t", sm, value = TRUE)[1])
  chars <- lapply(grep("^!Sample_characteristics_ch1\t", sm, value = TRUE), gv)
  n <- length(titles)
  df <- data.frame(
    gse = gse,
    sample_id = NA_character_,
    surgery = NA_character_,
    state = NA_character_,
    patient = NA_character_,
    title = titles,
    stringsAsFactors = FALSE
  )
  # Extract S## from title or sample id characteristic
  m <- regmatches(titles, regexpr("S[0-9]+", titles))
  if (length(m) == n) df$sample_id <- m
  for (ch in chars) {
    for (i in seq_len(n)) {
      kv <- strsplit(ch[i], ":\\s*")[[1]]
      if (length(kv) < 2) next
      k <- tolower(trimws(kv[1])); v <- trimws(kv[2])
      if (k == "sample id") df$sample_id[i] <- sprintf("S%02d", as.integer(sub("^S", "", v)))
      else if (k == "surgery") df$surgery[i] <- tolower(v)
      else if (grepl("disease", k) && !grepl("diagnosis", k)) {
        df$state[i] <- ifelse(grepl("not", v, ignore.case = TRUE), "NotInflamed", "Inflamed")
      } else if (grepl("patient", k) && !grepl("diagnosis", k)) {
        df$patient[i] <- paste0(gse, "_P", v)
      }
    }
  }
  df$sample_id <- sprintf("S%02d", as.integer(sub("^S", "", df$sample_id)))
  df
}

m1 <- parse_gse_meta("GSE162844")
m2 <- parse_gse_meta("GSE198329")
meta <- rbind(m1, m2)
rownames(meta) <- meta$sample_id
cat("Combined sample breakdown (surgery x state):\n")
print(table(meta$surgery, meta$state))

load_otu <- function(gse) {
  df <- read.delim(gzfile(file.path(data_dir, paste0(gse, "_otu_tax.txt.gz"))),
                   check.names = FALSE, stringsAsFactors = FALSE)
  tax_cols <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus")
  samp_cols <- setdiff(colnames(df), c("", "OTU", tax_cols))
  # Normalize S1 -> S01
  norm_s <- sprintf("S%02d", as.integer(sub("^S", "", samp_cols)))
  mat <- as.matrix(df[, samp_cols, drop = FALSE])
  rownames(mat) <- make.unique(as.character(df[[1]]))
  colnames(mat) <- norm_s
  storage.mode(mat) <- "integer"
  # Taxon key for cross-batch merging at Genus level
  tax_key <- apply(df[, tax_cols, drop = FALSE], 1, function(r) paste(ifelse(is.na(r) | !nzchar(r), "Unassigned", r), collapse = ";"))
  list(mat = mat, otu = as.character(df[[1]]), tax = df[, tax_cols, drop = FALSE], tax_key = tax_key)
}

o1 <- load_otu("GSE162844")
o2 <- load_otu("GSE198329")

# Aggregate each batch to Genus (exact tax_glom(physeq, "Genus") equivalent) and merge across all 46 samples
agg_genus <- function(o) {
  g <- o$tax_key
  mat <- rowsum(o$mat, group = g)
  storage.mode(mat) <- "integer"
  mat
}
g1 <- agg_genus(o1)
g2 <- agg_genus(o2)
all_genera <- sort(union(rownames(g1), rownames(g2)))
genus_mat <- matrix(0L, nrow = length(all_genera), ncol = ncol(g1) + ncol(g2),
                    dimnames = list(all_genera, c(colnames(g1), colnames(g2))))
genus_mat[rownames(g1), colnames(g1)] <- g1
genus_mat[rownames(g2), colnames(g2)] <- g2
genus_mat <- genus_mat[, meta$sample_id, drop = FALSE]
cat(sprintf("Merged Genus matrix: %d genera x %d samples\n", nrow(genus_mat), ncol(genus_mat)))

# Also merge OTU level by exact OTU + tax_key within GSE198329 (26 samples: 10 first vs 3 relapse) and combined
run_deseq_arm <- function(cts_in, meta_in, label, shrink_type = "normal", sf_type = "poscounts") {
  keep <- rowSums(cts_in > 0L) >= 2L & rowSums(cts_in) >= 10L
  cts <- cts_in[keep, , drop = FALSE]
  cd <- meta_in
  cd$surgery <- factor(cd$surgery, levels = c("first", "relapse"))

  dds <- DESeqDataSetFromMatrix(countData = cts, colData = cd, design = ~ surgery)
  dds <- DESeq(dds, sfType = sf_type, quiet = TRUE)
  coef_name <- "surgery_relapse_vs_first"
  res_mle <- results(dds, name = coef_name)
  res_bug <- lfcShrink(dds, coef = coef_name, res = res_mle, type = shrink_type, quiet = TRUE)

  dds_rep <- dds
  has_rep <- "replaceCounts" %in% assayNames(dds_rep)
  if (has_rep) {
    counts(dds_rep) <- counts(dds, replaced = TRUE)
  }
  res_fix <- lfcShrink(dds_rep, coef = coef_name, res = res_mle, type = shrink_type, quiet = TRUE)

  rep_flag <- if (!is.null(mcols(dds)$replace)) mcols(dds)$replace else rep(FALSE, nrow(dds))
  rep_flag[is.na(rep_flag)] <- FALSE

  # limma-voom
  dge <- calcNormFactors(DGEList(counts = cts + 1L))
  dm <- model.matrix(~ surgery, data = cd)
  v <- voom(dge, dm, plot = FALSE)
  tt_v <- topTable(eBayes(lmFit(v, dm)), coef = 2, number = Inf, sort.by = "none")
  voom_lfc <- tt_v[rownames(dds), "logFC"]

  # Wilcoxon AUC on DESeq2 normalized counts
  nc <- counts(dds, normalized = TRUE)
  i1 <- which(cd$surgery == "relapse")
  i0 <- which(cd$surgery == "first")
  calc_auc <- function(x) {
    r <- rank(x)
    (sum(r[i1]) - length(i1) * (length(i1) + 1) / 2) / (length(i1) * length(i0))
  }

  b <- res_bug$log2FoldChange
  f <- res_fix$log2FoldChange
  p <- res_mle$padj
  d <- f - b
  valid <- !is.na(b) & !is.na(f)
  sig <- valid & !is.na(p) & (p < 0.05)
  tot_flips <- which(valid & (sign(b) != sign(f)) & (b != 0) & (f != 0))
  sig_flips <- which(sig & (sign(b) != sign(f)) & (b != 0) & (f != 0))
  sig_d1 <- which(sig & abs(d) >= 1.0)

  sf_df <- if (length(sig_flips) > 0) {
    ord <- sig_flips[order(-abs(d[sig_flips]))]
    aucs <- vapply(ord, function(i) calc_auc(nc[i, ]), numeric(1))
    data.frame(
      taxon = rownames(dds)[ord],
      baseMean = round(res_mle$baseMean[ord], 2),
      padj = signif(p[ord], 4),
      mle_lfc = round(res_mle$log2FoldChange[ord], 4),
      buggy_lfc = round(b[ord], 4),
      fixed_lfc = round(f[ord], 4),
      delta = round(d[ord], 4),
      voom_lfc = round(voom_lfc[ord], 4),
      voom_agrees_fixed = sign(voom_lfc[ord]) == sign(f[ord]),
      wilcox_auc = round(aucs, 4),
      wilcox_agrees_fixed = ((aucs > 0.5) & (f[ord] > 0)) | ((aucs < 0.5) & (f[ord] < 0)),
      stringsAsFactors = FALSE
    )
  } else data.frame()

  v_ag <- if (nrow(sf_df) > 0) sum(sf_df$voom_agrees_fixed, na.rm = TRUE) else 0L
  w_ag <- if (nrow(sf_df) > 0) sum(sf_df$wilcox_agrees_fixed, na.rm = TRUE) else 0L
  max_ds <- if (any(sig)) max(abs(d[sig]), na.rm = TRUE) else 0
  max_da <- if (any(valid)) max(abs(d[valid]), na.rm = TRUE) else 0

  cat(sprintf("  %-34s [%s/%s] (%dv%d): tested=%d | repl=%d | sig05=%d | tot_flips=%d | sig_flips=%d | d>=1=%d | max_d_sig=%.4f | max_d_all=%.4f | voom=%d/%d | auc=%d/%d\n",
              label, shrink_type, sf_type, length(i1), length(i0), sum(valid), sum(rep_flag), sum(sig),
              length(tot_flips), length(sig_flips), length(sig_d1), max_ds, max_da,
              v_ag, nrow(sf_df), w_ag, nrow(sf_df)))
  if (nrow(sf_df) > 0) print(sf_df)

  list(
    label = label,
    shrinkage = shrink_type,
    sf_type = sf_type,
    n_relapse = length(i1),
    n_first = length(i0),
    n_genes_tested = sum(valid),
    n_sig05 = sum(sig),
    n_replaced = sum(rep_flag),
    n_total_flips = length(tot_flips),
    n_sig_flips = length(sig_flips),
    n_sig_delta_ge_1 = length(sig_d1),
    max_abs_delta_sig = round(max_ds, 4),
    max_abs_delta_all = round(max_da, 4),
    voom_fixed = v_ag,
    voom_total = nrow(sf_df),
    wilcox_fixed = w_ag,
    wilcox_total = nrow(sf_df),
    sig_flips = sf_df
  )
}

arms <- list()
for (st in c("normal", "apeglm")) {
  # Inflamed mucosa: 8 relapse vs 15 first surgery
  sel_inf <- meta$state == "Inflamed"
  arms[[paste0("Genus_Inflamed_", st)]] <- run_deseq_arm(genus_mat[, sel_inf], meta[sel_inf, ], "Genus_Inflamed", st, "poscounts")
  # NotInflamed mucosa: 8 relapse vs 15 first surgery
  sel_ni <- meta$state == "NotInflamed"
  arms[[paste0("Genus_NotInflamed_", st)]] <- run_deseq_arm(genus_mat[, sel_ni], meta[sel_ni, ], "Genus_NotInflamed", st, "poscounts")
  # Pooled mucosa: 16 relapse vs 30 first surgery
  arms[[paste0("Genus_Pooled46_", st)]] <- run_deseq_arm(genus_mat, meta, "Genus_Pooled46", st, "poscounts")
}

# Also OTU-level on GSE198329 (26 samples: 20 first vs 6 relapse -> first >= 7!) and GSE162844 (20 samples: 10 first vs 10 relapse!)
m1_ord <- m1[match(colnames(o1$mat), m1$sample_id), ]
m2_ord <- m2[match(colnames(o2$mat), m2$sample_id), ]
for (st in c("normal", "apeglm")) {
  arms[[paste0("OTU_GSE162844_20_", st)]] <- run_deseq_arm(o1$mat, m1_ord, "OTU_GSE162844_20", st, "poscounts")
  arms[[paste0("OTU_GSE198329_26_", st)]] <- run_deseq_arm(o2$mat, m2_ord, "OTU_GSE198329_26", st, "poscounts")
}

out <- list(
  pmcid = "PMC9374303",
  accessions = c("GSE162844", "GSE198329"),
  design = "~ surgery (relapse vs first)",
  arms = arms
)
out_path <- file.path(data_dir, "replay_output.json")
write_json(out, out_path, auto_unbox = TRUE, pretty = TRUE)
cat("Wrote:", out_path, "\n")
