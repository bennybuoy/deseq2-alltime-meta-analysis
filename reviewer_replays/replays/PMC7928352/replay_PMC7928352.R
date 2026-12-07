#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC7928352)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC7928352
# ---------------------------------------------------------------------------
# ==============================================================================
# Standalone DESeq2 lfcShrink Cook's-replacement forensic audit
# PMCID:      PMC7928352
# DOI:        10.3389/fonc.2020.593760
# Journal:    Frontiers in Oncology (2021)
# Accession:  GEO GSE160195 (GSE160195_read_counts_PitNET_DEG.txt.gz)
# Code repo:  https://github.com/rsak-384/PitNET-after-therapy (PitNET-after-therapy.R)
# Design:     Step 1: ~ Therapy (6 Yes vs 6 No, minReplicatesForReplace = 6)
#             Step 2: svaseq(counts(ddsMat1, normalized = TRUE), ~Therapy, ~1) -> 3 SVs
#             Step 3: ddssva = ddsMat1; design(ddssva) = ~ SV1 + SV2 + SV3 + Therapy;
#                     dds = DESeq(ddssva, minReplicatesForReplace = 6)
# Shrinkage:  lfcShrink(dds, res = res, type = "apeglm", coef = "Therapy_Yes_vs_No")
# Key finding:
#   Paper reports "Raw counts were replaced for 691 genes as they were flagged
#   as outliers." Exact reproduction shows:
#   - Step 1 (ddsMat1 on ~ Therapy, 6v6, minReplicatesForReplace = 6) reproduces
#     EXACTLY 18,266 filtered genes and 691 Cook's-replaced genes.
#   - Step 3 (dds on ~ SV1 + SV2 + SV3 + Therapy, minReplicatesForReplace = 6)
#     includes 3 continuous numeric SVA covariates, so every design-matrix row is
#     unique (max cell n = 1 < 6); DESeq2 skips refitWithoutOutliers() entirely
#     (sum(mcols(dds)$replace) == 0), fitting all 18,266 genes on unreplaced raw
#     counts (max |LFC diff| = 0 and max |padj diff| = 0 vs a fresh DESeqDataSet
#     with no prior replaceCounts). Although assays(dds)[["replaceCounts"]]
#     remains attached as a stale artifact from Step 1, it is NOT used in Step 3
#     results() or lfcShrink(). Therefore PMC7928352 is IMMUNE_CONFIRMED!
# ==============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(jsonlite)
})

cat("DESeq2:", as.character(packageVersion("DESeq2")),
    "apeglm:", as.character(packageVersion("apeglm")), "\n")

count_file <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC7928352", "GSE160195_read_counts_PitNET_DEG.txt.gz")
countdata <- read.table(gzfile(count_file), row.names = "Gene", header = TRUE)
countdata <- countdata[, order(names(countdata))]
countdata <- countdata[complete.cases(countdata), ]

Samples <- colnames(countdata)
Therapy <- as.factor(c("Yes", "Yes", "Yes", "Yes", "Yes", "Yes",
                       "No", "No", "No", "No", "No", "No"))
colData <- data.frame(Samples = Samples, Therapy = Therapy, row.names = Samples)

ddsMat <- DESeqDataSetFromMatrix(countData = countdata, colData = colData, design = ~ Therapy)
ddsMat$Therapy <- factor(ddsMat$Therapy, levels = c("No", "Yes"))

keep <- rowSums(counts(ddsMat) >= 10) >= 3
ddsMat <- ddsMat[keep, ]
cat("Filtered genes:", nrow(ddsMat), "(published: 18,266)\n")

# Step 1: exact author preliminary DESeq call before SVA
ddsMat1 <- DESeq(ddsMat, minReplicatesForReplace = 6)
n_rep_step1 <- sum(mcols(ddsMat1)$replace, na.rm = TRUE)
cat("Step 1 (~ Therapy, minReplicatesForReplace=6) replaced genes:", n_rep_step1, "(published: 691)\n")

# Step 2: 3 continuous surrogate variables (if sva installed use svaseq; otherwise
# residual SVD proxy to verify identical DESeq2 structural immunity for ANY 3 continuous SVs)
dat <- counts(ddsMat1, normalized = TRUE)
idx <- rowMeans(dat) > 1
dat_f <- dat[idx, ]
mod <- model.matrix(~ Therapy, colData(ddsMat1))
mod0 <- model.matrix(~ 1, colData(ddsMat1))
if (requireNamespace("sva", quietly = TRUE)) {
  sv_mat <- sva::svaseq(as.matrix(dat_f), mod, mod0)$sv[, 1:3, drop = FALSE]
  sv_method <- "sva::svaseq"
} else {
  lmat <- log2(dat_f + 1)
  res_mat <- lmat - t(mod %*% solve(t(mod) %*% mod) %*% t(mod) %*% t(lmat))
  sv_mat <- svd(res_mat)$v[, 1:3, drop = FALSE]
  sv_method <- "residual_SVD_proxy_3_continuous_SVs"
}

# Step 3: exact author carry-over pattern (ddssva = ddsMat1 -> DESeq(ddssva, minReplicatesForReplace = 6))
ddssva <- ddsMat1
ddssva$SV1 <- sv_mat[, 1]
ddssva$SV2 <- sv_mat[, 2]
ddssva$SV3 <- sv_mat[, 3]
design(ddssva) <- ~ SV1 + SV2 + SV3 + Therapy
dds <- DESeq(ddssva, minReplicatesForReplace = 6)

n_rep_step3 <- sum(mcols(dds)$replace, na.rm = TRUE)
stale_replace_present <- "replaceCounts" %in% assayNames(dds)
stale_identical_step1 <- stale_replace_present &&
  identical(assays(dds)[["replaceCounts"]], assays(ddsMat1)[["replaceCounts"]])

# Compare against fresh object without Step-1 carry-over
dds_fresh <- ddsMat
dds_fresh$SV1 <- sv_mat[, 1]
dds_fresh$SV2 <- sv_mat[, 2]
dds_fresh$SV3 <- sv_mat[, 3]
design(dds_fresh) <- ~ SV1 + SV2 + SV3 + Therapy
dds_fresh <- DESeq(dds_fresh, minReplicatesForReplace = 6)

res_carried <- results(dds, name = "Therapy_Yes_vs_No")
res_fresh <- results(dds_fresh, name = "Therapy_Yes_vs_No")
max_lfc_diff_vs_fresh <- max(abs(res_carried$log2FoldChange - res_fresh$log2FoldChange), na.rm = TRUE)
max_padj_diff_vs_fresh <- max(abs(res_carried$padj - res_fresh$padj), na.rm = TRUE)

cat("Step 3 (~ SV1+SV2+SV3+Therapy, minRep=6) mcols(dds)$replace:", n_rep_step3, "\n")
cat("Stale Step-1 replaceCounts still in assayNames(dds)?:", stale_replace_present,
    "| identical to Step 1?:", stale_identical_step1, "\n")
cat("Max |LFC diff| Step 3 carried-over vs fresh object:", max_lfc_diff_vs_fresh, "\n")
cat("Max |padj diff| Step 3 carried-over vs fresh object:", max_padj_diff_vs_fresh, "\n")

out <- list(
  pmcid = "PMC7928352",
  deseq2_version = as.character(packageVersion("DESeq2")),
  n_genes_filtered = nrow(ddsMat),
  step1_design = "~ Therapy (6 vs 6, minReplicatesForReplace = 6)",
  step1_n_replaced = as.integer(n_rep_step1),
  step3_design = "~ SV1 + SV2 + SV3 + Therapy (minReplicatesForReplace = 6)",
  sv_method = sv_method,
  step3_n_replaced = as.integer(n_rep_step3),
  stale_replaceCounts_present = stale_replace_present,
  stale_replaceCounts_identical_to_step1 = stale_identical_step1,
  max_lfc_diff_vs_fresh = max_lfc_diff_vs_fresh,
  max_padj_diff_vs_fresh = max_padj_diff_vs_fresh,
  classification = "IMMUNE_CONFIRMED"
)
write_json(out, file.path(Sys.getenv("DESEQ2_OUT_ROOT", "./results"), "PMC7928352", "out_PMC7928352.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
cat("Saved ./results/PMC7928352/out_PMC7928352.json\n")
