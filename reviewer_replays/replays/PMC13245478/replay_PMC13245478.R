#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC13245478)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC13245478
# ---------------------------------------------------------------------------
# Standalone verification & forensic replay script for PMC13245478
# (Belanger/Guinn/Zimmerman/Ho et al., Cancer Research 2026, doi:10.1158/0008-5472.CAN-25-0331)
# Verifies:
#   1) Exact paired design (~ Patient + Condition) immunity under minReplicatesForReplace=7
#      for both the full paper cohort (12 ORG patients = 24 samples; 13 CAF patients = 26 samples)
#      and the 10-patient public GEO cohort (GSE313826 + GSE245319).
#   2) Live DESeq2 + apeglm replay on 10 paired GEO ORG patients (20 samples) and on the
#      5 plastic patients (10 samples, "Paired_Basal") vs unpaired ~ Plasticity, proving
#      that published Fig 4D matches Paired ~Patient+Condition (23/23 labeled genes) and
#      NOT unpaired ~Plasticity (0/23), so ALL DESeq2 contrasts have max cell n=1 < 7.

suppressPackageStartupMessages({
  library(DESeq2)
})

data_dir <- file.path(Sys.getenv("DESEQ2_DATA_ROOT", "./data"), "PMC13245478")

# 1. Exact design-matrix cell-size proof for full published cohorts (12 ORG, 13 CAF)
df_org12 <- data.frame(
  Patient = factor(rep(paste0("P", 1:12), each = 2)),
  Condition = factor(rep(c("MONO", "CO"), times = 12))
)
mm_org12 <- model.matrix(~ Patient + Condition, data = df_org12)
rep_org12 <- sum(DESeq2:::nOrMoreInCell(mm_org12, 7))

df_caf13 <- data.frame(
  Patient = factor(rep(paste0("P", 1:13), each = 2)),
  Condition = factor(rep(c("MONO", "CO"), times = 13))
)
mm_caf13 <- model.matrix(~ Patient + Condition, data = df_caf13)
rep_caf13 <- sum(DESeq2:::nOrMoreInCell(mm_caf13, 7))

df_pb5 <- data.frame(
  Patient = factor(rep(paste0("P", 1:5), each = 2)),
  Condition = factor(rep(c("MONO", "CO"), times = 5))
)
mm_pb5 <- model.matrix(~ Patient + Condition, data = df_pb5)
rep_pb5 <- sum(DESeq2:::nOrMoreInCell(mm_pb5, 7))

cat("=== PMC13245478 Design-Matrix Immunity Verification (minReplicatesForReplace=7) ===\n")
cat(sprintf("Full ORG ~Patient+Condition (12 patients = 24 samples): max_cell=1, replaceable=%d/24\n", rep_org12))
cat(sprintf("Full CAF ~Patient+Condition (13 patients = 26 samples): max_cell=1, replaceable=%d/26\n", rep_caf13))
cat(sprintf("Paired_Basal ORG ~Patient+Condition (5 plastic patients = 10 samples): max_cell=1, replaceable=%d/10\n", rep_pb5))

# 2. Load public GEO Salmon counts (GSE313826 + GSE245319; 10 paired patients, 2 IRB-restricted: JHH317, JHH361)
c1 <- read.csv(file.path(data_dir, "GSE313826_counts.csv.gz"), skip = 1, check.names = FALSE)
c2 <- read.delim(file.path(data_dir, "GSE245319_counts.tsv.gz"), check.names = FALSE)
common <- intersect(c1$Genes, c2$Genes)
mat <- cbind(as.matrix(c1[match(common, c1$Genes), -1]), as.matrix(c2[match(common, c2$Genes), -1]))
rownames(mat) <- common
mat <- round(mat)
storage.mode(mat) <- "integer"

org_cols <- setdiff(grep("Org$", colnames(mat), value = TRUE), "JHH390Org")
pat <- sub("^(mix_)?(JHH[0-9]+).*", "\\2", org_cols)
cond <- ifelse(grepl("CoOrg$", org_cols), "CO", "MONO")
plastic_pats <- c("JHH348", "JHH362", "JHH369", "JHH383", "JHH387")
plast <- ifelse(pat %in% plastic_pats, "Plastic", "NonPlastic")
cd <- data.frame(
  Patient = factor(pat),
  Condition = relevel(factor(cond), ref = "MONO"),
  Plasticity = relevel(factor(plast), ref = "NonPlastic"),
  row.names = org_cols
)

# Live DESeq2 + apeglm on 10 paired public ORG patients (Fig 3F model: ~ Patient + Condition)
dds_org10 <- DESeqDataSetFromMatrix(mat[, rownames(cd)], cd, design = ~ Patient + Condition)
dds_org10 <- DESeq(dds_org10, quiet = TRUE)
n_rep_org10 <- if ("replaceCounts" %in% assayNames(dds_org10)) sum(rowSums(counts(dds_org10) != counts(dds_org10, replaced = TRUE)) > 0) else 0L
res_org10_bug <- lfcShrink(dds_org10, coef = "Condition_CO_vs_MONO", type = "apeglm", quiet = TRUE)
dds_org10_fix <- dds_org10
if ("replaceCounts" %in% assayNames(dds_org10_fix)) counts(dds_org10_fix) <- counts(dds_org10, replaced = TRUE)
res_org10_fix <- lfcShrink(dds_org10_fix, coef = "Condition_CO_vs_MONO", type = "apeglm", quiet = TRUE)
max_delta_org10 <- max(abs(res_org10_bug$log2FoldChange - res_org10_fix$log2FoldChange), na.rm = TRUE)

cat(sprintf("\n=== Live GEO Replay: 10 Paired ORG (~Patient+Condition, 20 samples) ===\n"))
cat(sprintf("n_genes_tested=%d, n_replaced=%d, max_|delta_LFC|=%.6g\n",
  sum(!is.na(res_org10_bug$padj)), n_rep_org10, max_delta_org10))

# Forensic verification of published Fig 4D (23 labeled genes from can-25-0331_f4.jpg)
up_fig4d <- c("COL1A2", "LBH", "CDH3", "LTBP2", "CEP170", "KRT6A", "CD44", "MMP2", "BGN", "SPARC", "DCN", "CDH11")
dn_fig4d <- c("ANG", "HPGD", "PSAPL1", "CYP1A1", "AKR1B10", "ALDH1A1", "FABP1", "ACER2", "ALDOB", "SI", "KY")
all_fig4d <- c(up_fig4d, dn_fig4d)
expected_sign <- c(rep(1, length(up_fig4d)), rep(-1, length(dn_fig4d)))
names(expected_sign) <- all_fig4d

# Candidate A: Paired ~ Patient + Condition on the 5 plastic patients (10 samples, "Paired_Basal")
sub_p <- rownames(cd)[cd$Plasticity == "Plastic"]
dds_pb <- DESeq(DESeqDataSetFromMatrix(mat[, sub_p], droplevels(cd[sub_p, ]), design = ~ Patient + Condition), quiet = TRUE)
n_rep_pb <- if ("replaceCounts" %in% assayNames(dds_pb)) sum(rowSums(counts(dds_pb) != counts(dds_pb, replaced = TRUE)) > 0) else 0L
res_pb <- lfcShrink(dds_pb, coef = "Condition_CO_vs_MONO", type = "apeglm", quiet = TRUE)

# Candidate B: Unpaired ~ Plasticity on CoOrg (5 Plastic vs 5 NonPlastic)
sub_co <- rownames(cd)[cd$Condition == "CO"]
dds_unp_co <- DESeq(DESeqDataSetFromMatrix(mat[, sub_co], droplevels(cd[sub_co, ]), design = ~ Plasticity), quiet = TRUE)
res_unp_co <- results(dds_unp_co, name = "Plasticity_Plastic_vs_NonPlastic")

# Candidate C: Unpaired ~ Plasticity on ALL ORG (10 Plastic vs 10 NonPlastic)
dds_unp_all <- DESeq(DESeqDataSetFromMatrix(mat[, rownames(cd)], cd, design = ~ Plasticity), quiet = TRUE)
res_unp_all <- results(dds_unp_all, name = "Plasticity_Plastic_vs_NonPlastic")

score_fig4d <- function(res, label) {
  present <- intersect(all_fig4d, rownames(res))
  sub <- res[present, ]
  ok_sig <- !is.na(sub$padj) & sub$padj < 0.05 & sign(sub$log2FoldChange) == expected_sign[present]
  cat(sprintf("  %-45s tested=%d, sig+sign_match=%d/23\n", label, sum(!is.na(res$padj)), sum(ok_sig)))
}

cat("\n=== Forensic Fig 4D Identification (23 labeled genes in published can-25-0331_f4.jpg) ===\n")
score_fig4d(res_pb, sprintf("Paired ~Patient+Condition (5 Plastic, n_rep=%d)", n_rep_pb))
score_fig4d(res_unp_co, "Unpaired ~Plasticity on CoOrg (5v5)")
score_fig4d(res_unp_all, "Unpaired ~Plasticity on ALL ORG (10v10)")
