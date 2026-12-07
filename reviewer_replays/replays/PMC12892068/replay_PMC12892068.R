#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# Portable Reviewer Replay Script (PMC12892068)
# Generated side-by-side from archived replays/ without modifying audit logic.
# Configure directories via CLI args (data_dir, out_json) or env vars:
#   DESEQ2_DATA_ROOT (default: ./data)
#   DESEQ2_OUT_ROOT  (default: ./results)
#   DESEQ2_TCGA_DIR  (default: ./data/tcga_clean_rds)
# Auto-download public inputs & run: python3 reviewer_replays/fetch_and_run.py --pmcid PMC12892068
# ---------------------------------------------------------------------------
# Standalone design-immunity verification script for PMC12892068
# (Ophthalmology Science 2026, doi:10.1016/j.xops.2025.101062; Figshare 10.6084/m9.figshare.28757048)
# Verifies exact Table 1 sample metadata under BOTH published DESeq2 v1.42.1 + apeglm designs:
#   1) Primary pseudobulk DE (Tables S4-S6): ~ batch + age_group (18 samples, 11 batches B01-B11)
#   2) Donor-level sensitivity PB-DE (Table S7): ~ sex + DM_status + age_group (12 donors)
# Proves DESeq2:::nOrMoreInCell(modelMatrix, 7) == 0 for both designs (max cell size <= 3 < 7).

suppressPackageStartupMessages({
  library(DESeq2)
})

# Exact Table 1 from PMC12892068 XML
tbl1 <- data.frame(
  Sample = paste0("S", 1:18),
  Donor = c("D1","D2","D3","D4","D5","D6","D7","D7","D8","D8","D9","D9","D10","D10","D11","D11","D12","D12"),
  batch = factor(c("B01","B02","B03","B04","B04","B05","B06","B06","B07","B07","B08","B08","B09","B09","B10","B10","B11","B11")),
  sex = factor(c("M","M","M","F","F","M","F","F","F","F","M","M","M","M","M","M","M","M")),
  dm_raw = c("DM","Non-DM","Non-DM","Non-DM","Non-DM","Non-DM","Non-DM","Non-DM","DM","DM","DR","DR","DR","DR","DR","DR","DR","DR"),
  age_group = factor(c("Old","Young","Old","Young","Old","Young","Old","Old","Young","Young","Young","Young","Young","Young","Old","Old","Old","Old")),
  stringsAsFactors = FALSE
)
tbl1$DM_status <- factor(ifelse(tbl1$dm_raw == "Non-DM", "Non-DM", "DM_DR"))

# Design 1: Primary PB-DE (~ batch + age_group, 18 samples)
mm1 <- model.matrix(~ batch + age_group, data = tbl1)
cell_counts1 <- table(tbl1$batch, tbl1$age_group)
rep1 <- DESeq2:::nOrMoreInCell(mm1, 7)

# Design 2: Donor-level sensitivity PB-DE (~ sex + DM_status + age_group, 12 donors)
donors <- tbl1[!duplicated(tbl1$Donor), ]
mm2 <- model.matrix(~ sex + DM_status + age_group, data = donors)
cell_counts2 <- table(donors$sex, donors$DM_status, donors$age_group)
rep2 <- DESeq2:::nOrMoreInCell(mm2, 7)

# Design 3: Unadjusted donor-level (~ age_group, 12 donors: 6 Young vs 6 Old)
mm3 <- model.matrix(~ age_group, data = donors)
rep3 <- DESeq2:::nOrMoreInCell(mm3, 7)

cat("=== PMC12892068 Exact DESeq2 Design-Cell Immunity Verification (minReplicatesForReplace=7) ===\n")
cat(sprintf("Primary PB-DE (~ batch + age_group, N=18, 11 batches):\n"))
cat(sprintf("  rank=%d, ncol=%d, max_cell_size=%d, replaceable_samples=%d/18\n",
  qr(mm1)$rank, ncol(mm1), max(cell_counts1), sum(rep1)))
print(cell_counts1)

cat(sprintf("\nDonor-level sensitivity PB-DE (~ sex + DM_status + age_group, N=12 donors):\n"))
cat(sprintf("  rank=%d, ncol=%d, max_cell_size=%d, replaceable_donors=%d/12\n",
  qr(mm2)$rank, ncol(mm2), max(cell_counts2), sum(rep2)))
print(cell_counts2)

cat(sprintf("\nUnadjusted donor-level (~ age_group, N=12 donors: 6 Young vs 6 Old):\n"))
cat(sprintf("  max_cell_size=6, replaceable_donors=%d/12\n", sum(rep3)))
