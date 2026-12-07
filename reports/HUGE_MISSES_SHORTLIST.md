# Huge Misses & Flagship Showcase Shortlist — All-Time DESeq2 `lfcShrink` Split-Brain Census (`2017–2026`)

**Compiled (UTC):** `2026-12-03T09:19:39Z`  
**Sign Convention:** **`❌`** = buggy default `lfcShrink(type = "apeglm" | "normal")`; **`✅`** = replacement-consistent `counts(dds_rep) <- counts(dds, replaced = TRUE); lfcShrink(dds_rep, ...)`.

---

## 1. Wave 5 (`census_alltime`: 2018–2023 + Newly Indexed) Top Showcase `REPLAYED_SIG_FLIP` Hits (`47` Total)

| Rank | PMCID | Journal (Date) | Shrinkage | Primary Contrast | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` | Top Flipped Gene |
|---:|---|---|---|---|---:|---:|---:|---:|---:|---|
| 1 | **PMC9980163** | Nature (2023-01) | `apeglm` | `primary_EAE_vs_healthy_Aqp4pos` | **179** | 508 | 13.54 | 167/179 | 173/179 | `Gm49553` (-0.00 ❌ → +4.95 ✅) |
| 2 | **PMC9719521** | Nature Communications (2022-12) | `apeglm` | `status_ER_pos_vs_ER_neg (44 ER_pos vs 1...` | **811** | 1,513 | 3.33 | 806/811 | 806/811 | `BRCA_124194` |
| 3 | **PMC8595642** | Cell Reports (2021-11) | `apeglm` | `groups_Low_NE_vs_High_NE` | **100** | 580 | 7.10 | 92/100 | 93/100 | `COL1A2` (+4.92 ❌ → -2.18 ✅) |
| 4 | **PMC9922463** | Cancer Cell International (2023-02) | `apeglm` | `GH_vs_NFPA` | **53** | 254 | 9.11 | 53/53 | 52/53 | `ENSG00000163395.17` (+2.03 ❌ → -2.47 ✅) |
| 5 | **PMC9902330** | Stem Cell Reviews and Reports (2022-08) | `apeglm` | `celltype_iPSdMiG_vs_Primary_Microglia (...` | **36** | 379 | 7.51 | 36/36 | 36/36 | `IL13RA2` |
| 6 | **PMC7612252** | Leukemia (2020-06) | `apeglm` | `primary_surv_top10pct_13v13 (LIMK1_high...` | **73** | 394 | 10.40 | 72/73 | 72/73 | `FIGN` (+7.52 ❌ → -1.51 ✅) |
| 7 | **PMC9729884** | Cell Reports Medicine (2022-11) | `normal (DESeq2 v1.16.1 lfcShrink — sole shrinkage method available in v1.16.1 prior to apeglm in v1.20)` | `ProxProlif_vs_Rest (30 ProxProlif vs 57...` | **36** | 76 | 5.29 | 35/36 | 35/36 | `PROSP` |
| 8 | **PMC9123517** | Investigative Ophthalmology & Visual Science (2022-05) | `normal` | `PVR_vs_ILM (PVR n=10 vs macular-hole IL...` | **343** | 470 | 8.02 | 325/343 | 343/343 | `KRT13` (-4.73 ❌ → +3.29 ✅) |
| 9 | **PMC8996906** | Cancers (2022-03) | `apeglm` | `tcga_brca_basal_vs_matched_normal` | **108** | 621 | 11.55 | 97/108 | 102/108 | `TNFSF11` (-3.90 ❌ → +1.38 ✅) |
| 10 | **PMC10436499** | Journal of Translational Medicine (2023-08) | `apeglm` | `EAC_CLDN6_low_vs_Benign (TCGA-ESCA EAC ...` | **152** | 415 | 10.11 | 146/152 | 140/152 | `KRTAP3-2` (-6.37 ❌ → +3.74 ✅) |
| 11 | **PMC9019032** | Nature Communications (2022-04) | `apeglm` | `alphaPM (n=7) vs sorted_beta (n=5)` | **4** | 36 | 5.47 | 4/4 | 4/4 | AGR2 (padj=1.92e-03, baseMean=9.99): bug |
| 12 | **PMC8202013** | Frontiers in Immunology (2021-05) | `apeglm` | `OXY0_vs_HLTY (n=23 vs 27)` | **21** | 44 | 6.05 | 21/21 | 21/21 | `IGLV2-11` (-1.64 ❌ → +1.64 ✅) |
| 13 | **PMC8829779** | iScience (2022-01) | `normal` | `group_AT1_like_vs_AEC_lines` | **64** | 116 | 7.43 | 64/64 | 64/64 | `ESRG` |
| 14 | **PMC7708076** | Nucleic Acids Research (2020-11) | `apeglm` | `NASH_vs_healthy (GSE126848, n=16 vs 14)` | **3** | 14 | 5.18 | 3/3 | 3/3 | `ENSG00000221890` (-0.26 ❌ → +1.95 ✅) |
| 15 | **PMC8834136** | Cancers (2022-02) | `apeglm` | `sf3b1_status_SF3B1mut_vs_SF3B1wt` | **19** | 175 | 7.41 | 19/19 | 19/19 | `DLX6-AS1` |
| 16 | **PMC9683900** | The Journal of Experimental Medicine (2022-11) | `apeglm` | `condition_Active_UC_vs_Healthy` | **2** | 7 | 3.76 | 2/2 | 2/2 | `FAM9C` |
| 17 | **PMC7650662** | Cancers (2020-09) | `normal (unspecified in paper; DESeq2 default under R 3.5.2/DESeq2 1.22); apeglm sensitivity also flips` | `Poor_vs_Good (TCGA-LAML Poor n=32 vs Go...` | **28** | 206 | 4.33 | 27/28 | 27/28 | `BEGAIN` (-2.37 ❌ → +1.58 ✅) |
| 18 | **PMC10443211** | The Journal of Experimental Medicine (2023-08) | `apeglm` | `B6: injection_hTauP301L_vs_eGFP` | **2** | 3 | 2.87 | 2/2 | 2/2 | `1500015O10Rik` (-0.10 ❌ → +0.71 ✅) |
| 19 | **PMC10579337** | Nature Communications (2023-10) | `normal` | `CA_group_high_vs_low` | **7** | 2 | 1.06 | 5/7 | 5/7 | `CA3` (+0.30 ❌ → -0.76 ✅) |
| 20 | **PMC10694665** | Cell Reports Medicine (2023-11) | `apeglm` | `Condition_24_OH_vs_DMSO` | **2** | 2 | 2.21 | 2/2 | 2/2 | `Chac1` (-1.53 ❌ → +0.68 ✅) |
| 21 | **PMC10036311** | Cytokine (2023-03) | `normal` | `title_prefix_204_vs_138 (Covid_204 vs O...` | **13** | 14 | 1.37 | 13/13 | 13/13 | `IVL` (-0.03 ❌ → +1.23 ✅) |
| 22 | **PMC9262879** | Nature Communications (2022-07) | `apeglm` | `RNAseq4_exact_supfig5_3WT_vs_9FEC` | **1** | 1 | 2.17 | 1/1 | 1/1 | `Manes.S040716` |
| 23 | **PMC8000255** | Cells (2021-03) | `apeglm` | `GSE89408_All_RA_n139: acpa_fac_Positive...` | **5** | 57 | 7.04 | 5/5 | 5/5 | `PLIN5` (-0.00 ❌ → +1.29 ✅) |
| 24 | **PMC9599154** | Biomedicines (2022-09) | `apeglm` | `pairwise_Nonag_vs_Child_rowSums10` | **7** | 16 | 6.87 | 7/7 | 7/7 | `BCHE` |
| 25 | **PMC10843743** | Kidney international (2023-11) | `apeglm` | `Medulla_vs_Cortex_GTEx_v8_reassigned_9v80` | **14** | 46 | 3.23 | 13/14 | 14/14 | `LINC00906` (+0.11 ❌ → -2.62 ✅) |

---

## 2. Landmark Mechanistic & Forensic Case Studies (Wave 5)

- **`PMC10560290`** (*Nature Communications (2023-10)*) — **`IMMUNE_CONFIRMED`**: Authors manually modified lfcShrink(type='apeglm') to use DESeq2 Cook's-replaced counts so shrunk and unshrunk results match.
  - *Audit detail:* manually_patched_lfcShrink_replaced_counts
- **`PMC10146144`** (*Journal of Fungi (2023-04)*) — **`BLOCKED_DATA`**: Authors explicitly observed a single outlier flipping the shrunk LFC sign in DESeq2.
  - *Audit detail:* no_raw_count_matrix_deposited
- **`PMC9354612`** (*Frontiers in Cellular and Infection Microbiology (2022-07)*) — **`REPLAYED_SHIFT_ONLY`**: Explicitly lowered minReplicatesForReplace = 3 (with poscounts + apeglm) on 14 MB leprosy patients.
  - *Audit detail:* ~ responder (CH before/after MDT, R n=3 vs NR n=4; authors set sfType="poscounts" AND minReplicatesForReplace=3)
- **`PMC7928352`** (*Frontiers in Oncology (2021-02)*) — **`IMMUNE_CONFIRMED`**: Explicitly reported 691 Cook's-replaced genes in a PitNET DESeq2 + apeglm cohort.
  - *Audit detail:* continuous_SVA_covariates_in_final_model_replace_flags_zero

---

## 3. Cross-Wave Top 30 Flagship Showcase Hits Across All Exhaustive Unbiased Census Waves (`W3 + W4 + W5`: `95` `REPLAYED_SIG_FLIP` Papers)

| Rank | Wave | PMCID | Journal (Date) | Primary Contrast | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` |
|---:|---|---|---|---|---:|---:|---:|---:|---:|
| 1 | `W5 (census_alltime)` | **PMC9980163** | Nature (2023-01) | `primary_EAE_vs_healthy_Aqp4pos` | **179** | 508 | 13.54 | 167/179 | 173/179 |
| 2 | `W4 (census_3yr)` | **PMC10721793** | Nature Communications (2023-12) | `primary_raw2sd_apeglm` | **610** | 1,040 | 7.09 | 609/610 | 608/610 |
| 3 | `W5 (census_alltime)` | **PMC9719521** | Nature Communications (2022-12) | `status_ER_pos_vs_ER_neg (44 ER_pos vs 15 ...` | **811** | 1,513 | 3.33 | 806/811 | 806/811 |
| 4 | `W5 (census_alltime)` | **PMC8595642** | Cell Reports (2021-11) | `groups_Low_NE_vs_High_NE` | **100** | 580 | 7.10 | 92/100 | 93/100 |
| 5 | `W5 (census_alltime)` | **PMC9922463** | Cancer Cell International (2023-02) | `GH_vs_NFPA` | **53** | 254 | 9.11 | 53/53 | 52/53 |
| 6 | `W4 (census_3yr)` | **PMC13419425** | bioRxiv (2026-07) | `Mg_vs_Mono_64v22` | **477** | 3,089 | 12.02 | 428/477 | 446/477 |
| 7 | `W4 (census_3yr)` | **PMC10982989** | Cell Reports Medicine (2024-02) | `TCGA_LUAD_High_PI_vs_Low_PI` | **88** | 381 | 5.78 | 82/88 | 81/88 |
| 8 | `W4 (census_3yr)` | **PMC13713623** | Frontiers in Cell and Developmental Biology (2026-10) | `TCGA-THCA primary tumors: N1 vs N0 (singl...` | **75** | 152 | 6.98 | 69/75 | 68/75 |
| 9 | `W5 (census_alltime)` | **PMC9902330** | Stem Cell Reviews and Reports (2022-08) | `celltype_iPSdMiG_vs_Primary_Microglia (9 ...` | **36** | 379 | 7.51 | 36/36 | 36/36 |
| 10 | `W5 (census_alltime)` | **PMC7612252** | Leukemia (2020-06) | `primary_surv_top10pct_13v13 (LIMK1_high_v...` | **73** | 394 | 10.40 | 72/73 | 72/73 |
| 11 | `W3 (census_447)` | **PMC12879437** | Journal of Animal Science and Biotechnology/Journal of animal science and biotechnology (2026-02) | `sheep_dairy_vs_nondairy_S20` | **32** | 80 | 7.63 | 29/32 | 32/32 |
| 12 | `W3 (census_447)` | **PMC11970547** | International Journal of Cancer (2024-12) | `H2AX_low_91_vs_GTEx_EsophMusc_30` | **145** | 588 | 10.99 | 145/145 | 145/145 |
| 13 | `W5 (census_alltime)` | **PMC9729884** | Cell Reports Medicine (2022-11) | `ProxProlif_vs_Rest (30 ProxProlif vs 57 R...` | **36** | 76 | 5.29 | 35/36 | 35/36 |
| 14 | `W5 (census_alltime)` | **PMC9123517** | Investigative Ophthalmology & Visual Science (2022-05) | `PVR_vs_ILM (PVR n=10 vs macular-hole ILM ...` | **343** | 470 | 8.02 | 325/343 | 343/343 |
| 15 | `W5 (census_alltime)` | **PMC8996906** | Cancers (2022-03) | `tcga_brca_basal_vs_matched_normal` | **108** | 621 | 11.55 | 97/108 | 102/108 |
| 16 | `W3 (census_447)` | **PMC13061324** | PLoS Computational Biology (2026-03) | `BRCA (matched 111 tumor vs 111 normal)` | **195** | 360 | 9.89 | 185/195 | 186/195 |
| 17 | `W5 (census_alltime)` | **PMC10436499** | Journal of Translational Medicine (2023-08) | `EAC_CLDN6_low_vs_Benign (TCGA-ESCA EAC CL...` | **152** | 415 | 10.11 | 146/152 | 140/152 |
| 18 | `W3 (census_447)` | **PMC13739945** | Acta Neuropathologica (2026-11) | `all_eligible_6q_loss_vs_other (~ batch + ...` | **29** | 74 | 4.90 | 26/29 | 28/29 |
| 19 | `W4 (census_3yr)` | **PMC11801271** | Briefings in Bioinformatics (2025-02) | `Lung_vs_Adipose_Subcut` | **86** | 214 | 10.88 | 86/86 | 86/86 |
| 20 | `W3 (census_447)` | **PMC12407147** | Frontiers in Anesthesiology (2024-12) | `TCGA_LUAD_FGA (Low <= 0.318 [n=317] vs Hi...` | **237** | 358 | 7.36 | 230/237 | 229/237 |
| 21 | `W3 (census_447)` | **PMC13678053** | Translational Oncology (2026-10) | `condition_Tumor_vs_Normal` | **123** | 603 | 8.33 | 117/123 | 116/123 |
| 22 | `W3 (census_447)` | **PMC13502177** | JCI Insight (2026-06) | `TCGA_SARC_UPS_vs_GTEx_EsoMusc_plus_Fibrob...` | **156** | 534 | 7.83 | 135/156 | 151/156 |
| 23 | `W3 (census_447)` | **PMC12103653** | MedComm (2025-05) | `condition_Tumor_vs_Normal` | **61** | 589 | 10.51 | 50/61 | 56/61 |
| 24 | `W4 (census_3yr)` | **PMC11511894** | Scientific Reports (2024-10) | `LUNG (39 RAS_mut vs 66 WT; 6 RAS-engaged ...` | **80** | 583 | 8.95 | 78/80 | 77/80 |
| 25 | `W4 (census_3yr)` | **PMC10814462** | Cancers (2024-01) | `primary_table1_quantile_45.15pct` | **161** | 345 | 6.42 | 154/161 | 155/161 |
| 26 | `W3 (census_447)` | **PMC13704336** | Genes (2026-09) | `Condition_Tumor_vs_NonTumor` | **57** | 313 | 10.96 | 41/57 | 44/57 |
| 27 | `W3 (census_447)` | **PMC12403600** | Mobile DNA (2025-09) | `primary_rowSums_ge_10` | **63** | 276 | 9.21 | 63/63 | 63/63 |
| 28 | `W4 (census_3yr)` | **PMC11073506** | FEBS Open Bio (2024-03) | `LIHC_TCGA_vs_TCGA_GTEx` | **60** | 541 | 8.13 | 51/60 | 51/60 |
| 29 | `W5 (census_alltime)` | **PMC9019032** | Nature Communications (2022-04) | `alphaPM (n=7) vs sorted_beta (n=5)` | **4** | 36 | 5.47 | 4/4 | 4/4 |
| 30 | `W5 (census_alltime)` | **PMC8202013** | Frontiers in Immunology (2021-05) | `OXY0_vs_HLTY (n=23 vs 27)` | **21** | 44 | 6.05 | 21/21 | 21/21 |

---

## 4. Wave 5 High-Impact Near-Misses (`REPLAYED_NEARMISS`: `5`) & Top-Venue Eligible Blocked Cohorts (`BLOCKED_DATA` Tier 1–2: `16`)

*(Strictly separated from verified live `REPLAYED_SIG_FLIP` counts; zero CAPTCHA or access-control bypasses.)*

### Near-Misses (`REPLAYED_NEARMISS`: Saved-by-Unshrunk Export / Explicit `ashr` / Non-Default Protection)
- **`PMC7286741`** (*Thyroid : official journal of the American Thyroid Association (2020-02)*): Textbook Saved-by-Unshrunk Export (REPLAYED_NEARMISS). Methods claim 'A Bayesian method (lfcshrink) implemented in DESeq2 was used', but verbatim author repo CTR-BFX/2019_AJF (Data
- **`PMC7855995`** (*Cell host & microbe (2020-10)*): saved_by_non_buggy_ashr_invariant_table_export
- **`PMC9305039`** (*Nature Communications (2022-07)*): saved_by_unshrunk_export_unused_lfcShrink_res1
- **`PMC9849269`** (*Communications Biology (2023-01)*): saved_by_unshrunk_export
- **`PMC10229128`** (*eLife (2023-05)*): saved_by_unshrunk_export

### Top-Venue Eligible `n >= 7` Cohorts Blocked by Controlled Access / Unreleased Raw Counts (`BLOCKED_DATA`)
- **`PMC10025556`** (*Cell Genomics (2023-03)*): fastq_only_no_count_matrix (ENA PRJEB59121 holds 40 paired-end FASTQ read_run entries and 0 analysis files; EGAS00001005864 is controlled-access EGA; mmc1..mmc22 contain 0 raw RNA-
- **`PMC10375692`** (*BMC Gastroenterology (2023-07)*): fastq_only_de_tables_only_no_raw_otu_counts
- **`PMC10498514`** (*Genome Medicine (2023-09)*): repository_http_403_not_bypassed
- **`PMC10499267`** (*PLOS Biology (2023-08)*): fastq_only_no_count_matrix
- **`PMC10499828`** (*Nature Communications (2023-09)*): tpm_only_no_raw_integer_counts
- **`PMC10529858`** (*Current biology : CB (2023-07)*): fastq_only_no_count_matrix
- **`PMC6298230`** (*Cancer cell (2018-11)*): controlled_access_dbGaP_no_open_SE_counts
- **`PMC6942518`** (*Cell reports (2019-12)*): vsd_normalized_only_no_raw_integer_counts
- **`PMC7893180`** (*Nature Communications (2021-02)*): controlled_access_ega_and_dead_ebi_url
- **`PMC8172160`** (*Gut Microbes (2021-06)*): fastq_only_no_count_matrix
- **`PMC8487897`** (*Cancer discovery (2021-05)*): zenodo_repo_contains_only_10x_scrna_no_bulk_rnaseq_or_atac_counts_deposited
- **`PMC8553014`** (*Nature aging (2021-07)*): bam_and_fpkm_only_no_human_raw_count_matrix
- **`PMC8791462`** (*Science Advances (2022-01)*): controlled_access_tcga_bams_no_open_hervquant_counts
- **`PMC9519050`** (*Science Advances (2022-09)*): norm_only_vsd_no_raw_rnaseq_counts
- **`PMC9547805`** (*Acta Neuropathologica (2022-09)*): sct_normalized_only_raw_counts_fastq_only
- **`PMC9829245`** (*Nature immunology (2021-09)*): bigwig_and_narrowpeak_only_no_atac_count_matrix
