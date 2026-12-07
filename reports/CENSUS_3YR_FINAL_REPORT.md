# Exhaustive 3-Year PMC DESeq2 `lfcShrink` (`apeglm` / `normal`) Split-Brain Census — Final Report

**Compiled (UTC):** `2026-12-02T16:14:44Z`  
**PMC Query:** `("DESeq2"[All Fields] AND ("lfcShrink"[All Fields] OR "apeglm"[All Fields])) AND ("2023/12/01"[PDAT] : "2026/12/31"[PDAT])` (`1,342` total 3-year PMC articles: `593` already audited in prior waves + `749` newly audited in `census_3yr` → **100% full 3-year coverage**).  
**R Verification Environment:** `DESeq2 1.46.0` / `apeglm 1.28.0` / `limma 3.62.1`  
**Sign Convention:** **`❌`** = buggy default `lfcShrink(dds, ..., type = "apeglm" | "normal")` (unreplaced raw counts vs Cook's-replaced dispersions/size factors); **`✅`** = replacement-consistent `counts(dds_rep) <- counts(dds, replaced = TRUE); lfcShrink(dds_rep, ...)` evaluated against DESeq2-free `limma-voom` and `Wilcoxon AUC` on `counts(dds, normalized = TRUE)`.

---

## 1. Executive Accounting (`census_3yr`: 749 / 749 Unique PMCIDs Verified, 0 Duplicates, 0 Missing)

All **749** untouched 3-year PMC articles were partitioned cleanly across **10 triage shards** (`649` full-text XMLs), **non-survivor audit** (`100` papers: `78` `ashr`-only + `22` `<front>`-only no-body XMLs), and **25 independently verified replay/audit batches** (`122` papers: all `121` `GOLD`/`SILVER` triage candidates + `1` rescued *Nature* 2025 paper `PMC12589138` overridden from `triage_results_09.json` `REJECTED` → `REPLAYED_SHIFT_ONLY`).

| `census_3yr` Partition / Outcome | Count | Notes |
|---|---:|---|
| **Deep-Audited / Replayed (25 verified batches)** | **122** | `121` triage candidates + `1` rescued (`PMC12589138`) |
| — `REPLAYED_SIG_FLIP` | **24** | Active `apeglm`/`normal` (`n >= 7`) live replay with `padj < 0.05` sign flips (`❌ → ✅`) |
| — `REPLAYED_SHIFT_ONLY` | **17** | Active `apeglm`/`normal` (`n >= 7`) live replay with Cook's replacements & LFC shifts, `0` `padj < 0.05` sign flips |
| — `REPLAYED_ZERO_REPLACED` | **3** | Active `apeglm`/`normal` (`n >= 7`) live replay with `0` modified counts (genuine clean null) |
| — `REPLAYED_NEARMISS` | **5** | Saved-by-Unshrunk Export (Methods state `apeglm`, published tables/figures export unshrunk `results(dds)` MLEs) |
| — `IMMUNE_CONFIRMED` | **45** | Verified `max cell n < 7`, `ashr`-only, `minReplicatesForReplace = Inf`, paired `n = 1`, continuous covariates, or stepwise `nbinomWaldTest()` |
| — `BLOCKED_DATA` | **21** | Controlled-access/private portals, FASTQ-only, or float-only matrices (zero CAPTCHA/access bypasses) |
| — `DUPLICATE_PREPRINT` | **7** | Preprint of a peer-reviewed article already accounted for in the census (excluded from hit-rate denominators) |
| **Triage-Rejected (10 shards, excluding 1 rescued)** | **527** | `446` immune/ineligible (`388` `n<7`, `26` continuous cov, `12` paired, `12` no `lfcShrink`, `6` review/tool, `2` `ashr`) + `81` blocked (`50` no open data, `18` FASTQ-only, `13` controlled-access) |
| **Non-Survivor Audit (`non_survivor_audit_3yr.json`)** | **100** | `78` confirmed `ashr`-only (`12` crossing `n >= 7` protected by `ashr`) + `22` `<front>`-only `NO_BODY_XML` |
| **Total `census_3yr` Verified** | **749** | `0` duplicates, `0` missing, `0` cross-wave overlap with `census_447` or `followup_34` |

### `census_3yr` Hit Rates & Ground-Truth Comparator Consensus
- **Active `apeglm`/`normal` (`n >= 7`) live replays:** **`44`** (`24` `REPLAYED_SIG_FLIP` + `17` `REPLAYED_SHIFT_ONLY` + `3` `REPLAYED_ZERO_REPLACED`).
- **Altered by the Cook's-replacement bug:** **`41 / 44` (`93.18%`)**.
- **Significant (`padj < 0.05`) sign-flip incidence:** **`24 / 44` (`54.55%`)** among active live replays (`24 / 49` = `48.98%` including `5` Saved-by-Unshrunk-Export near-misses).
- **Pooled comparator consensus across all `24` `census_3yr` `REPLAYED_SIG_FLIP` papers (1 flagship contrast per paper; `1,730` `padj < 0.05` flips, `6,647` `sig |Δ| >= 1`, `max|Δ| = 12.022`):**
  - **`limma-voom` agrees with fixed `✅`:** **`1,645 / 1,730` (`95.09%`)** — `24/24` papers majority-`✅`, `15/24` papers 100%-`✅`.
  - **`Wilcoxon AUC` agrees with fixed `✅`:** **`1,660 / 1,730` (`95.95%`)** — `24/24` papers majority-`✅`, `14/24` papers 100%-`✅`.
- **All primary contrasts pooled (`41` contrasts, `2,242` flips):** **`limma-voom` `2,108/2,242` (`94.02%`) `✅`**, **`Wilcoxon AUC` `2,138/2,242` (`95.36%`) `✅`**.

---

## 2. Grand 4-Wave Publication Rollup (Original Drop + Follow-Up 34 + `census_447` + `census_3yr`)

| Wave | Screened Scope | Active `apeglm`/`normal` Live Replays | `REPLAYED_SIG_FLIP` | `REPLAYED_SHIFT_ONLY` | `REPLAYED_ZERO_REPLACED` | `REPLAYED_NEARMISS` | Primary `padj<0.05` Flips | `limma-voom` `✅` | `Wilcoxon AUC` `✅` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Wave 1: Original Drop** | Purposive 2021–2026 (`12` live) | 12 | 11 | 1 | 0 | 2 | 394 *(Table 2a)* | 356/394 (90.4%) | 380/394 (96.4%) |
| **Wave 2: Follow-Up 34** | Remaining original sweep (`34` audited) | 14 | 11 | 2 | 1 | 1 | 922 *(79 bio)* | 849/922 (92.1%) | 856/922 (92.8%) |
| **Wave 3: `census_447`** | Unscreened 2025–2026 (`417` papers) | 34 | 24 | 9 | 1 | 2 | 1,262 | 1,182/1,262 (93.66%) | 1,212/1,262 (96.04%) |
| **Wave 4: `census_3yr`** | Untouched 3-yr PMC (`749` papers) | 44 | 24 | 17 | 3 | 5 | 1,730 | 1,645/1,730 (95.09%) | 1,660/1,730 (95.95%) |
| **Exhaustive Unbiased Census (`W3 + W4`)** | **`1,166` consecutive PMC papers** | **78** | **48 (61.54%)** | **26** | **4** | **7** | **2,992** | **2,827/2,992 (94.49%)** | **2,872/2,992 (95.99%)** |
| **GRAND TOTAL (All 4 Waves)** | **`1,434` unique PMC papers (`100%` of 3-yr `1,342` query)** | **104** | **70 (67.31%)** | **29** | **5** | **10** | **4,308** | **4,032/4,308 (93.59%)** | **4,108/4,308 (95.36%)** |

**Headline 4-Wave Totals:** Across **`104`** live-replayed active `apeglm`/`normal` (`n >= 7`) studies, **`99 / 104` (`95.19%`)** were altered by Cook's-replacement split-brain (`70` with `padj < 0.05` sign reversals [`67.31%`], `29` shift/cutoff-only, `5` genuine clean nulls), plus `10` Saved-by-Unshrunk-Export near-misses. Across **`4,308`** pooled primary `padj < 0.05` sign flips (1 flagship contrast per paper), **`limma-voom`** agreed with replacement-consistent **`✅`** on **`4,032/4,308` (`93.59%`)** and **`Wilcoxon AUC`** agreed with **`✅`** on **`4,108/4,308` (`95.36%`)**; pooling all primary contrasts across the 4 waves (**`5,805`** flips), **`limma-voom`** agreed with **`✅`** on **`5,436/5,805` (`93.64%`)** and **`Wilcoxon AUC`** on **`5,540/5,805` (`95.43%`)**.

---

## 3. All `24` Verified `census_3yr` `REPLAYED_SIG_FLIP` Papers

| # | PMCID | Batch | Journal (Date) | Shrinkage | Primary Contrast | Tested | Replaced | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` |
|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | **PMC10721793** | `3yr_census_wave4_shard02b` | Nature Communications (2023-12) | `unspecified_lfcshrink_in_DESeq2_v1.30.1 (defaults to apeglm for coef / normal for contrast; BOTH tested and produce 564-621 padj<0.05 sign flips)` | `primary_raw2sd_apeglm` | 26,378 | 3,040 | **610** | 1,040 | 7.085 | 609/610 | 608/610 |
| 2 | **PMC13419425** | `3yr_census_wave4_shard02b` | bioRxiv (2026-07) | `apeglm (verified verbatim in Zenodo 21431874 Rscript.R L94-111 & L133-150)` | `Mg_vs_Mono_64v22` | 50,623 | 22,944 | **477** | 3,089 | 12.022 | 428/477 | 446/477 |
| 3 | **PMC10814462** | `replay_3yr_05a` | Cancers (2024-01) | `apeglm` | `primary_table1_quantile_45.15pct` | 41,644 | 5,046 | **161** | 345 | 6.415 | 154/161 | 155/161 |
| 4 | **PMC10982989** | `replay_3yr_05a` | Cell Reports Medicine (2024-02) | `apeglm` | `TCGA_LUAD_High_PI_vs_Low_PI` | 19,497 | 2,444 | **88** | 381 | 5.777 | 82/88 | 81/88 |
| 5 | **PMC11801271** | `replay_3yr_05a` | Briefings in Bioinformatics (2025-02) | `apeglm` | `Lung_vs_Adipose_Subcut` | 42,408 | 1,036 | **86** | 214 | 10.879 | 86/86 | 86/86 |
| 6 | **PMC11511894** | `replay_3yr_04a` | Scientific Reports (2024-10) | `apeglm (DESeq2 default lfcShrink)` | `LUNG (39 RAS_mut vs 66 WT; 6 RAS-engaged tumo...` | 41,343 | 7,682 | **80** | 583 | 8.951 | 78/80 | 77/80 |
| 7 | **PMC13713623** | `replay_3yr_06a` | Frontiers in Cell and Developmental Biology (2026-10) | `apeglm` | `TCGA-THCA primary tumors: N1 vs N0 (single-fa...` | 51,568 | 2,828 | **75** | 152 | 6.981 | 69/75 | 68/75 |
| 8 | **PMC11073506** | `replay_3yr_05a` | FEBS Open Bio (2024-03) | `apeglm` | `LIHC_TCGA_vs_TCGA_GTEx` | 38,895 | 4,216 | **60** | 541 | 8.134 | 51/60 | 51/60 |
| 9 | **PMC11578155** | `replay_3yr_10a` | Investigative Ophthalmology & Visual Science (2024-11) | `apeglm` | `primary` | 12,425 | 2,178 | **22** | 2 | 2.575 | 18/22 | 19/22 |
| 10 | **PMC13818940** | `replay_3yr_08a` | iScience (2026-11) | `apeglm` | `primary` | 16,376 | 806 | **21** | 28 | 3.822 | 20/21 | 20/21 |
| 11 | **PMC13378363** | `replay_3yr_03a` | iScience (2026-07) | `apeglm` | `k15_High_vs_Low_TRB_Gini_15v15` | 23,159 | 1,451 | **10** | 26 | 5.740 | 10/10 | 9/10 |
| 12 | **PMC12312178** | `replay_3yr_04a` | bioRxiv (2025-07) | `apeglm` | `Sun_et_al_GSE167573 (63 tRCC vs 14 Normal)` | 20,989 | 504 | **9** | 50 | 3.792 | 9/9 | 9/9 |
| 13 | **PMC13140379** | `replay_3yr_04a` | Journal of Diabetes Research (2026-03) | `apeglm` | `maternal_all_no_cordB (27 GDM vs 35 Normal)` | 21,932 | 1,934 | **9** | 29 | 4.167 | 9/9 | 9/9 |
| 14 | **PMC13792374** | `replay_3yr_01a` | Neural Regeneration Research (2026-06) | `apeglm (confirmed by published HOMER3 LFC match; normal sensitivity also REPLAYED_SIG_FLIP)` | `all150_nofilter (~ condition, 70 PD vs 80 CTR...` | 24,827 | 203 | **4** | 5 | 3.446 | 4/4 | 4/4 |
| 15 | **PMC11515559** | `replay_3yr_07` | Cancer & Metabolism (2024-10) | `apeglm` | `cluster_1_vs_0_2_3_4 (Top19_R06025_n19_vs_135...` | 27,681 | 2,404 | **3** | 94 | 5.623 | 3/3 | 3/3 |
| 16 | **PMC12970191** | `replay_3yr_10a` | Advanced Science (2026-02) | `apeglm` | `primary` | 26,573 | 191 | **3** | 34 | 8.980 | 3/3 | 3/3 |
| 17 | **PMC10772820** | `replay_3yr_09a` | Molecular Metabolism (2023-12) | `normal` | `CHOW_Vehicle_vs_NASH_Vehicle` | 18,796 | 42 | **2** | 2 | 2.779 | 2/2 | 2/2 |
| 18 | **PMC11127974** | `replay_3yr_01a` | Communications Biology (2024-05) | `apeglm` | `Group4_vs_Control (6 vs 9, published in Suppl...` | 26,389 | 100 | **2** | 2 | 3.949 | 2/2 | 2/2 |
| 19 | **PMC11987708** | `replay_3yr_03a` | The Journal of Experimental Medicine (2025-04) | `normal` | `second_diag_vs_base_n9_unpaired` | 150,243 | 266 | **2** | 1 | 1.128 | 2/2 | 2/2 |
| 20 | **PMC13801073** | `replay_3yr_04a` | Cells (2026-11) | `apeglm` | `deposited_expanded_n25 (13 PCa vs 12 BPH)` | 187 | 26 | **2** | 9 | 2.270 | 2/2 | 2/2 |
| 21 | **PMC10894962** | `replay_3yr_06a` | Frontiers in Immunology (2024-02) | `apeglm` | `primary_covid_vs_icuvent` | 60,164 | 653 | **1** | 7 | 4.094 | 1/1 | 1/1 |
| 22 | **PMC11607634** | `replay_3yr_02a` | The FASEB Journal (2024-08) | `apeglm` | `Astrocyte` | 21,300 | 157 | **1** | 2 | 2.396 | 1/1 | 1/1 |
| 23 | **PMC12667071** | `replay_3yr_09a` | European Journal of Medical Research (2025-12) | `apeglm` | `3grp_S_vs_PS` | 15,948 | 434 | **1** | 11 | 4.123 | 1/1 | 1/1 |
| 24 | **PMC13061046** | `replay_3yr_05b` | bioRxiv (2026-03) | `apeglm` | `GSE324265_Blood_unpaired_D7_vs_D0` | 16,617 | 89 | **1** | 0 | 0.325 | 1/1 | 1/1 |

---

## 4. Other Live-Replayed `census_3yr` Papers (`REPLAYED_SHIFT_ONLY`, `REPLAYED_ZERO_REPLACED`, `REPLAYED_NEARMISS`)

| PMCID | Batch | Classification | Journal (Date) | Shrinkage | Design / Notes |
|---|---|---|---|---|---|
| **PMC11058813** | `replay_3yr_10b` | `REPLAYED_NEARMISS` | Nature Communications (2024-04) | `apeglm (stated in Methods L64; unshrunk results(dds) actually exported in all 22 Source Data DESeq2 sheets)` | ~ eco (ref = Cropland; mat[rowSums(mat) > 0, ] + 1L pseudocount; Forest 303v303, Grassland 2... |
| **PMC11128059** | `replay_3yr_06b` | `REPLAYED_NEARMISS` | Human Reproduction Open (2024-05) | `apeglm` | Model 1 (primary fresh vs cultured Rmd): ~ cultures (26 QC-passing samples after removing ou... |
| **PMC11603064** | `replay_3yr_02a` | `REPLAYED_NEARMISS` | Nature Communications (2024-11) | `unshrunk_exported_despite_apeglm_prose` | ~ genotype (per-cluster pseudobulk across 36 P1 clusters; WT n=8 vs Het n=4) |
| **PMC13356667** | `replay_3yr_08a` | `REPLAYED_NEARMISS` | Cellular and Molecular Gastroenterology and Hepatology (2026-05) | `lfcShrink_unspecified (tested counterfactual apeglm and normal; published mmc1.xlsx exported unshrunk results())` | Full 6-group interaction design ~ genotype + timepoint + genotype:timepoint (equivalently ~ ... |
| **PMC13643886** | `replay_3yr_09a` | `REPLAYED_NEARMISS` | Molecular Oncology (2026-10) | `apeglm (cited in Methods R stack for Figs S14-S22, but unshrunk results() exported in all published DESeq2 tables & volcano plots)` | ~ group (pairwise DESeq2 contrasts on 1,349 miRNAs from Table S10-S13/S34 & 228-miRNA pooled... |
| **PMC10709367** | `replay_3yr_08a` | `REPLAYED_SHIFT_ONLY` | Nature Communications (2023-12) | `apeglm` | Per-study single-factor categorical design ~ condition (relevel ref = 'HC', keep <- rowSums(... |
| **PMC10805669** | `replay_3yr_05a` | `REPLAYED_SHIFT_ONLY` | Molecular Metabolism (2023-12) | `apeglm` | ~ group |
| **PMC10990924** | `replay_3yr_06a` | `REPLAYED_SHIFT_ONLY` | Nature (2024-03) | `apeglm` | ~ group (standard DESeq2 + lfcShrink(type='apeglm') on GSE254205 human AD frontal cortex snR... |
| **PMC11157763** | `replay_3yr_08b` | `REPLAYED_SHIFT_ONLY` | Cell Communication and Signaling : CCS (2024-06) | `normal` | ~ group_id (Sadick GSE167490: 10 AD vs 7 CTRL); ~ sex + group_id (Lau GSE157827: (AD,M)=8; M... |
| **PMC11234256** | `replay_3yr_03d` | `REPLAYED_SHIFT_ONLY` | Life Science Alliance (2024-07) | `normal` | Per-timepoint ~ genotype_short (Early day 34: WT=12, Het=12, Hom=12; Late day 44: WT=15, Het... |
| **PMC11333293** | `replay_3yr_05c` | `REPLAYED_SHIFT_ONLY` | Nature Aging (2024-06) | `apeglm` | NIA kidney aging cohort (GSE255864, 20 WT mice = 10 young [4mo: 5M+5F] vs 10 old [25mo: 5M+5... |
| **PMC11567159** | `replay_3yr_01b` | `REPLAYED_SHIFT_ONLY` | NAR Cancer (2024-11) | `apeglm` | Model 1 (Pooled 5 cancers: CHOL, KIRC, LIHC, MESO, UVM): ~ subtype + purity + alteration_typ... |
| **PMC11969226** | `replay_3yr_06a` | `REPLAYED_SHIFT_ONLY` | Nature (2024-02) | `apeglm` | ~ group (Extended Data Fig 2b-d: Autochthonous AKPVT colon tumors [n=7] vs Normal colonic cr... |
| **PMC12054182** | `replay_3yr_09b` | `REPLAYED_SHIFT_ONLY` | Microbiology Spectrum (2025-03) | `normal` | Tara Oceans in situ metatranscriptomes (N = 112): ~ nitrate_quantity (69 low-nitrate [<2 uM]... |
| **PMC12352121** | `replay_3yr_02a` | `REPLAYED_SHIFT_ONLY` | American journal of physiology. Endocrinology and metabolism (2025-07) | `apeglm` | ~ age (Old n=8 vs Young n=7 at Pre baseline; sensitivity ~ group4 across 30 samples and Post... |
| **PMC12589138** | `replay_3yr_rescued_nature2025` | `REPLAYED_SHIFT_ONLY` | Nature (2025-03) | `apeglm` | Per-cluster (age_window + cell_type, n_samples >= 4) sample-pseudobulk DESeqDataSetFromMatri... |
| **PMC12632850** | `replay_3yr_08b` | `REPLAYED_SHIFT_ONLY` | bioRxiv (2025-10) | `apeglm` | ~ activity_condition |
| **PMC13302798** | `replay_3yr_02a` | `REPLAYED_SHIFT_ONLY` | Neuro-Oncology Advances (2026-06) | `apeglm` | ~ genotype (CYP27B1 SNP vs WT) |
| **PMC13441911** | `replay_3yr_04a` | `REPLAYED_SHIFT_ONLY` | Nature (2026-06) | `apeglm` | ~ sex + genotype (DESeq2_per_cluster_muts, fitType='local') |
| **PMC13506623** | `replay_3yr_03a` | `REPLAYED_SHIFT_ONLY` | Molecular Neurobiology (2026-08) | `apeglm+normal+ashr (MA plots); two-sided Wald results() for REM meta-analysis` | GSE150812: ~ housing (10 EE vs 10 SE Control); GSE111270: ~ age_grp + housing (2x2: 15 SE 24... |
| **PMC13672103** | `3yr_census_wave4_shard02b` | `REPLAYED_SHIFT_ONLY` | Nature Structural & Molecular Biology (2026-10) | `apeglm (verified verbatim in GitHub dcpb0/Chromosome-domains/scripts/r_deseq.r L85-87 & L109)` | ~ cell_range (C. elegans GSE83523 blastomeres aggregated into 80 embryo pseudobulks across 7... |
| **PMC13674598** | `3yr_census_wave4_shard02b` | `REPLAYED_SHIFT_ONLY` | bioRxiv (2025-11) | `apeglm (DESeq2 v1.46.0 + apeglm v1.28.0 verified verbatim in GitHub KrienenLab/MSCA RunDESeq2apeglm_bulked_h5ad.R)` | ~ contrast_group (Fig S5H microglia cluster metacells: BST-localized n=4 [cluster_854,855,85... |
| **PMC12018505** | `replay_3yr_09b` | `REPLAYED_ZERO_REPLACED` | Microbial Ecology (2025-04) | `apeglm` | Full 20-cell all-factor model ~ Group (4 tissues [Gut, Regurgitate, Haemolymph, Saliva] x 5 ... |
| **PMC12637668** | `replay_3yr_03c` | `REPLAYED_ZERO_REPLACED` | bioRxiv (2025-11) | `apeglm` | Public mouse hippocampal microglia bulk RNA-seq GSE208386 (3-month PBS n=8 [4F+4M] vs 16-mon... |
| **PMC13803927** | `replay_3yr_09a` | `REPLAYED_ZERO_REPLACED` | International Journal of Molecular Sciences (2026-11) | `apeglm` | Model A (~ Group: Control_F1, iAs_F1, Control_F2, iAs_F2) & Model B (~ Generation + Treatmen... |

---

## 5. Saved Master Artifacts
- `census_3yr` 749-paper master ledger: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_3yr/census_3yr_master_ledger.json`
- 4-wave grand census rollup: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_3yr/GRAND_CENSUS_ROLLUP.json`
- `census_447` 417-paper master ledger: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_447/census_417_master_ledger.json`
- Compiler script: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_3yr/compile_census_3yr.py`
