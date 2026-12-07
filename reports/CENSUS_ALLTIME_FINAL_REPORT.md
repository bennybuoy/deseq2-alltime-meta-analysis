# Exhaustive All-Time OA PMC DESeq2 `lfcShrink` (`apeglm` / `normal`) Split-Brain Census (`2017–2026`) — Final Report

**Compiled (UTC):** `2026-12-03T09:19:39Z`  
**All-Time PMC Query:** `("DESeq2"[All Fields] AND ("lfcShrink"[All Fields] OR "apeglm"[All Fields]))` (`2,156` frozen PMC all-fields query articles: `1,345` already audited in Waves 1–4 + `811` newly audited in Wave 5 `census_alltime` → **100.0% coverage of the frozen PMC query**, `2,246` total unique PMCIDs screened across all 5 waves).  
**R Verification Environment:** `DESeq2 1.46.0` / `apeglm 1.28.0` / `limma 3.62.1` (100% remote compute on `smith@atrium` & `atrium-agents`)  
**Sign Convention:** **`❌`** = buggy default `lfcShrink(dds, ..., type = "apeglm" | "normal")` (unreplaced raw counts vs Cook's-replaced dispersions/size factors); **`✅`** = replacement-consistent `counts(dds_rep) <- counts(dds, replaced = TRUE); lfcShrink(dds_rep, ...)` evaluated against DESeq2-free `limma-voom` and `Wilcoxon AUC` on `counts(dds, normalized = TRUE)`.

---

## 1. Executive Accounting (Wave 5 `census_alltime`: 811 / 811 Unique PMCIDs Verified, 0 Duplicates, 0 Missing)

All **811** untouched all-time OA PMC articles (`2018–2023` + 4 newly indexed `2024–2026` papers) were partitioned cleanly across **10 triage shards** (`741` full-text XMLs), **non-survivor audit** (`70` papers: `26` `ashr`-only + `44` `<front>`-only no-body XMLs), and **22 independently verified replay/audit batches** (`A01`–`A22`: `187` deep-audited/replayed papers).

| `census_alltime` Partition / Outcome | Count | Notes |
|---|---:|---|
| **Deep-Audited / Replayed (22 verified batches `A01`–`A22`)** | **187** | All `187` triage candidates (`76 GOLD + 111 SILVER`) + any rescued overrides |
| — `REPLAYED_SIG_FLIP` | **47** | Active `apeglm`/`normal` (`n >= 7` or `minReplicatesForReplace`) live replay with `padj < 0.05` sign flips (`❌ → ✅`) |
| — `REPLAYED_SHIFT_ONLY` | **25** | Active `apeglm`/`normal` live replay with Cook's replacements & LFC shifts, `0` `padj < 0.05` sign flips |
| — `REPLAYED_ZERO_REPLACED` | **0** | Active `apeglm`/`normal` live replay with `0` modified counts (genuine clean null) |
| — `REPLAYED_NEARMISS` | **5** | Near-misses protected from published flip (Saved-by-Unshrunk Export, explicit `ashr`, or non-default protection) |
| — `IMMUNE_CONFIRMED` | **60** | Verified `max cell n < 7`, `ashr`-only, `minReplicatesForReplace = Inf`, paired `n = 1`, continuous covariates, or manual patch (`PMC10560290`) |
| — `BLOCKED_DATA` | **45** | Controlled-access/private portals, FASTQ-only, or float-only matrices (zero CAPTCHA/access bypasses) |
| — `DUPLICATE_PREPRINT` | **5** | Preprint of a peer-reviewed article already accounted for in the census (excluded from hit-rate denominators) |
| **Triage-Rejected (10 shards)** | **554** | `511` immune/ineligible (`463` `n<7`, `15` review/tool, `14` paired, `11` continuous cov, `5` `ashr`, `3` no `lfcShrink`) + `43` blocked (`18` no open data, `14` controlled-access, `11` FASTQ-only) |
| **Non-Survivor Audit (`non_survivor_audit_alltime.json`)** | **70** | `26` confirmed `ashr`-only (`6` crossing `n >= 7` protected by `ashr`) + `44` `<front>`-only `NO_BODY_XML` |
| **Total `census_alltime` Verified** | **811** | `0` duplicates, `0` missing, `0` active-ledger cross-wave overlap (33 W2 papers were promoted from W1 screening shards) |

### Wave 5 (`census_alltime`) Hit Rates & Ground-Truth Comparator Consensus
- **Active `apeglm`/`normal` live replays:** **`72`** (`47` `REPLAYED_SIG_FLIP` + `25` `REPLAYED_SHIFT_ONLY` + `0` `REPLAYED_ZERO_REPLACED`).
- **Altered by the Cook's-replacement bug:** **`72 / 72` (`100.00%`)**.
- **Significant (`padj < 0.05`) sign-flip incidence:** **`47 / 72` (`65.28%`)** among active live replays (`47 / 77` = `61.04%` including `5` near-misses protected by unshrunk export or explicit `ashr`).
- **Pooled comparator consensus across all `47` `census_alltime` `REPLAYED_SIG_FLIP` papers (1 flagship contrast per paper; `2,152` `padj < 0.05` flips, `6,335` `sig |Δ| >= 1`, `max|Δ| = 13.535`):**
  - **`limma-voom` agrees with fixed `✅`:** **`2,072 / 2,152` (`96.28%`)** — `41/47` papers majority-`✅`, `26/47` papers 100%-`✅`.
  - **`Wilcoxon AUC` agrees with fixed `✅`:** **`2,102 / 2,152` (`97.68%`)** — `44/47` papers majority-`✅`, `31/47` papers 100%-`✅`.
- **All primary contrasts pooled (`84` contrasts, `2,760` flips):** **`limma-voom` `2,642/2,760` (`95.72%`) `✅`**, **`Wilcoxon AUC` `2,699/2,760` (`97.79%`) `✅`**.

---

## 2. Grand 5-Wave ALL-TIME Publication Rollup (`2,156 / 2,156` OA PMC = 100% Coverage)

| Wave | Screened Scope | Active `apeglm`/`normal` Live Replays | `REPLAYED_SIG_FLIP` | `REPLAYED_SHIFT_ONLY` | `REPLAYED_ZERO_REPLACED` | `REPLAYED_NEARMISS` | Primary `padj<0.05` Flips | `limma-voom` `✅` | `Wilcoxon AUC` `✅` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Wave 1: Original Drop** | Purposive 2021–2026 (`12` live) | 12 | 11 | 1 | 0 | 2 | 394 *(Table 2a)* | 356/394 (90.4%) | 380/394 (96.4%) |
| **Wave 2: Follow-Up 34** | Remaining original sweep (`34` audited) | 14 | 11 | 2 | 1 | 1 | 922 *(79 bio)* | 849/922 (92.1%) | 856/922 (92.8%) |
| **Wave 3: `census_447`** | Unscreened 2025–2026 (`417` papers) | 34 | 24 | 9 | 1 | 2 | 1,262 | 1,182/1,262 (93.66%) | 1,212/1,262 (96.04%) |
| **Wave 4: `census_3yr`** | Untouched 3-yr PMC (`749` papers) | 44 | 24 | 17 | 3 | 5 | 1,730 | 1,645/1,730 (95.09%) | 1,660/1,730 (95.95%) |
| **Wave 5: `census_alltime`** | Untouched all-time PMC (`811` papers) | 72 | 47 | 25 | 0 | 5 | 2,152 | 2,072/2,152 (96.28%) | 2,102/2,152 (97.68%) |
| **Exhaustive Unbiased Census (`W3 + W4 + W5`)** | **`1,977` consecutive OA PMC papers** | **150** | **95 (63.33%)** | **51** | **4** | **12** | **5,144** | **4,899/5,144 (95.24%)** | **4,974/5,144 (96.70%)** |
| **GRAND TOTAL (All 5 Waves)** | **`2,246` unique PMC papers (`100%` of all-time `2,156` query)** | **176** | **117 (66.48%)** | **54** | **5** | **15** | **6,460** | **6,104/6,460 (94.49%)** | **6,210/6,460 (96.13%)** |

**Headline 5-Wave ALL-TIME Totals:** Across **`176`** live-replayed active `apeglm`/`normal` studies spanning `2017–2026`, **`171 / 176` (`97.16%`)** were altered by Cook's-replacement split-brain (`117` with `padj < 0.05` sign reversals [`66.48%`], `54` shift/cutoff-only, `5` genuine clean nulls), plus `15` near-misses (Saved-by-Unshrunk exports or explicit `ashr`/non-default protection). Across **`6,460`** pooled primary `padj < 0.05` sign flips (strictly 1 primary contrast/paper across W3–W5 [`5,144` flips], plus W1 [`394` flips, incl. multi-cohort `PMC13759453` & 6-contrast `PMC11613732`] and W2 [`922` flips, incl. 9-contrast `PMC12089695` `mirrorCheck` benchmark]), **`limma-voom`** agreed with replacement-consistent **`✅`** on **`6,104/6,460` (`94.49%`)** and **`Wilcoxon AUC`** agreed with **`✅`** on **`6,210/6,460` (`96.13%`)**; pooling all primary contrasts across the 5 waves (**`8,565`** flips), **`limma-voom`** agreed with **`✅`** on **`8,078/8,565` (`94.31%`)** and **`Wilcoxon AUC`** on **`8,239/8,565` (`96.19%`)**.

---

## 3. All `47` Verified Wave 5 (`census_alltime`) `REPLAYED_SIG_FLIP` Papers

| # | PMCID | Batch | Journal (Date) | Shrinkage | Primary Contrast | Tested | Replaced | `padj<0.05` Flips (`❌→✅`) | `sig |Δ|>=1` | `max|Δ|_sig` | `voom` `✅` | `AUC` `✅` |
|---:|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | **PMC9719521** | `replay_alltime_A01` | Nature Communications (2022-12) | `apeglm` | `status_ER_pos_vs_ER_neg (44 ER_pos vs 15 ER_n...` | 211,938 | 16,554 | **811** | 1,513 | 3.334 | 806/811 | 806/811 |
| 2 | **PMC9123517** | `A07` | Investigative Ophthalmology & Visual Science (2022-05) | `normal` | `PVR_vs_ILM (PVR n=10 vs macular-hole ILM n=7;...` | 30,302 | 3,055 | **343** | 470 | 8.023 | 325/343 | 343/343 |
| 3 | **PMC9980163** | `replay_alltime_A02` | Nature (2023-01) | `apeglm` | `primary_EAE_vs_healthy_Aqp4pos` | 30,146 | 18,213 | **179** | 508 | 13.535 | 167/179 | 173/179 |
| 4 | **PMC10436499** | `A09` | Journal of Translational Medicine (2023-08) | `apeglm` | `EAC_CLDN6_low_vs_Benign (TCGA-ESCA EAC CLDN6-...` | 18,728 | 2,278 | **152** | 415 | 10.110 | 146/152 | 140/152 |
| 5 | **PMC8996906** | `A17` | Cancers (2022-03) | `apeglm` | `tcga_brca_basal_vs_matched_normal` | 39,182 | 7,707 | **108** | 621 | 11.546 | 97/108 | 102/108 |
| 6 | **PMC8595642** | `A05` | Cell Reports (2021-11) | `apeglm` | `groups_Low_NE_vs_High_NE` | 19,390 | 1,858 | **100** | 580 | 7.103 | 92/100 | 93/100 |
| 7 | **PMC7612252** | `A10` | Leukemia (2020-06) | `apeglm` | `primary_surv_top10pct_13v13 (LIMK1_high_vs_lo...` | 23,465 | 1,453 | **73** | 394 | 10.396 | 72/73 | 72/73 |
| 8 | **PMC8829779** | `A08` | iScience (2022-01) | `normal` | `group_AT1_like_vs_AEC_lines` | 43,633 | 18,139 | **64** | 116 | 7.427 | 64/64 | 64/64 |
| 9 | **PMC9922463** | `A19` | Cancer Cell International (2023-02) | `apeglm` | `GH_vs_NFPA` | 22,668 | 1,601 | **53** | 254 | 9.107 | 53/53 | 52/53 |
| 10 | **PMC9729884** | `replay_alltime_A18` | Cell Reports Medicine (2022-11) | `normal (DESeq2 v1.16.1 lfcShrink — sole shrinkage method available in v1.16.1 prior to apeglm in v1.20)` | `ProxProlif_vs_Rest (30 ProxProlif vs 57 Rest;...` | 24,972 | 864 | **36** | 76 | 5.286 | 35/36 | 35/36 |
| 11 | **PMC9902330** | `replay_alltime_A18` | Stem Cell Reviews and Reports (2022-08) | `apeglm` | `celltype_iPSdMiG_vs_Primary_Microglia (9 iPSd...` | 38,821 | 4,802 | **36** | 379 | 7.513 | 36/36 | 36/36 |
| 12 | **PMC7650662** | `A07` | Cancers (2020-09) | `normal (unspecified in paper; DESeq2 default under R 3.5.2/DESeq2 1.22); apeglm sensitivity also flips` | `Poor_vs_Good (TCGA-LAML Poor n=32 vs Good n=1...` | 38,701 | 2,250 | **28** | 206 | 4.332 | 27/28 | 27/28 |
| 13 | **PMC8202013** | `A10` | Frontiers in Immunology (2021-05) | `apeglm` | `OXY0_vs_HLTY (n=23 vs 27)` | 16,669 | 209 | **21** | 44 | 6.055 | 21/21 | 21/21 |
| 14 | **PMC8834136** | `A03` | Cancers (2022-02) | `apeglm` | `sf3b1_status_SF3B1mut_vs_SF3B1wt` | 30,083 | 1,613 | **19** | 175 | 7.406 | 19/19 | 19/19 |
| 15 | **PMC10843743** | `A17` | Kidney international (2023-11) | `apeglm` | `Medulla_vs_Cortex_GTEx_v8_reassigned_9v80` | 31,863 | 735 | **14** | 46 | 3.233 | 13/14 | 14/14 |
| 16 | **PMC9496516** | `A08` | Biomedicines (2022-09) | `apeglm` | `GSE144424_hypoxia_vs_normoxia (21v21, fitType...` | 17,857 | 1,443 | **14** | 10 | 1.945 | 14/14 | 14/14 |
| 17 | **PMC10036311** | `A10` | Cytokine (2023-03) | `normal` | `title_prefix_204_vs_138 (Covid_204 vs Other_138)` | 17,730 | 7,166 | **13** | 14 | 1.367 | 13/13 | 13/13 |
| 18 | **PMC10382942** | `A09` | Patterns (2023-05) | `normal` | `SRP035988_lesional_psoriatic_vs_normal_skin (...` | 5,401 | 270 | **8** | 68 | 4.572 | 5/8 | 5/8 |
| 19 | **PMC10579337** | `A05` | Nature Communications (2023-10) | `normal` | `CA_group_high_vs_low` | 18,878 | 1,644 | **7** | 2 | 1.060 | 5/7 | 5/7 |
| 20 | **PMC7431518** | `replay_alltime_A18` | Frontiers in Oncology (2020-08) | `apeglm` | `stage_Stage2_vs_Stage1 (~ stage + gender + me...` | 41,951 | 2,353 | **7** | 22 | 5.241 | 5/7 | 7/7 |
| 21 | **PMC9599154** | `replay_alltime_A04` | Biomedicines (2022-09) | `apeglm` | `pairwise_Nonag_vs_Child_rowSums10` | 20,450 | 113 | **7** | 16 | 6.873 | 7/7 | 7/7 |
| 22 | **PMC9748020** | `A12` | Scientific Reports (2022-12) | `apeglm` | `GSE200680_Analysis1_10v10: fibrosis_Fibrotic_...` | 40,718 | 136 | **7** | 19 | 6.203 | 6/7 | 6/7 |
| 23 | **PMC8000255** | `A12` | Cells (2021-03) | `apeglm` | `GSE89408_All_RA_n139: acpa_fac_Positive_vs_Ne...` | 20,662 | 2,078 | **5** | 57 | 7.035 | 5/5 | 5/5 |
| 24 | **PMC9305067** | `replay_alltime_A04` | Frontiers in Genetics (2022-07) | `apeglm` | `apeglm_primary` | 31,100 | 461 | **5** | 9 | 3.220 | 4/5 | 4/5 |
| 25 | **PMC10201779** | `A17` | Molecular Medicine (2023-05) | `apeglm` | `Pdk2KO_vs_wildtype_p28_GSE134719` | 25,181 | 106 | **4** | 25 | 6.206 | 2/4 | 4/4 |
| 26 | **PMC10441416** | `A12` | bioRxiv (2023-08) | `apeglm` | `midbrain:group_7d_DSS_vs_Untreated` | 19,060 | 166 | **4** | 2 | 2.249 | 4/4 | 4/4 |
| 27 | **PMC9019032** | `replay_alltime_A22` | Nature Communications (2022-04) | `apeglm` | `alphaPM (n=7) vs sorted_beta (n=5)` | 21,664 | 181 | **4** | 36 | 5.474 | 4/4 | 4/4 |
| 28 | **PMC7708076** | `A11` | Nucleic Acids Research (2020-11) | `apeglm` | `NASH_vs_healthy (GSE126848, n=16 vs 14)` | 15,806 | 142 | **3** | 14 | 5.182 | 3/3 | 3/3 |
| 29 | **PMC7902765** | `replay_alltime_A15` | Frontiers in Oncology (2021-02) | `apeglm` | `HPV_pos_vs_Normal (71 HPV+ vs 44 Solid Tissue...` | 620 | 34 | **3** | 14 | 2.278 | 3/3 | 3/3 |
| 30 | **PMC10330240** | `A06` | Glia (2023-04) | `apeglm` | `Astrocyte_4h: treatment_Stroke_vs_Sham` | 16,749 | 157 | **2** | 4 | 1.666 | 2/2 | 2/2 |
| 31 | **PMC10443211** | `A06` | The Journal of Experimental Medicine (2023-08) | `apeglm` | `B6: injection_hTauP301L_vs_eGFP` | 17,963 | 18 | **2** | 3 | 2.867 | 2/2 | 2/2 |
| 32 | **PMC10510514** | `replay_alltime_A01` | ACS Materials Au (2023-07) | `apeglm` | `primary_idh1wt_vs_normal` | 40,821 | 3,075 | **2** | 127 | 6.185 | 2/2 | 2/2 |
| 33 | **PMC10694665** | `A06` | Cell Reports Medicine (2023-11) | `apeglm` | `Condition_24_OH_vs_DMSO` | 13,899 | 15 | **2** | 2 | 2.210 | 2/2 | 2/2 |
| 34 | **PMC9683900** | `A03` | The Journal of Experimental Medicine (2022-11) | `apeglm` | `condition_Active_UC_vs_Healthy` | 21,781 | 42 | **2** | 7 | 3.764 | 2/2 | 2/2 |
| 35 | **PMC9977299** | `A17` | JCI Insight (2023-01) | `apeglm` | `72h_Post1st_Severe_vs_Baseline_14v28` | 28,616 | 62 | **2** | 2 | 2.662 | 1/2 | 1/2 |
| 36 | **PMC10077471** | `A06` | JCI Insight (2023-03) | `apeglm` | `treatment_NHWD870_Everolimus_vs_Vehicle` | 35,251 | 4 | **1** | 1 | 1.075 | 1/1 | 1/1 |
| 37 | **PMC10199522** | `A19` | Biology of Sex Differences (2023-05) | `apeglm_and_normal` | `Human_E7_F_vs_M_apeglm` | 15,844 | 3,317 | **1** | 17 | 5.409 | 1/1 | 1/1 |
| 38 | **PMC10231792** | `replay_alltime_A02` | PLOS Genetics (2023-05) | `apeglm` | `primary_normalized_tmt_Exp_vs_Ctrl` | 6,524 | 49 | **1** | 1 | 1.045 | 0/1 | 1/1 |
| 39 | **PMC10298524** | `replay_alltime_A01` | International Journal of Molecular Sciences (2023-06) | `apeglm` | `status_hypo_vs_hyper (11 H3K27me3-low vs 3 H3...` | 18,075 | 3,383 | **1** | 14 | 5.724 | 1/1 | 1/1 |
| 40 | **PMC10421148** | `replay_alltime_A04` | Nutrients (2023-07) | `apeglm` | `Age_15m_vs_5m_all32 (apeglm)` | 20,426 | 219 | **1** | 12 | 6.909 | 0/1 | 1/1 |
| 41 | **PMC10502896** | `replay_alltime_A13` | Pain (2023-06) | `apeglm` | `General_3D_Ipsi_vs_Cont_batch (~ batch + Time...` | 28,447 | 5,054 | **1** | 26 | 6.114 | 0/1 | 0/1 |
| 42 | **PMC8614022** | `A20` | Malaria Journal (2021-11) | `apeglm` | `stage_Liv.post48h_vs_Asex.Mixed` | 5,213 | 29 | **1** | 3 | 3.447 | 1/1 | 1/1 |
| 43 | **PMC8834493** | `replay_alltime_A02` | Foods (2022-01) | `apeglm` | `primary_caeca_conv_vs_abf` | 907 | 16 | **1** | 4 | 3.200 | 0/1 | 1/1 |
| 44 | **PMC9038541** | `A10` | iScience (2022-04) | `apeglm` | `primary_18_HFD_vs_Chow (diet_HFD_vs_Chow, n=8...` | 16,378 | 114 | **1** | 1 | 1.098 | 1/1 | 1/1 |
| 45 | **PMC9262879** | `replay_alltime_A16` | Nature Communications (2022-07) | `apeglm` | `RNAseq4_exact_supfig5_3WT_vs_9FEC` | 22,271 | 18 | **1** | 1 | 2.170 | 1/1 | 1/1 |
| 46 | **PMC9374303** | `replay_alltime_A15` | Frontiers in Immunology (2022-07) | `normal (DESeq2 v1.22.2 default lfcShrink; apeglm sensitivity also confirmed)` | `Genus_Inflamed_normal (8 relapse vs 15 first ...` | 214 | 166 | **1** | 4 | 5.819 | 1/1 | 1/1 |
| 47 | **PMC9725098** | `replay_alltime_A01` | Frontiers in Genetics (2022-11) | `apeglm` | `Lymph_Nodes (~ Tiss_BP + Status)` | 25,136 | 44 | **1** | 1 | 1.661 | 1/1 | 0/1 |

---

## 4. Other Live-Replayed Wave 5 Papers (`REPLAYED_SHIFT_ONLY`, `REPLAYED_ZERO_REPLACED`, `REPLAYED_NEARMISS`)

| PMCID | Batch | Classification | Journal (Date) | Shrinkage | Design / Notes |
|---|---|---|---|---|---|
| **PMC10229128** | `A20` | `REPLAYED_NEARMISS` | eLife (2023-05) | `apeglm` | ~ treatment (rowSums > 1) |
| **PMC7286741** | `A05` | `REPLAYED_NEARMISS` | Thyroid : official journal of the American Thyroid Association (2020-02) | `unshrunk_exported_despite_methods_lfcshrink` | Author verbatim ~ 0 + condition (TX n=19 vs SHAM n=16 after QC drop of s_3 & s_27 and collap... |
| **PMC7855995** | `replay_alltime_A21` | `REPLAYED_NEARMISS` | Cell host & microbe (2020-10) | `apeglm (stated in STAR Methods; published Tables S5 & S6 obey ashr/Cook's-replaced invariants)` | ~ env + condition + env:condition (Table S5: 24 hpi pneumonia Mice_plusDox n=10 vs Mice_noDo... |
| **PMC9305039** | `A03` | `REPLAYED_NEARMISS` | Nature Communications (2022-07) | `normal` | ~ primary_pathology_history_myasthenia_gravis (TCGA-THYM primary tumors: 34 MG YES vs 83 MG ... |
| **PMC9849269** | `A11` | `REPLAYED_NEARMISS` | Communications Biology (2023-01) | `apeglm` | ~ group (4 separate MII oocyte models: PP 68v56, 17NF 16v16, HFHS 15v8, PNA 10v8; bulk tissu... |
| **PMC10234816** | `replay_alltime_A16` | `REPLAYED_SHIFT_ONLY` | Nature Microbiology (2023-05) | `apeglm` | ~ Group (per species in verbatim gsea/stress_FPI-DEG.Rmd: ecol ctr n=9 [>=7], cam=6, frag=3,... |
| **PMC10243058** | `A19` | `REPLAYED_SHIFT_ONLY` | Biology of Sex Differences (2023-06) | `apeglm` | ~ group (10 male vs 10 female FFPE breast, MH_vs_FH adjacent / MT_vs_FT tumour; 6 taxonomic ... |
| **PMC10244377** | `replay_alltime_A16` | `REPLAYED_SHIFT_ONLY` | Nature Communications (2023-06) | `apeglm` | ~ genotype (OE n=8 [OE1.1-4, OE2.1-4], WT n=4 [WT1.1-4], FLX [F/-] n=8 [F/-1.1-4, F/-2.1-4];... |
| **PMC10258561** | `A03` | `REPLAYED_SHIFT_ONLY` | Molecular Systems Biology (2023-04) | `apeglm` | ~ condition (Table 2 GRaNPA evaluation dataset GSE73502, Pai et al. 2016 human monocyte-deri... |
| **PMC10372881** | `A03` | `REPLAYED_SHIFT_ONLY` | Cell (2023-07) | `apeglm` | ~ group across all 23 GSE211938 samples (Ctrl_Tumor n=8, Vax_Tumor n=5, Ctrl_Spleen n=5, Vax... |
| **PMC10623012** | `A06` | `REPLAYED_SHIFT_ONLY` | Proceedings of the National Academy of Sciences of the United States of America (2023-10) | `apeglm` | Per-cohort two-group ~ genotype (P16 dLGN 10 WT vs 10 QKI; P16 VC 10 vs 10) and ~ group (8wk... |
| **PMC10676314** | `A12` | `REPLAYED_SHIFT_ONLY` | Human Genetics (2023-10) | `apeglm` | ~ condition (KAT6A ARTHS fibroblasts n=7 vs Control n=8 in GSE237022; NCBI raw sensitivity n... |
| **PMC10682470** | `replay_alltime_A13` | `REPLAYED_SHIFT_ONLY` | Scientific Reports (2023-11) | `apeglm` | Model 2 interaction design ~ diet + weeks + diet:weeks (<=50% zeros filter -> 17,128 genes x... |
| **PMC10725186** | `A20` | `REPLAYED_SHIFT_ONLY` | Nature (2023-08) | `apeglm` | ~ genotype |
| **PMC7441152** | `A03` | `REPLAYED_SHIFT_ONLY` | Scientific Reports (2020-08) | `apeglm` | ~ cell_type across all 37 GSE146028 samples (CD14 n=9, Mreg_UKR n=9, M2a n=5, Mreg n=4, PCMO... |
| **PMC7762774** | `A12` | `REPLAYED_SHIFT_ONLY` | Cell Reports Medicine (2020-11) | `normal` | ~ grp (Prognosis Day 0: ICU admission n=4 vs Recovered/no-ICU n=9; HCQ Response: Day 5 HCQ n... |
| **PMC8026135** | `replay_alltime_A21` | `REPLAYED_SHIFT_ONLY` | Science Advances (2021-04) | `apeglm` | ~ region (Thalamus astrocytes n=13 [5 dLG + 4 MGv + 4 VPM] vs Cortex S1 astrocytes n=4; ref=... |
| **PMC8055015** | `A20` | `REPLAYED_SHIFT_ONLY` | PLoS Computational Biology (2021-04) | `apeglm` | ~ is_tissue (each GTEx v7 tissue vs all other 50 tissues) |
| **PMC8184749** | `replay_alltime_A02` | `REPLAYED_SHIFT_ONLY` | Nature Communications (2021-06) | `apeglm` | 1) Sex (Supp Data 5): ~ batch + age_bin + sex (lfcShrink apeglm coef='sex_M_vs_F'); 2) Bone ... |
| **PMC8759566** | `A11` | `REPLAYED_SHIFT_ONLY` | NAR Cancer (2022-01) | `apeglm` | ~ type.tissue (DESeq(..., modelMatrixType='standard'), ref_pCRC & ref_nCR across 7 tissue ty... |
| **PMC8977517** | `A05` | `REPLAYED_SHIFT_ONLY` | Cell Reports (2022-04) | `apeglm` | ~ group (ref = Naive; 20 samples in GSE180908_counts-20210727.csv.gz: Naive n=5, 2DPI n=4, 7... |
| **PMC9151702** | `replay_alltime_A04` | `REPLAYED_SHIFT_ONLY` | The Journal of Clinical Investigation (2022-06) | `apeglm` | ~ disease_state (9 Control vs 6 GADA+ AAB organ-donor pseudobulk) |
| **PMC9241843** | `A19` | `REPLAYED_SHIFT_ONLY` | Microbiology Spectrum (2022-05) | `apeglm` | ~ treatment per (day,tissue) slice; Control vs RPS/Acid/RCS, n=8-10 pigs/cell |
| **PMC9264760** | `A07` | `REPLAYED_SHIFT_ONLY` | Cancers (2022-06) | `apeglm` | ~ subgroup (CB reference; SHH, WNT, Group3, Group4); circRNA 69 samples (CB 4 / SHH 22 / WNT... |
| **PMC9289449** | `A20` | `REPLAYED_SHIFT_ONLY` | Frontiers in Immunology (2022-07) | `apeglm` | ~ group (protein-coding genes) |
| **PMC9354612** | `replay_alltime_A01` | `REPLAYED_SHIFT_ONLY` | Frontiers in Cellular and Infection Microbiology (2022-07) | `apeglm` | ~ responder (CH before/after MDT, R n=3 vs NR n=4; authors set sfType="poscounts" AND minRep... |
| **PMC9434142** | `replay_alltime_A04` | `REPLAYED_SHIFT_ONLY` | G3: Genes|Genomes|Genetics (2022-07) | `apeglm` | ~ REGION (male floret anthesis: North n=7, South n=4 vs Gavre_FR n=5; verbatim Objective 3) |
| **PMC9604512** | `replay_alltime_A01` | `REPLAYED_SHIFT_ONLY` | Cancer Research Communications (2022-05) | `apeglm` | ~ Response (relevel ref=RD; 9 pCR vs 23 RD in N=53 design) |
| **PMC9731410** | `A17` | `REPLAYED_SHIFT_ONLY` | PLOS ONE (2022-12) | `apeglm` | ~ outcome (12 ntm_disease vs 29 not_ntm_disease in author ComBat-seq GSE205161_deseq_counts.... |
| **PMC9947310** | `A19` | `REPLAYED_SHIFT_ONLY` | iScience (2023-01) | `apeglm` | ~ group (5 groups; DEN_AdjLiver_WD n=8, DEN_Tumour_WD n=6, DEN_Liver_CD n=4, nonDEN_Liver_WD... |

---

## 5. Deep Follow-Up Benchmarks (`114` Standardized Bundles): Multi-Method Comparators, Downstream Pathway Perturbation, & Live `LIMMA-04` Side-by-Side

To test (i) whether the replacement-consistent **`✅`** direction holds across independent differential-expression frameworks beyond `limma-voom` and `Wilcoxon AUC`, (ii) whether `lfcShrink` sign reversals propagate into downstream biological pathway enrichment, and (iii) how `LIMMA-04` (post-hoc `contrasts.fit()` on weighted fits) behaves across the same published cohorts, we ran two full-scale benchmarks across `114` standardized publication-associated replay bundles (from Waves 1–4; `78` contributing `>= 1` `padj < 0.05` sign flip, `3,675` pooled flips; full details in `reports/MULTI_METHOD_COMPARATOR_REPORT.md` and `reports/PATHWAY_PERTURBATION_REPORT.md`).

### 5.1 Multi-Method Comparator Concordance (`114/114` Bundles; `edgeR 4.4.0`, `limma 3.62.1`)

| Independent Comparator | Bundles OK | Pooled Sign-Flip Agreement (`✅`) | Median Bundle Flip Agreement | BH<0.05 Flipped Calls (`✅` vs `❌`) | DESeq2 `padj < 0.05 & \|ΔLFC\| >= 1` Closer to `✅` | Median Replaced `rho` (`✅` / `❌`) |
|---|---:|---:|---:|---:|---:|---:|
| **Marginal Wilcoxon AUC** | `114/114` | **`3,501 / 3,675` (`95.27%`)** | `100.0%` (`n=78`) | — | — | — |
| **`limma-voomWithQualityWeights` (exact WLS)** | `114/114` | **`3,450 / 3,675` (`93.88%`)** | `100.0%` (`n=78`) | `2,592` vs `50` (**`52:1`**) | `10,098 / 13,021` (`77.55%`) | `0.782 / 0.610` (`n=102`) |
| **`limma-voom` (exact WLS)** | `114/114` | **`3,430 / 3,675` (`93.33%`)** | `100.0%` (`n=78`) | `2,332` vs `33` (**`71:1`**) | `9,681 / 13,021` (`74.35%`) | `0.802 / 0.672` (`n=102`) |
| **`edgeR` QL (`robust = FALSE` & `robust = TRUE`)** | `113/114`* | **`660 / 3,673` (`17.97%`)** | `2.70%` (`n=77`) | `32` vs `1,021` (**`1:32`**) | `1,739 / 13,014` (`13.36%`) | `0.611 / 0.896` (`n=101`) |

- **Why `edgeR` QL disagrees while log-linear (`voom` / `voomQW`) and rank-based (`Wilcoxon AUC`) methods agree `93.3%–95.3%` with fixed `✅`:** Unreplaced NB GLMs (`edgeR` QL, even with `robust = TRUE`, which moderates QL dispersion rather than downweighting single-sample count spikes in the NB mean) model the arithmetic group mean. A single extreme patient spike (e.g., verified in `PMC12407147` `ENSG00000188828.12`: 69/70 Case patients `<= 10`, median `0` vs Ctrl median `1`, one patient `4,418`) flips the NB arithmetic mean in the same direction as unreplaced buggy `lfcShrink` (`❌`). Across the `113` completed bundles, `edgeR` QL yielded `1,021` BH-significant feature-bundle calls agreeing with the buggy (`❌`) sign versus `32` agreeing with the fixed (`✅`) sign.
- **\*`edgeR 4.4.0` `SIGBUS` trace & standalone post-fix check (`PMC13588362`):** In the locked comparator JSON (`113/114` edgeR bundles), `PMC13588362` (`335` 16S ASVs, `2` flips) triggered a deterministic `SIGBUS` (`rc = -7`) in `edgeR 4.4.0` (`RELEASE_3_20/src/ql_weights.c:compute_weight()` enters the `phi >= 4.0` fallback branch and overflows signed 32-bit `int n = mu*mu*phi + 10` on large fitted `mu`, allocating a negative-size VLA). Verified fixed upstream in `bioc/edgeR` `4.9.2` (commit `5cd905c`, `2025-12-23`, Gordon Smyth: caps preset dispersions `<= 4` and stops `glmQLFit(..., legacy = FALSE)` from inheriting `estimateDisp()` dispersions). In a standalone post-`5cd905c` sensitivity run of `glmQLFit(dge, X)` without pre-populated `estimateDisp()` dispersions (not merged into the locked `113/114` comparator JSON), `PMC13588362` completed cleanly (`mean_disp = 3.9999`) with `0/2` flip agreement with fixed `✅` (`Cluster_4` `logFC = -1.384`, `Cluster_9` `logFC = -2.818`, `2/7` `|ΔLFC| >= 1` closer to `✅`), which would give `660 / 3,675` (`17.96%`) across all `114` bundles.

### 5.2 Downstream Pathway Perturbation (`fgseaMultilevel` + Exact Hypergeometric ORA, `92` Mapped Human/Mouse Bundles)

Across `92` mapped Human (`71`) and Mouse (`21`) bundles (`22` unmapped by Ensembl/Symbol IDs; `fgsea 1.32.2`, `msigdbr 26.1.1`, shared per-bundle gene universe):
- **DEG cutoff (`padj < 0.05 & |lfcShrink| >= 1`):** **`75 / 92` (`81.5%`)** bundles changed (`10,343` distinct gene-bundle changes; **`486` direct `UP <-> DOWN` inversions** across `30` bundles).
- **LFC-ranked `fgseaMultilevel` (`BH < 0.05`):**
  - **MSigDB Hallmark:** **`44 / 92` (`47.8%`)** changed (`142` calls: `44` bug-only / `98` fix-only); `4` bundles had a NES sign reversal significant in `>= 1` arm (`1` bundle significant in both arms: **`PMC12407147` `HALLMARK_KRAS_SIGNALING_DN`**, `NES +1.447, padj = 0.0215` -> `-1.433, padj = 0.0119`).
  - **Reactome:** **`73 / 92` (`79.3%`)** changed (`2,026` calls: `690` bug-only / `1,336` fix-only); `19` bundles had a NES sign reversal significant in `>= 1` arm (`2` bundles significant in both arms; `70` pathway-bundle reversals significant in `>= 1` arm, `5` significant in both arms; `max |ΔNES| = 4.0295`).
- **Exact Hypergeometric ORA (`padj < 0.05 & |lfcShrink| >= 1`, strict exclusive `UP <-> DOWN`):**
  - **MSigDB Hallmark:** **`32 / 92` (`34.8%`)** changed (`75` calls), **`1` strict exclusive flip** (`PMC12407147` `HALLMARK_KRAS_SIGNALING_DN`, directly confirming the GSEA inversion).
  - **Reactome:** **`44 / 92` (`47.8%`)** changed (`689` calls), **`2` strict exclusive flips** (`PMC12089695` `REACTOME_G_ALPHA_I_SIGNALLING_EVENTS`, `PMC13678053` `REACTOME_CLASS_A_1_RHODOPSIN_LIKE_RECEPTORS`).

### 5.3 Cross-Package `LIMMA-04` Side-by-Side (`39` Eligible Multi-Column Designs)

Comparing textbook cell-means + post-hoc `contrasts.fit()` against exact direct WLS on the identical `voom` / `voomWithQualityWeights` objects across all `39` eligible multi-column designs (`max |ΔLFC| = 3.20e-14`):
- **`limma-voom` (plain precision weights):** **`16 / 39`** bundles changed BH<0.05 calls (**`7,020`** total call changes: `2,104` gained, `4,916` lost; `max |Δt| = 4.99`; top: `PMC12783092` `3,530`).
- **`limma-voomWithQualityWeights`:** **`17 / 39`** bundles changed BH<0.05 calls (**`9,261`** total call changes: `4,147` gained, `5,114` lost; `max |Δt| = 9.23`; top: `PMC11186631` `2,481`, `PMC11567159` `1,902`, `PMC13560880` `1,396`, `PMC13356186` `921`).

---

## 6. Saved Master Artifacts
- Wave 5 (`census_alltime`) 811-paper master ledger: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_alltime/census_alltime_master_ledger.json`
- 5-Wave ALL-TIME 2,156/2,156 Grand Census Rollup: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_alltime/ALLTIME_GRAND_CENSUS_ROLLUP.json`
- Wave 5 + 5-Wave Final Report: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_alltime/CENSUS_ALLTIME_FINAL_REPORT.md`
- Huge Misses & Flagship Showcase Shortlist: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_alltime/HUGE_MISSES_SHORTLIST.md`
- Multi-Method Comparator + `LIMMA-04` Side-by-Side (`114` bundles): `reports/MULTI_METHOD_COMPARATOR_REPORT.md` & `data/MULTI_METHOD_COMPARATOR_SUMMARY.json`
- Downstream Pathway Perturbation (`fgseaMultilevel` + ORA, `92` mapped bundles): `reports/PATHWAY_PERTURBATION_REPORT.md` & `data/PATHWAY_PERTURBATION_SUMMARY.json`
- Compiler script: `/home/ben/Work/ntr-lab/references/deseq2_audit/paper_hunt/recent_2025_2026/sweep/census_alltime/compile_census_alltime.py`
