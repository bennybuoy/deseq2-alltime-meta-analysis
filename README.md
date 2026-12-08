# Not Just Sign Flips: Hidden DEGs, Fold-Change Shifts, and 21,685 Perturbed Pathway Calls Across 190 Re-Executed DESeq2 Studies

**Author:** Ben Kamholtz (B Biomedical Science (Advanced Medical Research); Master of Teaching (Secondary))  
**Affiliation:** Independent researcher & chief AI wrangler (Whetstone, Newcastle, NSW, Australia)  
**Live Interactive Compendium:** [whetstone.com.au/deseq2/compendium](https://whetstone.com.au/deseq2/compendium)  
**Full HTML Article:** [whetstone.com.au/deseq2/meta-analysis](https://whetstone.com.au/deseq2/meta-analysis)  
**Companion Report (Part 1):** [10.5281/zenodo.24589134](https://doi.org/10.5281/zenodo.24589134) ([whetstone.com.au/deseq2](https://whetstone.com.au/deseq2/))  

## Quickstart (Reanalysis in 3 Lines)

```bash
git clone https://github.com/bennybuoy/deseq2-alltime-meta-analysis.git
cd deseq2-alltime-meta-analysis
sha256sum -c --quiet SHA256SUMS.txt
```

### 1. Run a Per-Study R Replay from `reviewer_replays/`

Every portable per-study replay script sits in `reviewer_replays/replays/<PMCID>/replay_<PMCID>.R` (no hardcoded machine paths). Use the built-in fetcher to inspect public URLs or auto-download inputs from NCBI GEO / BioStudies / Zenodo and run the R script:

```bash
# List all portable replay scripts and their public data sources
python3 reviewer_replays/fetch_and_run.py --list

# Preview resolved public download URLs without downloading (e.g., PMC10298524 / GSE89446)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10298524 --dry-run

# Auto-download raw counts and run reviewer_replays/replays/PMC10298524/replay_PMC10298524.R
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10298524 --run

# Or run a portable R replay script directly against local inputs
DESEQ2_DATA_ROOT=./reviewer_replays/cache/data \
DESEQ2_OUT_ROOT=./reviewer_replays/cache/results \
Rscript reviewer_replays/replays/PMC10298524/replay_PMC10298524.R
```

*(Requires R with `DESeq2`, `apeglm`, `limma`, `edgeR`, and `jsonlite`; see `reviewer_replays/README.md` for TCGA GDC and supplementary-file options.)*

### 2. Inspect a Corrected Feature-Level TSV in `corrected_tables/`

All 190 full feature-level Original-vs-Patched differential-expression tables are included directly in `corrected_tables/` (`gene`, `baseMean`, `padj`, `replaced`, `buggy_lfc`, `fixed_lfc`, `mle_lfc`, `voom_lfc`, `auc`):

```bash
# Preview header and first 10 rows for PMC10298524
zcat corrected_tables/PMC10298524_deseq2_corrected.tsv.gz | head -n 10

# Filter significant features (padj < 0.05) with >= 2-fold (|delta LFC| >= 1) shift
zcat corrected_tables/PMC10298524_deseq2_corrected.tsv.gz | awk -F'\t' 'NR==1 || ($3 != "NA" && $3+0 < 0.05 && (($6-$5 >= 1) || ($5-$6 >= 1)))' | head -n 20
```

### 3. Regenerate Figures, Offline Compendium, and Manuscript PDF from `scripts/`

All build scripts resolve paths relative to the repository root and read directly from `data/`:

```bash
# Regenerate all 5 main publication figures (300 DPI PNGs in figures/)
python3 scripts/build_paper2_figures.py

# Regenerate all 11 forensic case-study plates (300 DPI PNGs in figures/cases/)
python3 scripts/build_case_study_figures.py

# Regenerate the offline searchable compendium (DESeq2_MetaAnalysis_Compendium.html)
python3 scripts/build_paper_checker.py

# Recompile the 38-page A4 manuscript PDF (requires headless Chromium)
python3 scripts/build_paper2_pdf.py
```

## Summary

In Part 1 (`10.5281/zenodo.24589134`), we documented the `DESeq2::lfcShrink()` Cook's outlier-replacement mismatch across 16 TCGA cancer cohorts and 12 published studies, framing it around sign flips. After completing a zero-skip all-time PubMed Central census (**2,248** screened PMC papers, 2017 to 2026) and live-replaying every eligible open-data biological study through one continuous pipeline (**190** cohorts across **99** publication venues: **175** exposed active studies across **94** venues + **15** open-data workflow controls with unaffected published outputs), we found that framing understated the problem: **80.6% of `>= 2-fold` shifted significant features (`15,226 / 18,892` active features)** never cross zero.

- **Prevalence, count bands, shifted share, & assay breakdown (`n = 175` exposed active studies):** `169 / 175` (**96.6%**) show Cook's fold-change shifts, and `142 / 175` (**81.1%**) show `>= 2-fold` significant shifts (`132 / 175` = **75.4%** study rate at `baseMean >= 10`, with **79.1%** pooled same-sign share), partitioning cleanly into three objective count bands: **44.0%** (`77 / 175`) with **`>=10` shifted significant features**, **37.1%** (`65 / 175`) with **`1-9` shifted significant features**, and **18.9%** (`33 / 175`) with **`0` large shifted significant features**. Measured as a share of all significant (`padj < 0.05`) features per study (`d1 / nsig`) among shifted cohorts (`d1 >= 1`), the distribution is heavily right-skewed: median **0.69%** (IQR `0.17-2.26%`), mean **2.47%** (`0.34%` median / `2.01%` mean across all 175 including zeros; `1.60%` pooled across `1.18M` significant features), with **10.3% (`18 / 175`)** reaching `>= 5%`, **5.7% (`10 / 175`)** reaching `>= 10%`, and **1.1% (`2 / 175`)** reaching `>= 25%` (peaking at `50.0%` in 16S microbiome taxa `PMC9374303` and `29.9%` in gene-level RNA-seq `PMC13723727`). Across all `3.90M` active tested features, a study mean of **5.6%** (**5.54%** pooled, `215,861 / 3,896,129`) shift under Original defaults (`>= 5%` in `56 / 175` studies, `>= 10%` in `28 / 175`). Across the 175 active studies, **158** are gene-level RNA-seq studies (spanning bulk, single-cell, and pseudobulk matrices) and **17** are non-gene-level DESeq2 count tables (`6` miRNA/small RNA, `5` microbiome/16S taxa, `2` transcript/isoform RNA-seq, `1` tumour-tissue ATAC-seq peaks `PMC9719521`, `1` metagenome/resistome, `1` TMT proteomics screen, and `1` protein-variant screen).
- **Non-significant (`padj >= 0.05` or `NA`) feature moves (`data/nonsig_and_pathway_magnitude_summary.json`):** **159,893 of 215,861 (74.1%)** total Cook-shifted features are non-significant (`169/175 = 96.6%` of studies; median `153`, IQR `34-966.5`, mean `913.7`, max `15,799`), including **23,605** non-significant shifts of `>= 2-fold` (**55.5%** of all `42,497` `>= 2-fold` shifts; present in `157/175 = 89.7%` of studies, median `25` per affected study [IQR `6-142`], mean `150.4`, max `2,768`; `108/175 >= 10`, `66/175 >= 50`, `50/175 >= 100`), **10,670** `>= 4-fold` non-significant shifts, and **18,913** non-significant sign flips across `120/175` studies. Every one is invisible in DEG tables and silent under `warnSignFlip` yet enters ranked GSEA.
- **Failure Mode A (Hidden DEGs & ORA):** Across `135` active mapped Human/Mouse studies, Original behaviour suppressed **7,729 hidden DEGs (gained after patching)** below `|LFC| = 1` versus `4,839` DEGs **lost after patching** (`1.60:1` ratio, paired Wilcoxon `p = 1.39e-4`; `7,989` vs `4,939` = **1.62:1** across all 144 mapped, `p = 4.18e-5`). **76.3% (`103 / 135`)** gained `>= 1` hidden DEG after patching (vs. **64.4%**, `87 / 135`, losing `>= 1`) and **46.7%** gained `>= 10`. Deterministic Fisher ORA changed in **65.2% (`88 / 135`)**, altering a **median of 28.5 pathways per affected study** (IQR `5.8-105.2`, mean `69.7`, max `592`; `6,134` calls).
- **Failure Mode B (Ranked GSEA Volume & Contamination):** With `16,509` finite-`padj` deduplicated non-significant genes entering ranked GSEA inputs across `122 / 135` mapped active studies alongside significant rank shifts, standardized `fgseaMultilevel` calls changed in **88.1% (`119 / 135`)** of active mapped studies (**15,551** calls; **median 77 altered pathways per affected study**, IQR `28-187.5`, mean **`130.7`**, max `771`; **74.1%** alter `>= 10`, **66.7%** `>= 25`, **54.8%** `>= 50`, **37.0%** `>= 100`; `71.1%` among zero-flip studies; `8` studies with zero significant gene shifts such as `PMC11157763`). Combined across GSEA and ORA (**89.6%**, `121/135`; **21,685** calls), affected studies alter a **median of 114 pathway calls** (IQR `35-269`, mean **`179.2`**, max `957`; **60.7%** alter `>= 50` and **45.9%** alter `>= 100`).
- **Single-cohort breadth, 24-study verbatim pathway check, full-text claim audit, & downstream citations:** Treated as a single unified exposed cohort (`n = 175` across **94 publication venues**, including bioRxiv, plus 15 separate workflow controls with unaffected published outputs whose separate dossiers show strictly simulated what-if effects if default `lfcShrink()` estimates had been used in the reported tables, kept out of primary prevalence rates), the `142` shifted studies have accumulated **3,743 downstream citations** (`4,876` across all `175` exposed studies; OpenAlex snapshot, 6 December 2026). Section 4.3 (Table 3) details all **24** contrast-verified verbatim pathway pipeline replays under strict code/filter parity. A conservative four-stage full-text audit across all 175 active PMC JATS XMLs (`data/published_claim_audit_175.json`; Section 5.2, Table 5, and Case Figures 1-11) confirms **164 / 175 (93.7%)** overarching theses intact or peripheral, **0 / 175** unconditional full-thesis invalidations (`1` conditional Fig. 4d sensitivity in `PMC12541897`, PMID: 40814757), **5 / 175** confirmed verbatim-printed LFC or inclusion-cutoff distortions (`PMC13678053`, `PMC12403600`, `PMC13510167`, `PMC8202013`, `PMC10676314`), and **6 / 175** confirmed central-biology suppressions (`PMC10721793`, `PMC12407147`, `PMC7650662`, `PMC13801073`, `PMC12541897`, `PMC11578155`; **11 / 175 = 6.3%** combined).
- **Cross-package concordance:** `Group median` (`80.3%`), `limma-voomQW` (`80.0%`), and `limma-voom` (`77.4%`; `68.4%` directly on the 7,729 hidden DEGs; `80.8%`, `3,910/4,842`, on evaluable lost-DEG rows) align strongly with **Patched behaviour**, whereas the **unreplaced CPM arithmetic mean** tracks **Original behaviour** (`26.5%` closer to Patched). In a 114-cohort companion benchmark (`data/MULTI_METHOD_COMPARATOR_SUMMARY.json`), `limma-voom` (`2,332 vs. 33`, `70.7:1`) and `limma-voomQW` (`2,592 vs. 50`, `51.8:1`) confirm `BH < 0.05` flips overwhelmingly in the Patched direction, whereas unweighted `edgeR::glmQLFit(robust = TRUE)` (`17.97%`, `660/3,673`; `32 vs. 1,021` at `BH < 0.05`) tracks the unreplaced NB mean because the benchmark ran without observation-level Huber weights (`edgeR::estimateGLMRobustDisp()`), and `robust = TRUE` alone moderates QL dispersion shrinkage without downweighting individual count spikes.
- **Upstream status (December 2026):** Although Bioconductor 3.24 (`DESeq2 1.54.1`; `1.55.3` in `devel`) added opt-in `useReplaced = TRUE`, the default path (`useReplaced = FALSE`) was broken and remains broken by default today, silently affecting standard callers. Under row-predicate checks, its new sign-reversal warning (`warnSignFlip`, checking `padj < alpha`, default `alpha = 0.1`) fires on **0 / 15,572** evaluable large same-sign shifts across all 190 cohorts (`80.6%` of `>= 2-fold` shifted significant features, `15,226 / 18,892`, stay same-sign) and excludes all `23,605` active `padj >= 0.05` or `NA` Cook-replaced shifts specifically at `alpha = 0.05` (at default `alpha = 0.1`, `21,129` are excluded by adjusted `p` alone and `2,476` sit in `0.05 <= padj < 0.1`, with `807` meeting the full opposite-sign predicate and `22,798` of `23,605` archived rows not meeting it; separately, `16,509` finite-`padj` deduplicated non-significant genes enter mapped ranked GSEA inputs). By contrast, Python's `scverse/PyDESeq2` (`#565`, merged 4 December 2026) fixed this as the default behaviour on `main`, explicitly deciding to always fit outlier-replaced genes on their replaced counts (and intentionally deviating from R `DESeq2`) so shrunken LFCs no longer contradict the Wald statistic and p-value in the same row (while genes left with only zero counts keep an LFC of `0`).

## Archive Contents

- `DESeq2_AllTime_MetaAnalysis.pdf` & `MANUSCRIPT_META_ANALYSIS.md`: Full systematic meta-analysis manuscript (38-page A4 PDF and Markdown source, 6 tables, 5 main figures, 11 forensic case-study figures, and all 203 verified numbered references).
- `STUDY_DESIGN_DECISIONS.md`: Canonical record of locked study-design, statistical, framing, visual, and publishing decisions.
- `figures/fig{1..5}_*.png` & `figures/cases/fig_case_{01..11}_*.png`: Five 300-DPI main synthesis figures plus 11 forensic case-study plates covering all confirmed published-claim cases (`Sections 5.2.1-5.2.11`).
- `DESeq2_MetaAnalysis_Compendium.html`: Offline searchable Compendium of all 2,248 screened records and 190 live replays (linking to live per-paper dossiers on Whetstone).
- `data/`: Canonical datasets (`master_meta_analysis.csv`, `live_replayed_studies.csv`, `per_bundle_shift_magnitudes.json`, `nonsig_and_pathway_magnitude_summary.json`, `study_feature_types_and_ratios.json`, `pathway_extended_6db.json`, `pathway_descriptions.json`, `published_claim_audit_175.json`, `all190_shift_comparators.json`, `MULTI_METHOD_COMPARATOR_SUMMARY.json`, `citations_openalex_snapshot.json`, and `paper_details/*.json`).
- `corrected_tables/`: All 190 full feature-level Original-vs-Patched differential-expression tables (`*_deseq2_corrected.tsv.gz`).
- `reviewer_replays/` & `replays/`: 176 portable per-study R replay scripts (`176/190` biological studies; `130` dossiers flagged for auto-download support, with `86` biological studies listing at least one direct expected-file URL in the manifest) and verification manifest.
- `scripts/`: Clean-slate build scripts (`build_paper2_figures.py`, `build_case_study_figures.py`, `build_paper2_html.py`, `build_paper2_pdf.py`, `build_paper_checker.py`, `build_paper_detail_pages.py`, etc.).
- `SHA256SUMS.txt`: Cryptographic integrity manifest covering every file in this release.

## Human-AI Research Team & Authorship Transparency

Human-directed, agent-executed science: Ben Kamholtz conceived the investigation, steered every question, pressed on hypotheses and edge cases, and made every editorial call; the large-scale R/Python re-execution across 190 studies and blind multi-model cross-checks were run by an AI agent team under his direct oversight, with every result locked to reproducible code and SHA-256 checksums. Logbook telemetry for the human-AI division of labour (2 to 8 December 2026): squeezed into evenings and late nights between full-time secondary teaching and end-of-year student reports (81.7% of human input after 5 pm), Ben Kamholtz contributed 321 steering turns (~13,400 words of hypothesis prodding, scepticism, and editorial red ink) and audited ~150,000 words of agent reports and manuscript drafts across ~20 to 29 hours of hands-on oversight, while the agent fleet logged ~190 parallel compute-hours (~46 wall-clock hours, including ~21 unattended overnight hours) spanning >12,600 model turns, ~3.0 billion tokens, 48 blind multi-model QA and claim-audit passes, and 61 compiled manuscript builds before SHA-256 locking.
