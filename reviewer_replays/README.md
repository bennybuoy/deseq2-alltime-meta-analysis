# Portable Reviewer Replay Package (Live Public URLs)

This folder sits **side by side** with the untouched verbatim audit archive (`../replays/`). Every one of the `205` R replay scripts here preserves the exact DESeq2, apeglm/normal, limma, and edgeR analysis code while removing all hardcoded machine paths (`/home/...`) and wiring inputs to portable directories plus live public data URLs.

## Quick Start

```bash
# 1. Inspect manifest & public source breakdown
python3 reviewer_replays/fetch_and_run.py --list

# 2. Dry-run resolved live URLs for any paper (no download)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --dry-run

# 3. Download live public inputs from NCBI GEO / BioStudies / Zenodo and run the R replay
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --run

# 4. Run in standardized export mode (emits uniform deseq2_gene_table.tsv.gz + contrast.json)
python3 reviewer_replays/fetch_and_run.py --pmcid PMC10709367 --run --standardized

# 5. For TCGA studies, materialize clean raw STAR counts directly from NCI GDC
Rscript reviewer_replays/fetch_tcga_gdc.R BRCA,LUAD,KIRC reviewer_replays/cache/tcga_clean_rds
```

## Public Source Coverage (`205` Portable Scripts)

| Source Type | Scripts |
| :--- | ---: |
| `GEO` | 125 |
| `PMC_OR_REPO_SUPPLEMENT` | 40 |
| `TCGA_GDC` | 20 |
| `GITHUB` | 7 |
| `ZENODO` | 5 |
| `ARRAYEXPRESS` | 5 |
| `RECOUNT3` | 3 |

- **Zero hardcoded `/home/` paths** across all `205` portable R scripts (`replays/<PMCID>/replay_<PMCID>.R`).
- **`164 / 205`** scripts carry machine-readable public source pointers (NCBI GEO FTP/HTTPS URLs, NCI GDC TCGA project codes, ArrayExpress/BioStudies accessions, Zenodo record APIs, or GitHub repos) in `manifest.json` & `manifest.csv`.
- **Supplementary / publisher-hosted files:** Papers whose count tables live as publisher supplementary files (`PMC_OR_REPO_SUPPLEMENT`) include their live `pmc_url` and `doi` in `manifest.json` so reviewers can fetch the exact supplementary table directly from PMC or the journal page and drop it into `reviewer_replays/cache/data/<PMCID>/`.
- **Wave 1 flagship cohorts (`14` studies):** The `14` initial Part 1 flagship cohorts (`W1_original`) were audited in the initial release (`10.5281/zenodo.24589134`) rather than standalone sweep scripts; their full genome-wide corrected DESeq2 tables are archived directly in `../corrected_tables/`.

## Environment Variables Supported by Every Portable Script

- `DESEQ2_DATA_ROOT`: Base directory containing per-study `<PMCID>/` input folders (default `./data`).
- `DESEQ2_OUT_ROOT`: Base directory for JSON replay outputs (default `./results`).
- `DESEQ2_TCGA_DIR`: Directory containing `<PROJECT>_clean.rds` files fetched via `fetch_tcga_gdc.R` (default `./data/tcga_clean_rds`).

## Verbatim Provenance

The original untouched scripts executed during the audit remain archived in `../replays/` for full forensic traceability. Regenerate this entire folder deterministically at any time with:

```bash
python3 scripts/build_reviewer_replays.py
```
