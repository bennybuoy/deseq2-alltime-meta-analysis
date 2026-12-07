# Downstream Pathway Perturbation Benchmark (`fgseaMultilevel` + ORA)

- **Replay bundles screened:** `114` | **Human/Mouse mapped:** `92` (`71` Human, `21` Mouse; `22` unmapped by this Ensembl/Symbol procedure: non-HS/MM, miRNA/16S, or bare Entrez IDs such as `PMC12970191`) | **Mapped bundles with >=1 `padj<0.05` sign flip:** `67`
- **Comparison:** Default buggy DESeq2 `lfcShrink()` (`❌`) vs. Cook's-replacement-consistent fixed `lfcShrink()` (`✅`) on identical `deseq2_gene_table.tsv.gz` tables (`fgsea 1.32.2`, `msigdbr 26.1.1`).

## 1. Published DEG-Cutoff Perturbation (`padj < 0.05` and `abs(lfcShrink) >= 1`)

- **Mapped bundles with `abs(LFC)>=1` DEG membership changes:** **`75 / 92`** (`81.5%`)
- **Total `abs(LFC)>=1` directional DEG status changes:** **`10,829`** (`10,343` distinct gene-bundle membership changes; `UP`: `2,843` buggy-only, `2,855` fixed-only; `DOWN`: `1,745` buggy-only, `3,386` fixed-only)
- **Direct `UP <-> DOWN` `abs(LFC)>=1` DEG inversions:** **`486`** genes across **`30`** bundles (`353` UP->DOWN, `133` DOWN->UP)

## 2. Pre-Ranked GSEA (`fgseaMultilevel`, MSigDB Hallmark & Reactome)

| GSEA Ranking & Gene Set | Bundles w/ >=1 BH<0.05 Change | Total BH<0.05 Pathway Changes (Bug-Only / Fix-Only) | Bundles w/ Sig NES Sign Flip (Both / Any) | Total Sig NES Sign Flips (Both / Any) | Max `abs(ΔNES)` |
|---|---:|---:|---:|---:|---:|
| **LFC-ranked — Hallmark (H)** | 44/92 (47.8%) | **142** (44 / 98) | 1 / 4 | **1 / 4** | 3.235 |
| **LFC-ranked — Reactome (C2)** | 73/92 (79.3%) | **2,026** (690 / 1,336) | 2 / 19 | **5 / 70** | 4.029 |
| Signed `-log10(padj)` — Hallmark (H) | 33/92 (35.9%) | **63** (24 / 39) | 0 / 2 | **0 / 2** | 2.846 |
| Signed `-log10(padj)` — Reactome (C2) | 68/92 (73.9%) | **786** (355 / 431) | 0 / 1 | **0 / 2** | 5.189 |

## 3. Over-Representation Analysis (Exact Hypergeometric ORA on `padj<0.05` & `abs(LFC)>=1`, UP & DOWN)

| ORA Gene Set | Bundles w/ >=1 BH<0.05 Change | Total BH<0.05 Pathway Changes (UP chg / DOWN chg) | Bundles w/ Strict Exclusive UP<->DOWN Flip | Total Strict UP<->DOWN Flips |
|---|---:|---:|---:|---:|
| **MSigDB Hallmark (H)** | 32/92 (34.8%) | **75** (36 / 39) | 1 | **1** |
| **MSigDB Reactome (C2)** | 44/92 (47.8%) | **689** (281 / 408) | 2 | **2** |

- **Strict exclusive UP<->DOWN ORA flips:** `PMC12407147` (`HALLMARK_KRAS_SIGNALING_DN` — also flips significantly in LFC-ranked `fgseaMultilevel`!), `PMC12089695` (`REACTOME_G_ALPHA_I_SIGNALLING_EVENTS`), and `PMC13678053` (`REACTOME_CLASS_A_1_RHODOPSIN_LIKE_RECEPTORS`).

## 4. Top Most-Perturbed Studies (LFC-Ranked `fgseaMultilevel` + ORA)

| PMCID | Species | Mapped Flips | H-fgsea Chg (NES Flip Both/Any) | R-fgsea Chg (NES Flip Both/Any) | H-ORA Chg (Dir Flip) | R-ORA Chg (Dir Flip) | Max `abs(ΔNES)` (H / R) |
|---|---|---:|---:|---:|---:|---:|---:|
| `PMC13818940` | human | 21 | 6 (0/1) | 163 (0/7) | 1 (0) | 0 (0) | 2.66 / 3.05 |
| `PMC12407147` | human | 237 | 2 (1/1) | 136 (3/9) | 2 (1) | 25 (0) | 2.88 / 3.37 |
| `PMC10721793` | human | 610 | 0 (0/0) | 4 (0/0) | 8 (0) | 155 (0) | 0.14 / 0.28 |
| `PMC13713623` | human | 75 | 4 (0/1) | 99 (0/3) | 3 (0) | 19 (0) | 2.61 / 3.05 |
| `PMC13704336` | human | 57 | 13 (0/0) | 61 (0/4) | 0 (0) | 34 (0) | 0.27 / 2.83 |
| `PMC11186631` | human | 42 | 7 (0/0) | 108 (0/1) | 0 (0) | 10 (0) | 2.18 / 3.03 |
| `PMC13061324` | human | 195 | 6 (0/0) | 64 (0/5) | 2 (0) | 32 (0) | 1.60 / 2.93 |
| `PMC13419425` | human | 477 | 0 (0/0) | 66 (0/1) | 1 (0) | 75 (0) | 1.64 / 2.89 |
| `PMC11157763` | human | 0 | 9 (0/1) | 55 (2/9) | 0 (0) | 0 (0) | 2.68 / 4.03 |
| `PMC10982989` | human | 88 | 6 (0/0) | 83 (0/0) | 2 (0) | 13 (0) | 2.04 / 2.54 |
| `PMC12541897` | mouse | 78 | 3 (0/0) | 105 (0/0) | 0 (0) | 2 (0) | 2.19 / 2.02 |
| `PMC13103001` | human | 8 | 7 (0/0) | 85 (0/0) | 0 (0) | 0 (0) | 1.39 / 2.75 |
| `PMC10814462` | human | 161 | 5 (0/0) | 67 (0/2) | 0 (0) | 6 (0) | 0.16 / 2.86 |
| `PMC12984949` | human | 1 | 7 (0/0) | 46 (0/4) | 1 (0) | 5 (0) | 2.03 / 3.50 |
| `PMC12467038` | human | 37 | 6 (0/0) | 22 (0/0) | 8 (0) | 10 (0) | 1.89 / 2.27 |

## 5. Concrete Hallmark NES Sign-Flip & Top-Change Examples (LFC-Ranked `fgseaMultilevel`)

| PMCID | Hallmark Pathway | NES (Buggy ❌) | NES (Fixed ✅) | BH `padj` (Buggy) | BH `padj` (Fixed) | Sign Flip? |
|---|---|---:|---:|---:|---:|:---:|
| `PMC12407147` | `HALLMARK_KRAS_SIGNALING_DN` | +1.447 | -1.433 | 0.0215 | 0.0119 | **YES** |
| `PMC13818940` | `HALLMARK_KRAS_SIGNALING_DN` | -1.607 | +1.055 | 0.00705 | 0.483 | **YES** |
| `PMC11157763` | `HALLMARK_TNFA_SIGNALING_VIA_NFKB` | -1.452 | +1.180 | 0.029 | 0.228 | **YES** |
| `PMC13713623` | `HALLMARK_KRAS_SIGNALING_DN` | +1.495 | -1.117 | 0.00883 | 0.322 | **YES** |
| `PMC12541897` | `HALLMARK_OXIDATIVE_PHOSPHORYLATION` | +1.231 | +2.043 | 0.142 | 8.16e-08 | No |

## 6. Methodological & QA Notes
- **Shared gene universe & ORA exactness:** Both `buggy` and `fixed` arms use the exact same filtered, `baseMean`-deduplicated feature universe per bundle. ORA uses exact upper-tail hypergeometric tests (`phyper(ov - 1, M, N - M, K, lower.tail = FALSE)`) with BH adjustment within each bundle × collection × arm × direction over pathways of size `15–500`; exclusive `UP <-> DOWN` flips exclude pathways simultaneously enriched in both UP and DOWN lists.
- **`fgseaMultilevel` stability & non-significant rank shifts:** Both arms were run with paired `seed = 42` (`nproc = 1`). Borderline BH < 0.05 crossings in `fgseaMultilevel` carry standard multilevel Monte Carlo variance across seeds; large NES sign inversions (e.g., `PMC12407147` `HALLMARK_KRAS_SIGNALING_DN` `+1.447 -> -1.433`, independently confirmed by exact hypergeometric ORA) reflect deterministic enrichment-score sign reversals. Studies with `0` `padj < 0.05` flips can still exhibit LFC-ranked GSEA shifts when non-significant Cook-replaced genes flip LFC (e.g., `PMC11157763` has `566` non-significant LFC flips across `30,763` tested genes).
