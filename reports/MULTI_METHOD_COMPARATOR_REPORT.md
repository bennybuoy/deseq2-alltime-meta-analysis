# Multi-Method Differential-Expression Comparator & `LIMMA-04` Side-by-Side Benchmark

- **Generated UTC:** `2026-12-03T21:00:19Z` | **Manifest replay bundles compiled:** `114/114` | **Versions:** `edgeR 4.4.0`, `limma 3.62.1`

## 1. Pooled Feature-Bundle Concordance on DESeq2 Cook's-Replacement Sign Flips (`❌ -> ✅`)

| Method | Bundles OK | Feature-Pooled Sign Flips Agree w/ Fixed ✅ | Median Bundle Flip Agree | Flip Called BH<0.05 (Fixed ✅ vs Buggy ❌) | `abs(ΔLFC) >= 1` Closer to Fixed ✅ | Median Replaced `rho` (Fixed / Buggy) | Median DEG Jaccard |
|---|---:|---:|---:|---:|---:|---:|---:|
| **edgeR QL (`robust = TRUE`)** | 113/114 | **660/3,673 (17.97%)** | 2.7027% (n=77) | 32 vs 1,021 | 1,739/13,014 (13.36%) | 0.6111 / 0.8962 | 0.7242 |
| edgeR QL (`robust = FALSE`) | 113/114 | **660/3,673 (17.97%)** | 2.7027% (n=77) | 32 vs 1,021 | 1,739/13,014 (13.36%) | 0.6111 / 0.8962 | 0.7264 |
| **limma-voom (exact WLS)** | 114/114 | **3,430/3,675 (93.33%)** | 100.0% (n=78) | 2,332 vs 33 | 9,681/13,021 (74.35%) | 0.8021 / 0.672 | 0.5714 |
| **limma-voomWithQualityWeights (exact WLS)** | 114/114 | **3,450/3,675 (93.88%)** | 100.0% (n=78) | 2,592 vs 50 | 10,098/13,021 (77.55%) | 0.7824 / 0.6096 | 0.5202 |
| **Marginal Wilcoxon AUC** | 114/114 | **3,501/3,675 (95.27%)** | 100.0% (n=78) | — | — | — | — |

## 2. Side-by-Side `LIMMA-04` (`contrasts.fit()` vs Exact Direct WLS) on Eligible Multi-Column Designs

### limma-voom (`~ 0 + ctrl + case + other_cols` + `contrasts.fit()` vs exact WLS)
- Eligible multi-column designs tested: **`39`** | Bundles with BH<0.05 call changes: **`16`** | Total BH<0.05 call changes: **`7,020`** (`2,104` gained, `4,916` lost vs exact WLS) | Max `abs(ΔLFC)` across all designs: **`3.20e-14`** | Max `abs(Δt)`: **`4.9899`**

| PMCID | Extra Design Cols | Features | Med SE Ratio | Features >10% SE Err | Max `abs(Δt)` | Calls Gained | Calls Lost | Total Call Changes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PMC12783092` | 5 | 19,041 | 1.3307 | 15,574 | 3.5136 | 7 | 3523 | **3530** |
| `PMC13356186` | 7 | 24,891 | 0.951 | 4,811 | 3.1813 | 752 | 79 | **831** |
| `PMC11186631` | 3 | 19,458 | 0.9856 | 5,224 | 4.0323 | 566 | 144 | **710** |
| `PMC11567159` | 17 | 24,020 | 0.9857 | 3,073 | 3.0875 | 327 | 190 | **517** |
| `PMC11073506` | 1 | 63,856 | 1.0 | 1,564 | 1.9696 | 56 | 317 | **373** |
| `PMC13560880` | 11 | 22,457 | 1.0158 | 6,014 | 2.8811 | 91 | 229 | **320** |
| `PMC11770129` | 9 | 8,138 | 1.1709 | 5,776 | 2.5421 | 2 | 267 | **269** |
| `PMC11613732` | 16 | 22,139 | 1.0025 | 406 | 2.344 | 93 | 111 | **204** |
| `PMC11994452` | 1 | 51,879 | 0.9976 | 62 | 1.1701 | 90 | 18 | **108** |
| `PMC12906604` | 2 | 30,186 | 0.9964 | 4 | 0.8374 | 56 | 2 | **58** |
| `PMC13704336` | 2 | 39,035 | 1.0005 | 3 | 2.5334 | 21 | 19 | **40** |
| `PMC11871327` | 21 | 4,587 | 0.9928 | 494 | 4.9899 | 24 | 12 | **36** |
| `PMC13739945` | 1 | 19,896 | 0.9999 | 0 | 0.2478 | 8 | 5 | **13** |
| `PMC13441911` | 1 | 8,459 | 0.9953 | 2 | 1.2416 | 6 | 0 | **6** |
| `PMC13506623` | 1 | 27,105 | 0.998 | 25 | 0.3217 | 3 | 0 | **3** |

### limma-voomWithQualityWeights (`~ 0 + ctrl + case + other_cols` + `contrasts.fit()` vs exact WLS)
- Eligible multi-column designs tested: **`39`** | Bundles with BH<0.05 call changes: **`17`** | Total BH<0.05 call changes: **`9,261`** (`4,147` gained, `5,114` lost vs exact WLS) | Max `abs(ΔLFC)` across all designs: **`1.64e-14`** | Max `abs(Δt)`: **`9.2349`**

| PMCID | Extra Design Cols | Features | Med SE Ratio | Features >10% SE Err | Max `abs(Δt)` | Calls Gained | Calls Lost | Total Call Changes |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `PMC11186631` | 3 | 19,458 | 0.811 | 17,610 | 5.7934 | 2479 | 2 | **2481** |
| `PMC11567159` | 17 | 24,020 | 1.1493 | 18,588 | 5.3925 | 20 | 1882 | **1902** |
| `PMC13560880` | 11 | 22,457 | 1.1259 | 16,068 | 4.6995 | 26 | 1370 | **1396** |
| `PMC13356186` | 7 | 24,891 | 1.0524 | 5,974 | 5.6378 | 224 | 697 | **921** |
| `PMC12783092` | 5 | 19,041 | 0.9848 | 7,778 | 2.1723 | 517 | 362 | **879** |
| `PMC11073506` | 1 | 63,856 | 1.0069 | 2,508 | 2.8509 | 43 | 349 | **392** |
| `PMC11994452` | 1 | 51,879 | 0.989 | 68 | 1.2214 | 308 | 14 | **322** |
| `PMC11613732` | 16 | 22,139 | 0.9868 | 331 | 1.8199 | 205 | 50 | **255** |
| `PMC11770129` | 9 | 8,138 | 1.6335 | 8,120 | 2.9402 | 0 | 184 | **184** |
| `PMC13704336` | 2 | 39,035 | 1.0146 | 560 | 5.1903 | 0 | 157 | **157** |
| `PMC12906604` | 2 | 30,186 | 0.9798 | 12 | 1.4728 | 146 | 3 | **149** |
| `PMC11871327` | 21 | 4,587 | 0.9004 | 2,324 | 9.2349 | 87 | 0 | **87** |
| `PMC13327539` | 1 | 19,137 | 0.9836 | 114 | 1.2857 | 72 | 0 | **72** |
| `PMC13441911` | 1 | 8,459 | 1.0012 | 2 | 1.3194 | 6 | 20 | **26** |
| `PMC13506623` | 1 | 27,105 | 1.0043 | 42 | 0.4014 | 0 | 23 | **23** |

## 3. Provenance & Methodological Notes

- **Experimental unit & assay scope:** The 114 manifest items are publication-associated replay bundles (feature-bundle observations; 78 bundles contribute ≥1 significant sign flip). Most are bulk RNA-seq count matrices; exceptions include `PMC13588362` (335 bacterial 16S ASVs), `PMC11924119` (1,254 miRNAs sharing TCGA-COAD donors with `PMC13704336`), `PMC11770129` (8,138-gene published table subset), and `PMC13640461` (4-GSM pseudoreplicated scRNA/pseudobulk replay contributing 1 sign flip and 2 large shifts; excluding it changes all pooled percentages by ≤0.03%).
- **`edgeR 4.4.0` failure record (`113/114`):** `PMC13588362` (`2` sign flips, `7` `abs(ΔLFC) >= 1` shifts) triggered a deterministic `SIGBUS (address nil, rc=-7)` inside `edgeR 4.4.0` (`RELEASE_3_20/src/ql_weights.c:compute_weight()` signed 32-bit `int n = mu*mu*phi + 10` VLA stack overflow when `phi >= 4.0`, verified fixed upstream in `bioc/edgeR` `devel`). Both `limma` arms and Wilcoxon AUC completed cleanly on `PMC13588362`.
- **`edgeR 4.4.0` dispersion workflow:** Both edgeR arms call `DGEList -> calcNormFactors(TMM) -> estimateDisp(y, X, robust) -> glmQLFit(y, X, robust) -> glmQLFTest`. In `edgeR 4.4.0` (`legacy = FALSE`), `glmQLFit.DGEList()` uses the arithmetic mean of the top 10% `trended.dispersion` values when `estimateDisp()` was run; `robust = TRUE` moderates QL dispersion/variance without downweighting single-sample count outliers in the NB mean model.
- **`LIMMA-04` side-by-side interpretation:** Eligible designs (`n = 39`) are full-rank designs with an intercept, a unit binary target column (`c = +1`), and ≥1 additional design column (including both multi-factor batch/covariate designs and multi-level single-factor designs such as `PMC11871327`). Calls Gained / Calls Lost quantify BH<0.05 discovery-status changes under the textbook cell-means + `contrasts.fit()` parameterization relative to exact direct WLS on the identical `voom`/`voomWithQualityWeights` object (`max abs(ΔLFC) <= 1.2e-13` across all 39 designs).
- **Wilcoxon AUC provenance:** Marginal two-group rank-sum AUC imported from each bundle's `deseq2_gene_table.tsv.gz` `auc` column (computed on normalized counts during DESeq2 replay).
