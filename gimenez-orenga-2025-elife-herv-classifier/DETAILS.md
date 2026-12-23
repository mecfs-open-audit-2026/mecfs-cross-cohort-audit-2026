# Giménez-Orenga, Oltra et al. (2025, *eLife*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed directly from `PMC12061480` XML (`DOI 10.7554/eLife.104441`) and eLife Supplementary File 1 (`elife-104441-supp1-v1.xlsx`). Default `reproduce.py` runs 5 fixed-seed null replicates at 350,000 features (~3 seconds, ~267 MiB peak memory); passing `--reps 20` or `--reps 10 --p-total 1300000` reproduces the full 30-replicate sweep in Section 2. No small counts or range ends are printed.

## 1. Complete 5% vs 10% BH-FDR Audit of `elife-104441-supp1.xlsx` (Sheets C & F)

The custom Affymetrix HERV-V3 array contains 1,397,352 probesets (1,290,800 HERV probesets covering >350,000 HERV/MaLR loci, 103,724 host-gene probesets, and 2,828 LINE-1 probesets). Implied BH-FDR test count from `adj.P.Val / P.Value` matches ~1.39 million probesets.

| Table | Comparison | Rows at 10% FDR | Rows at 5% FDR (%) | Rows at 1% FDR | Smallest nominal p | Smallest BH-FDR q | Median q |
|---|---|---:|---:|---:|---:|---:|---:|
| Sheet C (DE HERVs) | `ME vs FM` | 267 | 67 (25.1%) | 2 | 1.12e-8 | 0.0083 | 0.0712 |
| Sheet C (DE HERVs) | `ME vs C` | 162 | 60 (37.0%) | 7 | 5.82e-8 | 0.0059 | 0.0588 |
| Sheet C (DE HERVs) | `ME vs CO` | 119 | 3 (2.5%) | 0 | 9.76e-8 | 0.0238 | 0.0911 |
| Sheet C (DE HERVs) | `FM vs C` | 36 | 16 (44.4%) | 0 | 6.38e-8 | 0.0127 | 0.0555 |
| Sheet C (DE HERVs) | `CO vs C` | 3 | 1 (33.3%) | 0 | 3.52e-8 | 0.0330 | 0.0620 |
| Sheet C (DE HERVs) | `FM vs CO` | 1 | 0 (0.0%) | 0 | 4.28e-8 | 0.0597 | 0.0597 |
| **Sheet C Total** | **All 6 contrasts** | **588 (497 unique)** | **147 (25.0%) / 133 unique (26.8%)** | **9** | **1.12e-8** | **0.0059** | **—** |
| Sheet F (DE Genes) | `ME vs FM` | 532 | 178 (33.5%) | 0 | 4.50e-8 | 0.0105 | 0.0623 |
| Sheet F (DE Genes) | `ME vs C` | 383 | 194 (50.7%) | 37 | 1.25e-9 | 0.0017 | 0.0491 |
| Sheet F (DE Genes) | `ME vs CO` | 161 | 2 (1.2%) | 0 | 6.30e-8 | 0.0219 | 0.0899 |
| Sheet F (DE Genes) | `FM vs C` | 116 | 53 (45.7%) | 6 | 3.93e-10 | 0.0005 | 0.0527 |
| Sheet F (DE Genes) | `CO vs C` | 4 | 1 (25.0%) | 0 | 4.74e-8 | 0.0330 | 0.0620 |
| **Sheet F Total** | **All contrasts** | **1,197 (987 unique)** | **429 (35.8%) / 402 unique (40.7%)** | **43** | **3.93e-10** | **0.0005** | **—** |

Notice that 441 of 588 Sheet C rows (75.0%, 364 of 497 unique probesets) fail 5% FDR. Co-diagnosed patients (n = 16) have 1 HERV probeset at 5% FDR versus controls and 0 versus fibromyalgia.

## 2. Full 30-Replicate Pure-Noise Circular-Selection Simulation (N = 43 [9/8/10/16])

Pure independent N(0, 1) Gaussian noise matrices (N = 43: 9 controls, 8 ME/CFS, 10 fibromyalgia, 16 co-diagnosed) were screened across p = 350,000 features (20 replicates, matching >350,000 HERV/MaLR loci) and p = 1,300,000 features (10 replicates, matching 1,290,800 HERV probesets) under three feature-selection rules:
1. `ANOVA_top502`: top 502 features by 4-group ANOVA F-statistic.
2. `Pairwise_minP_top502`: top 502 features by smallest two-sample t-test p-value across all 6 pairwise contrasts.
3. `Exact_SheetC_Quota_Union`: union of the top `[267, 162, 119, 36, 3, 1]` noise features per contrast, matching Sheet C's exact per-contrast quotas (even with only 3 features for `CO vs C` and 1 for `FM vs CO`).

Selected features were row-standardized (`scale = "row"`) and clustered into 4 groups using both Ward/Euclidean linkage and the authors' `pheatmap` default (Pearson correlation distance + complete linkage):

| Noise features (`p`) | Selection rule | Replicates | Mean features | Median min null p | Ward purity / Hungarian / ARI | `pheatmap` purity / Hungarian / ARI | Perfect-separation rate |
|---:|---|---:|---:|---:|---|---|---:|
| 350,000 | `ANOVA_top502` | 20 | 502.0 | 4.35e-7 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 20 / 20 (100%) |
| 350,000 | `Pairwise_minP_top502` | 20 | 502.0 | 4.35e-7 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 20 / 20 (100%) |
| 350,000 | `Exact_SheetC_Quota_Union` | 20 | 541.8 | 4.35e-7 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 20 / 20 (100%) |
| 1,300,000 | `ANOVA_top502` | 10 | 502.0 | 6.76e-8 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 10 / 10 (100%) |
| 1,300,000 | `Pairwise_minP_top502` | 10 | 502.0 | 6.76e-8 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 10 / 10 (100%) |
| 1,300,000 | `Exact_SheetC_Quota_Union` | 10 | 549.2 | 6.76e-8 | 1.000 / 1.000 / 1.000 | 1.000 / 1.000 / 1.000 | 10 / 10 (100%) |

Because every pure-noise dataset achieves 43 of 43 perfect assignment under circular selection, *"perfect participant assignment into four distinct groups"* is a mathematical guarantee of double dipping rather than evidence of diagnostic accuracy or a distinct co-diagnosed nosologic entity.

## 3. What Holds Up, Author Disclosures & Power (`MDE80`)

- **Real ME/CFS array signal:** Unlike pure white noise (0 hits at 5% FDR across 1.3 million probes), `GSE269047` contains 133 HERV probesets and 402 host-gene probesets passing 5% BH-FDR across the full array (principally `ME vs C` and `ME vs FM`), and Sheet H confirms technical RT-qPCR verification of 7 HERV targets on the same cohort RNA (n = 37).
- **Author disclosures credited:** Small cohort size requiring extended independent validation, bulk PBMC cellular-composition confounding, and explicit statement of the bioMérieux MTA restriction on updated HERV-V3 probe annotations.
- **Exact statistical power (two-sided nominal alpha = 0.05, 80% power):** `ME/CFS vs HC` (8 vs 9) MDE80 = 1.46 SD; `Co-diagnosed vs HC` (16 vs 9) MDE80 = 1.22 SD.
