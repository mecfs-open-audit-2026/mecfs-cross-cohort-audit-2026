# Fineschi, Klar, Schuster, Bergquist & Dahl (2026, Uppsala Olink PASC) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed by `reproduce.py` directly from `XL-4180_raw_data.csv` (SciLifeLab Data Repository `10.17044/scilifelab.31316779`, MD5 `bf3536286e0d31ea3b0df82183ad1bad`) and the verbatim summary statistics printed in `PMC12968220` Tables 1, 2, and S3. Zero raw sample IDs (`PA-*`/`KO-*`) and zero `< 5` personal demographic/comorbidity counts are tabulated here.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12968220`) reports | Independent verification on `XL-4180_raw_data.csv` | Assessment |
|---|---|---|---|
| Cohort & Olink Explore 384 QC | 92 PASC (mean 34 mo) vs 73 recovered controls; 358 passing assays | Exact match: 165 biological samples (92 vs 73), 358 PASS assays, 10 excluded by Olink batch QC, 0 sample QC warnings. | Verified exact |
| Main 26 DEPs (Table 2) | 26 DEPs (23 UP, 3 DOWN) via `OlinkAnalyze::olink_ttest` (Welch BH-FDR < 0.05) | Exact 26/26 reproduction with 0.0000 max discrepancy in rounded means and adjusted p-values (`OSM` and `IL1RN` top hits, padj = 0.0019). | Main result holds |
| Plate & well randomization | Two Olink plates | Balanced: PL1 54 PASC vs 34 controls, PL2 38 vs 39 (Fisher p = 0.1573); well Index MWU p = 0.4795; plate-adjusted OLS finds 28 hits (25/26 Table 2 overlap; 26/26 in `PC1`-adjusted OLS). | Clean QC |
| Split-plate internal replication | Not reported | 26/26 DEPs agree in sign across Plate 1 and Plate 2 (26-DEP Pearson r = 0.721; all-358 Cohen's d Spearman rho = +0.4413, p = 1.72e-18); 0/26 have > 25% below LOD. | Strong internal consistency |
| Pre-analytical blood-handling `PC1` | Two recruitment/freezing phases (Apr–May 2023 vs Nov–Dec 2024) | `PC1` (24.7% var; r = 0.978 with 13 canonical intracellular/platelet markers) is balanced between PASC and controls (p = 0.6586; lysis score p = 0.6593) and tracks sample numbering symmetrically inside both groups (PASC rho = -0.665, p = 5.04e-13; controls rho = -0.577, p = 8.93e-8). Adjusting for `PC1` retains 26/26 published DEPs (61 total FDR hits). | Clean + explains recruitment phases |
| Table 1 BMI p-value & Table S3 disclosure | Table 1 prints BMI 26.3 ± 5.4 vs 24.3 ± 3.6, p = 0.96; Results/Table S3 disclose 15/26 DEPs correlate with BMI and Discussion notes BMI confounding | Exact Welch t = +2.844, p = 0.00504 (Student p = 0.00723; worst-case rounding p = 0.00831). All 15/15 Table S3 BMI-linked DEPs (14 positive + `SCGB3A2` negative) shift in the exact direction of PASC's +2.0 kg/m² higher BMI, while primary case-control tests were unadjusted and per-sample covariates are absent from the public CSV. | Secondary reporting error + open covariate check |
| Table 1 categorical Fisher 2×2 bug | Prints High ed p = 0.47, Secondary ed p = 0.18, Wave 1 p = 0.09 | Passing total `N` instead of `N - k` (`fisher.test(c(k1, N1, k2, N2))`) matches 4 Table 1 p-values to the printed decimal (High ed 0.4695 vs true 0.0851; Secondary ed 0.1785 vs true 0.0803; plus two smaller comorbidity rows); Wave 1 exact Fisher is p = 0.0452 vs printed 0.09. | Secondary reporting error |

## 2. Differential Expression Sensitivity Across Methods (358 PASS Assays)

| Statistical test | Total FDR < 0.05 | Overlap with published 26 DEPs | Notes |
|---|---:|---:|---|
| Welch t-test (BH-FDR; `OlinkAnalyze` default) | 26 | 26 / 26 | Max rounded mean diff = 0.0000; max padj diff = 0.0000 |
| Student t-test (BH-FDR) | 26 | 25 / 26 | Nearly identical |
| Mann-Whitney U (BH-FDR) | 18 | 17 / 26 | Nonparametric subset |
| Plate-adjusted OLS (BH-FDR) | 28 | 25 / 26 | Plate effect minimal (plates balanced, p = 0.157) |
| `PC1`-adjusted OLS (BH-FDR) | 61 | 26 / 26 | Removing balanced lysis/phase variance increases power |

## 3. Secondary Audit of Published Table 1 Summary Statistics (All Printed Cells >= 10)

| Table 1 variable | PASC (n = 92) | Controls (n = 73) | Printed p | Exact recomputed p | Total-`N` bug `[[k1, N1], [k2, N2]]` | Note |
|---|---|---|---:|---:|---:|---|
| Age (years) | 44.4 ± 10.3 | 44.5 ± 11.5 | 0.98 | 0.9538 (Welch) | — | Matches null |
| **BMI (kg/m²)** | **26.3 ± 5.4** | **24.3 ± 3.6** | **0.96** | **0.00504** (Welch) | — | Student 0.00723; worst rounding 0.00831 |
| Female sex | 74 / 92 | 60 / 73 | 0.85 | 0.8425 | 1.0000 | Exact 2×2 matches |
| **Wave 1** | **35 / 92** | **17 / 73** | **0.09** | **0.0452** | 0.1501 | Exact 2×2 crosses 0.05 |
| Wave 2 | 22 / 92 | 18 / 73 | 1.00 | 1.0000 | 1.0000 | Matches |
| Wave 3 | 13 / 92 | 10 / 73 | 1.00 | 1.0000 | 1.0000 | Matches |
| Wave 4 (Omicron) | 22 / 92 | 28 / 73 | 0.06 | 0.0603 | 0.1500 | Exact 2×2 matches |
| **High education** | **60 / 92** | **57 / 73** | **0.47** | **0.0851** | **0.4695** | Matches total-`N` bug to exact digit |
| **Secondary education** | **31 / 92** | **15 / 73** | **0.18** | **0.0803** | **0.1785** | Matches total-`N` bug to exact digit |

*(Two smaller published comorbidity rows in Table 1 — ADHD and hypothyroidism — also match the same `[[k1, N1], [k2, N2]]` total-`N` Fisher pattern to the printed decimal; their `< 5` cell counts are omitted here to respect small-cell reporting limits.)*

## 4. Direction Alignment of Authors' 15 Table S3 BMI-Associated DEPs

All 15 of the 26 published DEPs that the authors reported as BMI-associated within PASC shift in the exact direction predicted by PASC's +2.0 kg/m² higher BMI:

- **14 positively BMI-associated proteins (all higher in PASC):** `IL1RN`, `LGALS9`, `IL6`, `AMN`, `LILRB4`, `ANGPTL2`, `NCF2`, `EPHA1`, `CLEC4D`, `OSM`, `CCL22`, `CSF3`, `IL12B`, `CST7`.
- **1 negatively BMI-associated protein (lower in PASC):** `SCGB3A2`.
