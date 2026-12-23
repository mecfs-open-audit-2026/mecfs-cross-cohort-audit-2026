# Fineschi, Klar, Schuster, Bergquist & Dahl (2026, Uppsala Olink PASC) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every deposit figure below is recomputed by `reproduce.py` directly from `XL-4180_raw_data.csv` (SciLifeLab Data Repository `10.17044/scilifelab.31316779`, MD5 `bf3536286e0d31ea3b0df82183ad1bad`) and the verbatim summary statistics printed in `PMC12968220` Tables 1, 2, and S3; two separate checks outside `reproduce.py` (BMI recomputation from the paper's supplementary table and shuffled-label calibration of `rho = +0.441`) are marked below. BMI is not in the deposit; the paper's supplementary table holds it; a BMI-adjusted analysis was not done here. Zero raw sample IDs (`PA-*`/`KO-*`) and zero `< 5` personal demographic/comorbidity rows are named or tabulated here.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12968220`) reports | Independent verification on `XL-4180_raw_data.csv` | Assessment |
|---|---|---|---|
| Cohort & Olink Explore 384 QC | 92 PASC (mean 34 mo) vs 73 recovered controls; 358 passing assays | Exact match: 165 biological samples (92 vs 73), 358 PASS assays, 10 excluded by Olink batch QC, 0 sample QC warnings. | Verified exact |
| Main 26 DEPs (Table 2) | 26 DEPs (23 UP, 3 DOWN) via `OlinkAnalyze::olink_ttest` (Welch BH-FDR < 0.05) | Exact 26/26 match under unequal-variance t-tests: means and p-values match at printed precision, and adjusted p-values match to four decimal places (`0.0000` max discrepancy; `OSM` and `IL1RN` top hits, padj = 0.0019). | Reported protein list reproduces |
| Plate & well balance | Two Olink plates (no randomization procedure described) | No significant plate imbalance: PL1 54 PASC vs 34 controls, PL2 38 vs 39 (Fisher p = 0.1573); well Index MWU p = 0.4795; plate-adjusted OLS finds 28 hits (25/26 Table 2 overlap; 26/26 in `PC1`-adjusted OLS). | Balanced across plates |
| Across-plate sign & selection check | Not reported | All 26 have the same sign on both plates, as expected when proteins are selected on the pooled data (under shuffled labels, the top 26 pooled proteins agree in sign in a median of 25, and all 26 agree roughly a third of the time; panel-wide Cohen's d `rho = +0.4413`, shuffled-label p = 0.10 in a separate check). Chosen on one plate and tested on the other, 22–24 of 26 keep their sign (24/26 PL1→PL2; 22/26 PL2→PL1) and 6–7 reach p < 0.05 (7/26 PL1→PL2; 6/26 PL2→PL1); 0/26 have > 25% below LOD. | Modest cross-plate replication; pooled sign agreement expected |
| Global variation `PC1` | Methods report two recruitment and plasma-collection phases (April–May 2023 and November–December 2024, plasma frozen at −80 °C; Olink CSV records no collection period) | `PC1` (24.7% var; r = 0.978 with 13 intracellular and platelet markers) is balanced between PASC and controls (p = 0.6586; marker score p = 0.6593) and varies with sample number inside both groups (PASC rho = -0.665, p = 5.04e-13; controls rho = -0.577, p = 8.93e-8). Adjusting for `PC1` retains 26/26 published DEPs (61 total FDR hits). A blood-handling or collection-period difference is one interpretation. | Balanced across groups |
| Table 1 BMI & Table S3 disclosure | Table 1 prints BMI 26.3 ± 5.4 vs 24.3 ± 3.6, p = 0.96 (stated test: equal-variance t-test); Results/Table S3 disclose 15/26 DEPs correlate with BMI and Discussion notes BMI confounding; paper's supplementary table holds BMI | Recomputed from the paper's supplementary table in a separate check, BMI gives about 0.008 under the paper's stated equal-variance t-test (0.005–0.006 with unequal variances; 0.015 by rank test; ~2-unit gap), matching the printed summary values (equal-var p = 0.00723; Welch p = 0.00504), so the printed p = 0.96 does not match. All 15/15 BMI-linked DEPs align in sign with higher patient BMI — since 23/26 are higher in patients anyway, high agreement is expected (15/15 arises ~2% of the time by chance). BMI is not in the deposit; a BMI-adjusted analysis was not done here. | Printed BMI p-value does not match; BMI-adjusted model not run |
| Table 1 categorical Fisher 2×2 rows | Prints High ed p = 0.47, Secondary ed p = 0.18, Wave 1 p = 0.09 | Four printed p-values equal what Fisher's exact test returns if group totals (`N`) replace counts without the feature (`N - k`): High ed 0.4695 vs standard 0.0851; Secondary ed 0.1785 vs standard 0.0803; plus two further small-cell rows. This is one explanation; Wave 1 (printed 0.09 vs standard 0.0452 and alternative 0.1501) matches neither calculation. | Secondary Table 1 inconsistency |

## 2. Differential Expression Sensitivity Across Methods (358 PASS Assays)

| Statistical test | Total FDR < 0.05 | Overlap with published 26 DEPs | Notes |
|---|---:|---:|---|
| Welch t-test (BH-FDR; `OlinkAnalyze` default) | 26 | 26 / 26 | Means and p-values match at printed precision; padj matches to 4 decimal places (`0.0000` diff) |
| Student t-test (BH-FDR) | 26 | 25 / 26 | Nearly identical |
| Mann-Whitney U (BH-FDR) | 18 | 17 / 26 | Nonparametric subset |
| Plate-adjusted OLS (BH-FDR) | 28 | 25 / 26 | Plate effect minimal (no significant plate imbalance, p = 0.157) |
| `PC1`-adjusted OLS (BH-FDR) | 61 | 26 / 26 | Removing balanced `PC1` variance increases power |

## 3. Secondary Audit of Published Table 1 Summary Statistics (All Printed Cells >= 10)

| Table 1 variable | PASC (n = 92) | Controls (n = 73) | Printed p | Standard test on printed values | Alternative `[[k1, N1], [k2, N2]]` | Note |
|---|---|---|---:|---:|---:|---|
| Age (years) | 44.4 ± 10.3 | 44.5 ± 11.5 | 0.98 | 0.953 (equal-var t) | — | Matches null (Welch 0.954) |
| **BMI (kg/m²)** | **26.3 ± 5.4** | **24.3 ± 3.6** | **0.96** | **0.00723** (equal-var t) | — | Separate check on paper's supplementary table gives ~0.008 equal-var (0.005–0.006 Welch; 0.015 rank; ~2-unit gap); printed p = 0.96 does not match |
| Female sex | 74 / 92 | 60 / 73 | 0.85 | 0.8425 | 1.0000 | Standard 2×2 Fisher matches |
| **Wave 1** | **35 / 92** | **17 / 73** | **0.09** | **0.0452** | 0.1501 | Matches neither standard nor alternative 2×2 |
| Wave 2 | 22 / 92 | 18 / 73 | 1.00 | 1.0000 | 1.0000 | Matches |
| Wave 3 | 13 / 92 | 10 / 73 | 1.00 | 1.0000 | 1.0000 | Matches |
| Wave 4 (Omicron) | 22 / 92 | 28 / 73 | 0.06 | 0.0603 | 0.1500 | Standard 2×2 Fisher matches |
| **High education** | **60 / 92** | **57 / 73** | **0.47** | **0.0851** | **0.4695** | Matches alternative table to printed digit (one explanation) |
| **Secondary education** | **31 / 92** | **15 / 73** | **0.18** | **0.0803** | **0.1785** | Matches alternative table to printed digit (one explanation) |

*(Two further small-cell rows in Table 1 also match what Fisher's exact test returns if group totals replace the counts without the feature; those rows are neither named nor tabulated here because they contain cells under five.)*

## 4. Direction Alignment of Authors' 15 Table S3 BMI-Associated DEPs

All 15 of the 26 published DEPs that the authors reported as BMI-associated within PASC align in sign with a higher patient BMI — since 23 of the 26 are higher in patients anyway, high agreement is expected (15 of 15 would arise about 2% of the time by chance, `p = 0.021` exact):

- **14 positively BMI-associated proteins (all higher in PASC):** `IL1RN`, `LGALS9`, `IL6`, `AMN`, `LILRB4`, `ANGPTL2`, `NCF2`, `EPHA1`, `CLEC4D`, `OSM`, `CCL22`, `CSF3`, `IL12B`, `CST7`.
- **1 negatively BMI-associated protein (lower in PASC):** `SCGB3A2`.
