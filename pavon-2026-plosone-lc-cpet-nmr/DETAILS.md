# Pavón et al. (2026, PLOS One Post-COVID CPET & 1H-NMR) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from CORA Dataverse `doi:10.34810/data2900` (`PMC12956072`). Zero Biosfer Teslab barcodes, client sample IDs, individual rows, Visit-3 counts, or small (`n < 5`) clinical comorbidity cells are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12956072`) discloses | Independent verification on `CORA doi:10.34810/data2900` | Assessment |
|---|---|---|---|
| Data availability & NMR deposit scope | Data Availability states *"All relevant data are available"* at `doi:10.34810/data2900`; Study data access plan mentions GDPR anonymization | `Readme.txt` labels all 4 NMR sheets (`n = 42` rows each, identical sample ordering) as PCC files; zero Group column, zero Controls, zero Acute-COVID rows, and zero ID linkage to the 46-row clinical table. | Comparison NMR groups absent from public deposit |
| 13-of-42 subset feasibility across 58 analytes | Reports 3-group medians and IQRs (`n = 13` per group) in Tables S1–S4 | Across 58 matched analytes (`Glucose × 1,000`), `11/58` published PCC medians (`7/14` S3 Lipids, `4/16` S4 LMWM) and `17/58` median/IQR bounds (`16/58` at ±0.5% slack) are mathematically impossible for ANY 13-of-42 subset, while S1 (`23/23` medians) and S2 (`5/5` median+IQR) align closely. | S3/S4 PCC values incompatible with deposited PCC rows |
| Cross-group scale & schema consistency | Reports `S1` `LDL-P/HDL-P` Control `4.11`, COVID `3.34`, PCC `0.05` (`p < 0.001`); `. [.]` for `PLA`, `Glycerol`, `Threonine` in missing groups | CORA molar `LDL-P / (HDL-P × 1,000)` median is `0.0468 [0.0424–0.0543]` (matches PCC `0.05`); ratio of published Control/COVID medians gives `0.0336` and `0.0483` (~70–120× smaller and opposite rank). CORA Lipid lacks `PLA`/`TG`; CORA LMWM contains `Acetate`/`Histidine`/`Proline`/`Pyruvate` absent from S4. | Incompatible cross-group scale or pipeline (cause not recorded) |
| Table 2 Control Obesity vs BMI | Control `n = 13`: Obesity `10 (76.9%)`, BMI `28.6 [25.0–29.0]` | Under WHO obesity (`BMI >= 30`), `x_(4) >= 30` forces `Median >= 30.0` and `Q3 >= 30.0` across all 9 Hyndman–Fan R quantile definitions (`9/9` impossible); matches overweight+obese (`BMI >= 25.0`, `Q1 = 25.0`). | Mathematical contradiction under BMI >= 30 |
| Sample-size power & Visit-1 Table 1 | Acknowledges small NMR sample size (`n = 13`/group); reports cross-sectional Table 1 (`n = 46`) | `MDE80` for `n = 13 vs 13` is `Cohen's d = 1.146`. All 12 continuous Visit-1 means/SDs reproduce cleanly (Age `48.83` printed as `48`, respiratory symptoms `82.61%` printed as `82.10%`); Visit-1 CPET shows maximal effort (`RER >= 1.10` in `82.6%`) and chronotropic incompetence (`69.6% < 85%` predicted max HR). | Visit-1 Table 1 holds; low NMR power |
| Unreported Visit-2 follow-up | Manuscript frames cohort as cross-sectional with no longitudinal follow-up reported | Same CORA clinical CSV contains paired Visit-2 measurements showing recovery in handgrip (`+2.18 kg, n = 28, Wilcoxon p = 8.5e-5`), 6MWT (`+51.3 m, n = 27, Wilcoxon p = 0.00021`), and CPET VO2max (`+6.0 ml/kg/min, n = 5, paired t p = 0.023`). | Unreported physical recovery in same deposit |

## 2. All 11 Median-Impossible Analytes (13-of-42 PCC Subset Theorem)

For any 13-row subset drawn from the 42 deposited PCC rows, the sample median `x_(7)` requires at least 7 rows `<=` the published median and at least 7 rows `>=` it (and `Q1`/`Q3` require at least 4 rows beyond each quartile). Table below lists all 11 analytes whose published PCC median is strictly impossible under both exact values and half-unit printed rounding tolerance (`half-ULP`).

| Table | Analyte | CORA median (`n = 42`) | Published PCC median (`n = 13`) | Direction tested | Strict count (of 42) | Half-ULP count (of 42) | Needed for `n = 13` |
|---|---|---:|---:|---|---:|---:|---:|
| S4 | Glucose (µM) | 4,423.3 | 3,054 | `<= 3,054` | 0 | 0 | >= 7 |
| S3 | DHA (mM) | 0.181 | 0.11 | `<= 0.11` | 0 | 0 | >= 7 |
| S3 | LPC (mM) | 0.580 | 0.76 | `>= 0.76` | 1 | 1 | >= 7 |
| S4 | Glycerol (µM) | 38.7 | 125 | `>= 125` | 2 | 2 | >= 7 |
| S3 | AA+EPA (mM) | 1.665 | 1.12 | `<= 1.12` | 2 | 3 | >= 7 |
| S3 | Sphingomyelin (mM) | 0.952 | 0.81 | `<= 0.81` | 5 | 5 | >= 7 |
| S3 | SFA (mM) | 9.211 | 7.92 | `<= 7.92` | 5 | 5 | >= 7 |
| S3 | w9 fatty acids (mM) | 3.942 | 2.79 | `<= 2.79` | 5 | 5 | >= 7 |
| S3 | w3 fatty acids (mM) | 0.341 | 0.24 | `<= 0.24` | 5 | 6 | >= 7 |
| S4 | Glutamine (µM) | 409.1 | 346 | `<= 346` | 5 | 5 | >= 7 |
| S4 | Creatine (µM) | 59.8 | 42.0 | `<= 42.0` | 6 | 6 | >= 7 |

For Glucose, only 2 of 42 deposited PCC rows even fall at or below the published PCC upper quartile (`3,588 µM`, CORA IQR `4,215.1–4,969.0 µM`).

Panel-by-panel summary across all 58 matched analytes:

| Panel | Matched analytes | Median impossible (strict / half-ULP) | Median-or-IQR impossible (half-ULP / ±0.5%) |
|---|---:|---:|---:|
| S1 Lipoproteins | 23 | 0 / 0 | 2 / 1 |
| S2 Glycoproteins | 5 | 0 / 0 | 0 / 0 |
| S3 Lipids | 14 | 7 / 7 | 10 / 10 |
| S4 Low-molecular-weight metabolites | 16 | 4 / 4 | 5 / 5 |
| **Total** | **58** | **11 / 11** | **17 / 16** |

*(The six additional quartile-only failures under half-ULP rounding are `Medium HDL-P`, `HDL-Z` [passes ±0.5% slack], `EC`, `FC`, `w6w7`, and `Tyrosine`.)*

## 3. Table 1 Visit-1 Continuous Reproduction (`n = 46`) & Unreported Visit-2 Follow-Up

| Variable (Visit 1, `n = 46`) | CORA mean ± SD | Published Table 1 mean ± SD |
|---|---:|---:|
| Age (years) | 48.83 ± 12.37 | 48.00 ± 12.40 |
| BMI (kg/m²) | 27.93 ± 5.37 | 27.93 ± 5.37 |
| 6MWT Distance (m) | 437.04 ± 113.47 | 437.04 ± 113.47 |
| 6MWT HR (bpm) | 112.15 ± 14.15 | 112.15 ± 14.15 |
| 6MWT SpO2 (%) | 97.50 ± 1.44 | 97.50 ± 1.44 |
| Dynamometry (kg) | 22.41 ± 7.10 | 22.41 ± 7.10 |
| CPET Max HR (bpm) | 133.09 ± 24.47 | 133.09 ± 24.47 |
| CPET Max HR (% pred) | 76.11 ± 11.55 | 76.11 ± 11.55 |
| CPET Load (W) | 86.02 ± 49.05 | 86.02 ± 49.05 |
| CPET Load (% pred) | 55.37 ± 27.32 | 55.37 ± 27.32 |
| CPET VO2max (ml/kg/min) | 17.30 ± 9.12 | 17.30 ± 9.12 |
| CPET VO2max (% pred) | 61.28 ± 23.60 | 61.28 ± 23.60 |

Unreported Visit-1 to Visit-2 paired changes (`n >= 5` for all rows; Visit-3 omitted due to `n < 5`):

| Longitudinal metric | Paired `n` | Visit-1 mean | Visit-2 mean | Mean change | Paired t p | Wilcoxon p |
|---|---:|---:|---:|---:|---:|---:|
| Dynamometry (kg) | 28 | 21.72 | 23.90 | +2.18 | 0.000461 | 8.54e-5 |
| 6MWT Distance (m) | 27 | 447.04 | 498.33 | +51.30 | 3.29e-5 | 0.000205 |
| CPET VO2max (ml/kg/min) | 5 | 16.20 | 22.20 | +6.00 | 0.0231 | 0.125 |
| CPET VO2max (% pred) | 5 | 60.60 | 81.00 | +20.40 | 0.0402 | 0.125 |
| CPET Max HR (bpm) | 5 | 130.20 | 152.00 | +21.80 | 0.0498 | 0.0625 |
| CPET Max HR (% pred) | 5 | 72.60 | 85.00 | +12.40 | 0.0392 | 0.0625 |
| CPET METs | 5 | 4.63 | 6.34 | +1.71 | 0.0230 | 0.125 |
