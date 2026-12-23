# Pavón et al. (2026, PLOS One Post-COVID CPET & 1H-NMR) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Figures without an asterisk are recomputed directly by `reproduce.py` from CORA Dataverse `doi:10.34810/data2900` (`PMC12956072`); figures marked with an asterisk (`*`) come from a separate independent re-derivation on the same deposit outside `reproduce.py`. Identifier columns are not loaded, and no counts under 5 or small-subset follow-up cells are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12956072`) discloses | Independent verification on `CORA doi:10.34810/data2900` | Assessment |
|---|---|---|---|
| Data availability & NMR deposit scope | Data Availability states *"All relevant data are available"* at `doi:10.34810/data2900`; text states only *"blood samples were obtained from a total of 13 patients"*; access plan mentions GDPR anonymization | `Readme.txt` labels all 4 NMR sheets (`n = 42` rows each) as PCC files; no Group column, 0 Controls, 0 Acute-COVID rows, and no shared column name linking the 42 NMR rows to the 46-row clinical table. First version of the deposit carries report dates later than the paper's analysis period in 3 of 4 files (LMWM absent in v1)*. | Comparison NMR groups absent; later lab run possible |
| 13-of-42 subset feasibility across 58 analytes | Reports 3-group medians and IQRs (`n = 13` per group) in Tables S1–S4; main text highlights lower HDL-C, glucose, sphingomyelin and higher lactate (names omega-3 only to note no significant difference) | Conditional on the 13 being among the 42 deposited rows and those values being the ones analysed: `11/58` printed PCC medians (`7/14` S3 Lipids, `4/16` S4 LMWM; 3 quoted in text [glucose, sphingomyelin, glutamine], 8 supplementary-only; other text-quoted PCC medians are not among the 11) and `17/58` median/IQR bounds (`16/58` at ±0.5%, `10` medians at ±2% and `6` at ±5%*) cannot come from any 13 of the 42 rows. S1 (`23/23`) and S2 (`5/5`) are at a similar level but not shown to be the same data (`15/28` equal no row*; no single 13-row subset fits all 23 S1 medians within ±5%*). Under sampling from the same population and assay, ~0.8/58 medians fail on average (`>= 7` in S3 or `>= 4` in S4 each ~0.2% of simulations*); printed control medians are feasible for `41/56` analytes*. | Same population/assay poor fit; different run not excluded |
| Cross-group scale & schema consistency | Table S1 (not in main text) prints `LDL-P/HDL-P`: Control `4.11`, COVID `3.34`, PCC `0.05` (`p < 0.001`); `. [.]` for `PLA`, `Glycerol`, `Threonine` in missing groups | CORA molar `LDL-P / (HDL-P × 1,000)` median is `0.0468 [0.0424–0.0543]` (matches PCC `0.05`); ratio of printed Control and COVID medians gives `0.0336` and `0.0483`, so those Table S1 cells are about `120×` and `70×` what their printed medians imply (cause unknown). CORA Lipid lacks `PLA`/`TG`; CORA LMWM contains `Acetate`/`Histidine`/`Proline`/`Pyruvate` absent from S4. | Control & COVID ratio cells ~120× and ~70× implied medians; cause unknown |
| Table 2 Control Obesity vs BMI | Control `n = 13`: Obesity `10 (76.9%)`, BMI `28.6 [25.0–29.0]`; paper gives no definition of obesity | If obesity means `BMI >= 30`, `x_(4) >= 30` forces `Median >= 30.0` and `Q3 >= 30.0` across all 9 Hyndman–Fan R quantile rules with rounding (`9/9` inconsistent). In the 46-patient clinical table, the authors' own obesity flag differs from `BMI >= 30` in 10 patients*, so it was not computed from BMI. | Inconsistent under BMI >= 30; obesity definition unstated |
| Sample-size power, review disclosure & Visit-1 Table 1 | Acknowledges small NMR sample size (`n = 13`/group); notes random forest was *"not part of the final analysis"*; reports Table 1 (`n = 46`) | `MDE80` for `n = 13 vs 13` is `Cohen's d = 1.146`. All 12 continuous Visit-1 means/SDs reproduce cleanly (Age `48.83` printed as `48`, respiratory symptoms `82.61%` printed as `82.10%`); Visit-1 CPET shows `RER >= 1.10` in `82.6%` and peak HR `< 85%` predicted in `69.6%`. | Visit-1 Table 1 holds; low NMR power |
| Second-visit clinical rows | Notes assessment *"was extended throughout 2023"*; does not analyse second-visit measurements | Same CORA clinical CSV contains second-visit values that were higher in those re-tested: handgrip `+2.18 kg` (`n = 28`, Wilcoxon `p = 8.5e-5`) and 6MWT `+51.3 m` (`n = 27`, Wilcoxon `p = 0.00021`); a small subset also completed repeat CPET and a few participants had a third visit. Re-tested subset only, no comparison group. | Higher second-visit values in re-tested subset (no comparison group) |

## 2. All 11 Non-Feasible Medians (Conditional 13-of-42 PCC Subset Check)

If the 13 analysed PCC patients are among the 42 deposited rows and the deposited values are those the paper analysed, the sample median `x_(7)` requires at least 7 rows `<=` the printed median and at least 7 rows `>=` it (and `Q1`/`Q3` require at least 4 rows beyond each quartile). The table below lists all 11 analytes (3 quoted in the paper's text — Glucose, Sphingomyelin, and Glutamine — and 8 supplementary-only; the other post-COVID medians quoted in the text are not among these 11) that fail under both exact values and half-unit printed rounding tolerance (`half-ULP`). Nine of the 11 printed medians are lower than the deposited median and two (`LPC`, `Glycerol`) are higher; routine GDPR perturbation would not be expected to produce a shift mostly in one direction, though it is not excluded.

| Table | Analyte | Quoted in main text? | CORA median (`n = 42`) | Published PCC median (`n = 13`) | Direction tested | Strict count (of 42) | Half-ULP count (of 42) | Needed for `n = 13` |
|---|---|---|---:|---:|---|---:|---:|---:|
| S4 | Glucose (µM) | Yes | 4,423.3 | 3,054 | `<= 3,054` | < 5 | < 5 | >= 7 |
| S3 | DHA (mM) | Supp-only | 0.181 | 0.11 | `<= 0.11` | < 5 | < 5 | >= 7 |
| S3 | LPC (mM) | Supp-only | 0.580 | 0.76 | `>= 0.76` | < 5 | < 5 | >= 7 |
| S4 | Glycerol (µM) | Supp-only | 38.7 | 125 | `>= 125` | < 5 | < 5 | >= 7 |
| S3 | AA+EPA (mM) | Supp-only | 1.665 | 1.12 | `<= 1.12` | < 5 | < 5 | >= 7 |
| S3 | Sphingomyelin (mM) | Yes | 0.952 | 0.81 | `<= 0.81` | 5 | 5 | >= 7 |
| S3 | SFA (mM) | Supp-only | 9.211 | 7.92 | `<= 7.92` | 5 | 5 | >= 7 |
| S3 | w9 fatty acids (mM) | Supp-only | 3.942 | 2.79 | `<= 2.79` | 5 | 5 | >= 7 |
| S3 | w3 fatty acids (mM) | Supp-only | 0.341 | 0.24 | `<= 0.24` | 5 | 6 | >= 7 |
| S4 | Glutamine (µM) | Yes | 409.1 | 346 | `<= 346` | 5 | 5 | >= 7 |
| S4 | Creatine (µM) | Supp-only | 59.8 | 42.0 | `<= 42.0` | 6 | 6 | >= 7 |

For Glucose, fewer than 5 of 42 deposited PCC rows fall at or below the printed PCC upper quartile (`3,588 µM`, CORA IQR `4,215.1–4,969.0 µM`). At wider tolerances, 10 of 58 medians still fail at ±2% and 6 of 58 at ±5%*.

Panel-by-panel summary across all 58 matched analytes:

| Panel | Matched analytes | Median fails (strict / half-ULP) | Median-or-IQR fails (half-ULP / ±0.5%) | Notes (independent re-derivation*) |
|---|---:|---:|---:|---|
| S1 Lipoproteins | 23 | 0 / 0 | 2 / 1 | At a similar level; no single 13-row subset matches all 23 medians even within ±5%* |
| S2 Glycoproteins | 5 | 0 / 0 | 0 / 0 | Together with S1, 15 of 28 medians equal no deposited row* |
| S3 Lipids | 14 | 7 / 7 | 10 / 10 | >= 7 failures occurs in ~0.2% of same-population simulations* |
| S4 Low-molecular-weight metabolites | 16 | 4 / 4 | 5 / 5 | >= 4 failures occurs in ~0.2% of same-population simulations* |
| **Total** | **58** | **11 / 11** | **17 / 16** | Expected ~0.8/58 under same population/assay*; printed control medians feasible for 41/56* |

*(The six additional quartile-only failures under half-ULP rounding are `Medium HDL-P`, `HDL-Z` [passes ±0.5% slack], `EC`, `FC`, `w6w7`, and `Tyrosine`.)*

## 3. Table 1 Visit-1 Continuous Reproduction (`n = 46`) & Second-Visit Clinical Rows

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

Second-visit paired values present in the clinical CSV but not analysed in the paper (`n > 5`; re-tested subset only, no comparison group; a small subset also completed repeat CPET and a few participants had a third visit):

| Longitudinal metric | Paired `n` | Visit-1 mean | Visit-2 mean | Mean change | Paired t p | Wilcoxon p |
|---|---:|---:|---:|---:|---:|---:|
| Dynamometry (kg) | 28 | 21.72 | 23.90 | +2.18 | 0.000461 | 8.54e-5 |
| 6MWT Distance (m) | 27 | 447.04 | 498.33 | +51.30 | 3.29e-5 | 0.000205 |
