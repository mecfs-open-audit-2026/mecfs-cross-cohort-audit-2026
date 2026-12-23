# Detailed Verification Tables: Oliván-Blázquez et al. (2024) & Vélez-Santamaría et al. (2023)

Full technical output backing [README.md](README.md), recomputed directly from
[`Zenodo 8211331`](https://zenodo.org/records/8211331) (`ARALONGCOV_22_english.csv`) and
companion [`Zenodo 18828128`](https://zenodo.org/records/18828128)
(`ARALONGCOV_FINAL_21.xlsx`). Zero individual rows, participant IDs, biobank IDs, dates of
birth, or clinical sub-counts below 5 are shown. Research use only; not clinical advice.

## 1. Unsupervised Two-Grid Luminex Partition (`Zenodo 8211331`, n = 169 of 170)

Connecting any two rows that share an exact non-zero 4-decimal readout on any of the 11
Luminex cytokines (`TNF-alpha`, `IL-6`, `IL-8`, `IFN-beta`, `IL-10`, `IFN-gamma`, `IL-4`,
`IL-2`, `IFN-alpha`, `IL-28B`, `CXCL10`) partitions all 169 non-missing Luminex samples
into two completely disconnected components without using diagnosis labels or any
hardcoded calibration values:

- **Grid 1 (n = 82):** 74 Long COVID (`PCC`), 8 recovered controls (`IL-10` median step
  ~0.1240 pg/mL across 26 unique non-zero levels).
- **Grid 2 (n = 87):** 11 Long COVID (`PCC`), 76 recovered controls (`IL-10` median step
  ~0.0927 pg/mL across 18 unique non-zero levels).
- **Cross-grid overlap:** 0 mixed samples and 0 of 591 shared non-zero numeric values
  across all 11 Luminex cytokines.
- **Exact two-sided Fisher test (Grid × Group):** odds ratio 63.9, p = 2.53e-26.
- **Shown vs inferred:** The exact two-grid partition and 0/591 shared-value separation
  are directly observed in `Zenodo 8211331`; two unbalanced 96-well Luminex standard-curve
  plate runs (n = 82 and n = 87) is inferred because plate IDs are not recorded in the file.

## 2. Full 16-Marker Within-Grid and Grid-Adjusted Regression Table (`rank(Y) ~ PCC + Grid`)

| Marker | Platform | Unadj MWU p | Grid 1 Med (P vs R, p) | Grid 2 Med (P vs R, p) | Grid-Adj PCC p | Grid p | Shared Non-Zero Values |
|---|---|---:|---|---|---:|---:|---:|
| `IL-10` (headline) | Luminex | 9.03e-17 | 3.486 vs 3.610 (0.724) | 0.929 vs 0.743 (0.558) | 0.9648 | 6.27e-24 | 0 / 44 |
| `IFN-alpha` | Luminex | 9.83e-14 | 2.399 vs 2.508 (0.238) | 0.828 vs 1.035 (0.052) | 0.0249 (lower) | 7.46e-29 | 0 / 37 |
| `IL-4` | Luminex | 6.96e-11 | 1.941 vs 2.049 (0.987) | 0.749 vs 0.842 (0.655) | 0.5556 | 3.05e-13 | 0 / 31 |
| `IFN-gamma` | Luminex | 3.15e-06 | 2.914 vs 2.914 (0.831) | 1.642 vs 1.642 (0.351) | 0.5926 | 1.27e-06 | 0 / 33 |
| `IFN-beta` | Luminex | 1.19e-05 | 5.669 vs 5.315 (0.962) | 4.072 vs 4.072 (0.726) | 0.6954 | 1.31e-05 | 0 / 23 |
| `TNF-alpha` | Luminex | 7.24e-02 | 1.355 vs 1.290 (0.736) | 1.020 vs 1.148 (0.246) | 0.2378 | 2.78e-03 | 0 / 60 |
| `IL-8` | Luminex | 8.92e-01 | 3.733 vs 13.943 (0.002) | 2.294 vs 3.044 (0.059) | 0.0006 (lower) | 2.03e-05 | 0 / 119 |
| `IL-2` | Luminex | 1.37e-01 | 1.199 vs 1.499 (0.070) | 0.757 vs 0.909 (0.687) | 0.1032 | 9.47e-04 | 0 / 26 |
| `IL-6` | Luminex | 1.46e-01 | 0.487 vs 0.487 (0.775) | 0.430 vs 0.430 (0.923) | 0.7384 | 4.52e-01 | 0 / 34 |
| `IL-28B` | Luminex | 9.71e-01 | 2.044 vs 2.044 (0.276) | 3.015 vs 3.015 (0.838) | 0.3844 | 2.76e-01 | 0 / 22 |
| `CXCL10` | Luminex | 9.69e-01 | 10.352 vs 9.421 (0.477) | 9.838 vs 10.570 (0.583) | 0.9686 | 9.86e-01 | 0 / 162 |
| `αGAD` | Hospital immuno | 1.34e-07 | 5.960 vs 5.965 (0.415) | 5.700 vs 5.315 (0.060) | 0.0280 | 6.26e-02 | 12 / 131 |
| `K+` | Hospital biochem | 1.36e-04 | 4.200 vs 4.400 (0.271) | 4.300 vs 4.400 (0.066) | 0.0313 (lower) | 6.89e-01 | 12 / 14 |
| `CD56-CD16bright` | Flow cytometry | 1.35e-05 | 1.420 vs 2.980 (0.022) | 1.900 vs 2.190 (0.454) | 0.0197 (lower) | 4.17e-01 | 13 / 127 |
| `Antithrombin III` | Hospital coag | 2.39e-04 | 104.0 vs 96.5 (0.143) | 106.0 vs 96.0 (0.093) | 0.0273 | 8.63e-01 | 30 / 52 |
| `IGFBP3` | Hospital immuno | 2.86e-04 | 6.600 vs 6.200 (0.449) | 5.500 vs 5.700 (0.808) | 0.6083 | 1.40e-02 | 25 / 49 |

## 3. Classifier Cross-Validation Across 9 Model Families (10×5-Fold Repeated Stratified CV)

All nine models (`LogReg_L2_scaled`, `LogReg_weakReg_scaled`, `LogReg_unscaled`,
`RF_200`, `SVM_RBF`, `SVM_Linear`, `LDA`, `GaussianNB`, `MLP_16`) use in-fold median
imputation and scaling. In the grid-adjusted evaluation, `IL-10` is standardized within
Grid 1 and Grid 2 using training-fold medians and standard deviations only (zero fold
leakage).

| Feature set | Sample size | Accuracy range (9 models) | AUC range (9 models) | LogReg L2 (Acc / AUC) | LogReg weak (Acc / AUC) | RF-200 (Acc / AUC) |
|---|---:|---|---|---|---|---|
| Pure Grid-1/Grid-2 rule alone (zero biology) | 169 (170) | 88.76% (88.82% all 170) | — | Sens 87.06%, Spec 90.48% | FN = 11, FP = 8 | Matches Table 4 (88.23%, 13 FN, 6 FP) |
| 4 published markers (`Zenodo 8211331`) | 170 | 79.06%–87.59% | 0.874–0.913 | 87.24% / 0.913 | 87.59% / 0.913 | 81.76% / 0.874 |
| 4 published markers complete cases | 152 | 79.03%–87.57% | 0.875–0.920 | 87.36% / 0.918 | 87.57% / 0.920 | 81.60% / 0.875 |
| `IL-10` alone | 170 | 81.47%–84.12% | 0.859–0.876 | 82.94% / 0.869 | 83.06% / 0.869 | 81.47% / 0.859 |
| 3 non-Luminex markers (no `IL-10`) | 170 | 54.35%–72.59% | 0.686–0.793 | 69.35% / 0.773 | 72.59% / 0.791 | 67.59% / 0.763 |
| 4 markers + fold-safe within-grid `IL-10` | 170 | 54.76%–70.65% | 0.681–0.789 | 66.29% / 0.761 | 70.65% / 0.787 | 70.06% / 0.789 |
| Companion `Zenodo 18828128` 4 markers (shifted `IL10`) | 170 | 54.53%–76.12% | 0.703–0.832 | 69.88% / 0.768 | 72.41% / 0.785 | 76.12% / 0.832 |

Additional checks:
- **Out-of-fold error alignment (5-fold `LogReg_weakReg_scaled` on 4 published markers):**
  88.24% accuracy (`TP = 71, FN = 14, FP = 6, TN = 79`); 71.4% of false negatives are
  Grid-2 patients and 100.0% (6 of 6) of false positives are Grid-1 controls.
- **200-permutation null check on 3 non-Luminex markers (`LogReg_L2_scaled`, 5-fold CV):**
  observed AUC = 0.761 versus permutation null mean 0.495 (95th percentile 0.590, empirical
  p = 0.0050).
- **Clinical reference-range check (non-zero counts below 5 suppressed):** `αGAD >= 17 U/mL`
  occurs in 5 of 84 Long COVID patients versus 0 of 85 controls (Fisher p = 0.0285);
  `K+ < 3.5 mEq/L` occurs in fewer than 5 Long COVID patients versus 0 of 85 controls;
  `K+ > 5.1 mEq/L` occurs in 0 participants overall.

## 4. Companion Dataset (`Zenodo 18828128`) and *Scientific Reports* (`PMC10645778`) Verification

| Check | Printed in `PMC10645778` / file | Exact recomputation from `Zenodo 18828128` | Assessment |
|---|---|---|---|
| Cytokine block in `ARALONGCOV_FINAL_21.xlsx` | `IL10` column | 3-block SPSS column shift: `Zenodo 8211331` `IL-10` matches `IFNgamma` (27 rows), `IFNgamma_desplazada` (77 rows), and `VAR00003` (63 rows) = 167 shifted rows vs 0 matches in `IL10` | Explains why `Zenodo 8211331` must be used for *iScience* |
| Table 4 `fss_Total` (fatigue) | t = 13.89, `"p-value (Bilateral)" = 0.066` | Student t = 13.891, p = 1.05e-29 (Welch 1.12e-29); SPSS mean-centered Levene F = 3.4189, p = 0.0662 | Levene variance-test `Sig.` copied into t-test p-value column; true group difference is huge |
| Table 4 `Fatiga_Cronica_SumaCriterios` | t = 19.60, `"p-value (Bilateral)" = 0.031` | Student t = 19.604, p = 3.62e-45 (Welch 7.09e-45); SPSS mean-centered Levene F = 4.7074, p = 0.0314 | Same SPSS Levene column transcription error |
| Stepwise regression ANOVA (`SF-12 ~ PCFS`) | `F(1, 166) = -345.081` | Exact OLS `SF12_Total ~ pfcs_Final` (n = 169): `F(1, 167) = +344.826`, R = 0.821, R² = 0.674, β = -0.821, p = 1.82e-42 (algebraic from R² = 0.6752, df2 = 166: +345.084) | F = MSR/MSE cannot be negative; minus sign carried over from β |
| Table 2 vs Results prose | Table 2: Employment < 0.001, Sick leave 0.002; prose swaps both | Chi-square on published Table 2 counts: Employment p = 5.18e-10 (< 0.001); COVID-19 sick leave p = 0.00167 (0.002) | Table 2 is right; Results prose swaps the two p-values |
| Aggregate governance metadata | `PMC10645778` Data Availability states no public consent | `Zenodo 18828128` includes `Fecha_Nacimiento` (171 non-null) and `ID_Biobanco`; `Zenodo 8211331` omits both | Aggregate-only flag; zero personal values shown |
