# Detailed Verification Notes — Ljungström / Oltra et al. (Nov 2026)

Technical supplement to [README.md](README.md). All figures below reproduce live in
< 4 s via [`reproduce.py`](reproduce.py) directly from bioRxiv supplementary workbook
`media-1.xlsx` (462 KB: `S1_RawData_Demographics`, `S3` NTA, `S12` raw/post-outlier
AlphaScreen wells, `S12_CombinedAUC`/`Pred`, and `S13_All correlations`).

## 1. Four-Step Sensitivity Across All 60 Pairwise AlphaScreen Tests (5 Groups x 6 Markers)

Duplicate-well `ICC_log10` across n = 49–50 patients is low across all six markers
(`CD74` = 0.047, `CD13` = 0.153, `CX3CR1` = 0.208, `ACE1` = 0.210, `CD41/61` = 0.334,
`CD63` = 0.341). Outlier removal deleted 75 of 600 wells (12.5%), including 4 of 20
(20%) HC wells vs 0 of 20 (0%) `LC-19` wells in `CD41/61`.

| Statistical regime (60 pairwise MWU tests; 50 for `CD63` ratio) | Total hits (p < 0.05) | `ME/CFS` vs `HC` | `LC-19` vs `HC` | `CD41/61` `ME/CFS` vs `HC` |
|---|---:|---:|---:|---:|
| Published (pseudorep n <= 20 + post-outlier, unadj) | 18 / 60 | 1 / 6 | 5 / 6 | p = 0.0081 |
| No outlier deletion (pseudorep n = 20, pre-outlier) | 8 / 60 | 0 / 6 | 0 / 6 | p = 0.0565 (NS) |
| Patient-level (n = 10/grp) post-outlier (unadj) | 7 / 60 | 0 / 6 | 2 / 6 | p = 0.0725 (NS) |
| Patient-level (n = 10/grp) pre-outlier (unadj) | 1 / 60 (< 3.0 chance) | 0 / 6 | 0 / 6 (p = 0.241–0.791) | p = 0.0539 (NS) |
| Patient-level (n = 10/grp) pre-outlier + BH-FDR (q < 0.05) | 0 / 60 (min q = 0.980) | 0 / 6 | 0 / 6 | q = 0.980 |
| Patient-level `Marker / CD63` (NTA cancelled, BH-FDR) | 0 / 50 (min q = 0.234) | 0 / 5 | 0 / 5 (p = 0.308–0.850) | q = 0.234 |

- **NTA pseudoreplication and shared `1 / NTA_conc` denominator:** NTA treated 5 video
  captures per sample as n = 40–50 per group (`LC-19` had 40 / 5 = 8 samples). Mean
  `LC-19` NTA concentration (`2.86 x 10^7`) is 7.04-fold lower than HC (4.91- to
  25.22-fold lower than ME/CFS, COD, and FM). Dividing all 6 AlphaScreen markers by
  `NTA_conc` produces median off-diagonal patient-level Spearman rho = 0.763 (range
  0.571–0.956; `CX3CR1` vs `ACE1` rho = 0.956).

## 2. Classifier AUC Discrepancy (0.914 vs Table S12), Patient CV, and Age Baseline

| Classifier / baseline (`LC-19` vs all other) | In-sample / sheet AUC | 20x5-fold patient CV | Patient LOOCV |
|---|---:|---:|---:|
| Preprint Abstract / Fig 4B claim ("See Supplementary Table S12") | 0.914 (+0.189 above S12) | — | — |
| Own `S12_CombinedAUC_PostOutlier` (n = 73 wells, verified from `S12_CombinedPred`) | 0.7253 (0.550–0.901) | — | — |
| Own `S12_CombinedAUC_PreOutlier` (n = 97 wells, verified from `S12_CombinedPred`) | 0.6957 (0.544–0.847) | — | — |
| Patient-level (n = 50) linear 6-marker logistic (exact `S12` scale) | 0.7325 | 0.4316 +/- 0.0838 | 0.0825 |
| Patient-level (n = 50) `log1p` 6-marker logistic | 0.7600 | 0.6372 +/- 0.0595 | 0.5950 |
| Patient-level (n = 50) `log2` 5-marker `CD63`-ratio (NTA cancelled) | 0.7500 | 0.6115 +/- 0.0656 | 0.5700 |
| Age alone (`LC-19` youngest, n = 47) | 0.7554 (MWU p = 0.0144) | 0.7554 | 0.7554 |

- **Demographics and `S13` clinical correlations:** `LC-19` BMI is 100% missing
  (10 of 10), and ME/CFS BMI is +5.17 kg/m² higher than HC (29.47 vs 24.30, Welch
  p = 0.0156). In `S13`, 69 of 1,296 clinical correlations (5.32%) reach nominal
  p < 0.05 versus 5.0% expected by chance, and 0 of 1,296 pass global BH-FDR (min
  q = 0.362).
