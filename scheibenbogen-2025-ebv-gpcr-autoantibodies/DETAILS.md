# Detailed Verification Notes — Hoheisel, Sotzny, Scheibenbogen et al. (2025, `PMC12491002`)

Technical supplement to [README.md](README.md). All results below are computed live by
[`reproduce.py`](reproduce.py) from `DataSheet1.xlsx` (88 KB open-access PMC S3
supplement containing `peptide-IgG` [N = 106] and `protein-IgG` [N = 95]). Zero sample
IDs or personal dates are emitted.

## 1. Asterisked Decimal-Comma Cells and Positivity Counts

- `DataSheet1.xlsx` (`protein-IgG`) contains 10 high-AFU cells stored as text with a
  decimal comma and trailing asterisk (`ADRA2C`: 5, and <5 each in `ADRA1D`, `PLD6`,
  `SLC24A3`, `TSPYL5`, mostly in patients with <5 in controls; no legend for `*`
  appears in the workbook; genuine `'nd'` remains missing).
- Naive `pd.to_numeric(..., errors="coerce")` silently drops those 10 cells. Stripping
  `*` and converting `,` to `.` changes all-patients-vs-HC Mann–Whitney p from
  0.0089 to 0.0115 (`ADRA2C`) and from 0.2876 to 0.2093 (`ADRA1D`), leaving panel-wide
  BH-FDR at 0 of 42 under both codings.
- Zero inflation is heavy among controls: roughly 60%–85% of control readings are exact zeros
  (`ADRA1B` 64%, `ADRA1D` 60%, `ADRA2C` ~80%), making
  `log2(AFU + 1)` linear regression a poor fit.
- Unadjusted positivity (`AFU > 0`) reproduces the paper's direction: `ADRA1B` 9/25 HC
  vs 47/69 patients (Fisher p = 0.0083); `ADRA1D` 10/25 vs 42/70 (p = 0.1040; dropped:
  p = 0.1587); `ADRA2C` 5/25 vs 38/70 (p = 0.0045; dropped: p = 0.0036; dropped
  counts omitted so masked `<5` counts cannot be recovered by subtraction).

## 2. Run-Day Separation, Within-Group Drift, and Unestimable Adjustment

- **Run-day schedule (`protein-IgG`, N = 95):** 24 of 25 controls (96%) were assayed
  across four control-only run days (7–13 June 2024; 0 of 70 patients in that window). All 70 patients were assayed across
  nine run days in the 14–28 June window (exact Fisher p = 1.28e-21; correlation with the
  13-June cut r = 0.973, R² = 0.946). One later day holds both groups (few samples).
- **Within controls alone (4 control-only run days, 7–13 June, Kruskal–Wallis):** 6 of 14
  antibodies reach p < 0.05 when asterisked cells are dropped (`ADRA1D` p = 0.0011,
  `ADRA2C` p = 0.0256, `SLC24A3` p = 0.0239, `SRRM3` p = 0.0196, `EBNA3C` p = 0.0198,
  `EBNA3B` p = 0.0340); 5 of 14 reach p < 0.05 when parsed (`ADRA1D` p = 0.0011,
  `ADRA2C` p = 0.0518).
- **Within patients alone (9 run days, diagnosis-adjusted F-test):** 7 of 14 reach
  p < 0.05 under both codings (4 of 14 at q < 0.05 parsed; 5 of 14 dropped; `BLRF2`
  p = 0.0006, `ADRA1B` p = 0.0369). Patient run-day mean SDs (`ADRA1B` 0.335, `ADRA1D`
  0.441 [0.362 dropped], `ADRA2C` 0.251 [0.230 dropped] log2) equal or exceed the
  unadjusted patient–control gaps (+0.245, +0.147 [+0.055], +0.248 [+0.210] log2).
- **Run day as the independent unit (9 patient-day medians vs 4 control-day medians,
  exact MWU):** `ADRA1B` p = 0.20, `ADRA1D` p = 0.41 (0.60 dropped), `ADRA2C` p = 0.41
  (0.60 dropped).
- **Impossibility of regression adjustment:** Ordinary OLS 95% CIs (avoiding HC3,
  which is unreliable when a coefficient rests on one mixed day with few samples)
  under `<= 14 June` are `ADRA1B` [-1.07, +0.34], `ADRA1D` [-1.39, +0.54] ([-1.25,
  +0.44] dropped), and `ADRA2C` [-0.68, +0.53] ([-0.61, +0.30] dropped). Under
  `<= 13 June` they widen to [-2.32, +0.58], [-2.29, +1.68] ([-2.17, +1.31]), and
  [-1.71, +0.78] ([-1.15, +0.63]). Every interval spans both zero and the unadjusted
  gap; adjusted FDR counts are omitted because the contrast is not estimable.

## 3. Collection Year, Multiple Testing, Severity, and Subgroup Checks

| Audit check | Observed result (parsed `*` / dropped `*`) |
|---|---|
| Ten asterisked decimal-comma AFU cells | 10 cells (`ADRA2C` 5; <5 each in `ADRA1D`/`PLD6`/`SLC24A3`/`TSPYL5`; mostly patients, <5 controls) |
| Run-day split (7–13 June vs 14–28 June 2024) | 24/25 (96%) HC on 7–13 June before any patient (0/70); one later day holds both groups (few samples); r = 0.973, R² = 0.946, Fisher p = 1.28e-21 |
| Within-control 4-day Kruskal–Wallis | 5/14 p < 0.05 parsed (`ADRA1D` p = 0.0011, `ADRA2C` 0.0518) / 6/14 dropped (`ADRA1D` 0.0011, `ADRA2C` 0.0256) |
| Within-patient 9-day diagnosis-adjusted F | 7/14 p < 0.05 both (4/14 q < 0.05 parsed / 5/14 dropped; `BLRF2` p = 0.0006) |
| Run day as unit (9 vs 4 medians) | `ADRA1B` p = 0.20, `ADRA1D` p = 0.41 (0.60), `ADRA2C` p = 0.41 (0.60) |
| Positivity (`AFU > 0`; ~60%–85% HC zeros) | `ADRA1B` 9/25 vs 47/69 (p = 0.0083); `ADRA1D` 10/25 vs 42/70 (p = 0.104; dropped p = 0.159); `ADRA2C` 5/25 vs 38/70 (p = 0.0045; dropped p = 0.0036) |
| Ordinary OLS adjusted 95% CIs (`<= 14 Jun` / `<= 13 Jun`) | `ADRA1B` [-1.07, +0.34] / [-2.32, +0.58]; `ADRA1D` [-1.39, +0.54] / [-2.29, +1.68]; `ADRA2C` [-0.68, +0.53] / [-1.71, +0.78] |
| Collection year 2023 & storage check | Nearly all controls (~87%–88%) vs <5 patients in both sheets (Fisher p = 2.17e-17); within-patient `ADRA` p = 0.082–0.871 (by-group rho -0.11 to +0.22); peptide 2023 term 0/12 (min p = 0.092); `TSPYL5` +3.89 -> +4.26 log2 (OLS 95% CI [+1.00, +7.51]) |
| Unadjusted panel-wide BH-FDR | `protein-IgG`: 0/42 (10/42 nominal parsed [min q = 0.190] / 11/42 dropped [0.172]); `peptide-IgG`: 0/36 panel-wide (6/36 nominal, min q = 0.057, 3/36 within-contrast) |
| Within-patient clinical correlations | Bell disability `|r|` <= 0.214 (p >= 0.075); fatigue `|r|` <= 0.102 (p >= 0.414) across all 3 `ADRA` GPCRs |
| Plain `pcCFS` vs `PCS` (22 vs 16; not a paper claim) | ROC AUC [95% bootstrap CI]: `ADRA1B` 0.54 [0.36, 0.73], `ADRA1D` 0.41 [0.23, 0.59] (0.43 [0.25, 0.62]), `ADRA2C` 0.47 [0.30, 0.66] (0.51 [0.33, 0.70]); shared-day stratified permutation p = 0.34–1.00 parsed (0.48–0.57 dropped) |
