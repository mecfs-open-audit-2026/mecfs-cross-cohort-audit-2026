# Alshahrani et al. (2026, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `Zenodo 17563203` (`Raw_Data_Long_COVID.xlsx`, version record `17563204`) and the published Tables 1–4 of `DOI 10.1371/journal.pone.0354593` (`PMC13472418`). Zero raw IDs, individual min–max bounds, `< 5` cells, or `< 5` complements are printed.

## 1. Disclosures & Scope vs. Independent Verification

| Audit item | Paper (`PMC13472418`) statement or disclosure | Independent verification | Assessment |
|---|---|---|---|
| Data availability | States datasets generated and analyzed during the study are public at `Zenodo 17563203`; no synthesis or privacy perturbation mentioned | `Raw_Data_Long_COVID.xlsx` (`128 × 18`) matches 30/30 Table 2–3 means (`< 9.4e-4`) and population SDs (`ddof = 0`, `< 5.3e-4`), omits 9 Table 1 variables, and adds 2 unreported rotation columns | Origin of workbook undocumented; cannot reproduce correlations or regression |
| Normality & variance checks | States SPSS v24 Shapiro–Wilk and Levene `p > 0.05` across continuous outcomes | `0/30` Shapiro–Wilk `p < 0.05` and `0/15` Levene `p < 0.05` on the workbook, while sample SD (`ddof = 1`) exceeds published SD by `1.0079×` (`sqrt(64/63)`) | Consistent with columns rescaled to target `ddof = 0` summary stats |
| Within-LC correlations | Reports 12 strong within-LC Pearson correlations (`|r| = 0.39–0.52`, `p <= 0.005`) | Within LC (`136` pairs): `mean r = -0.0175`, `SD = 0.1262` (null `0.1260`, KS `p = 0.271`, `0/136` BH-FDR `min q = 0.652`); `11/12` `p > 0.15`, `4/12` reverse sign | Deposited columns show no within-group covariance |
| Table 4 regression | `Adj R² = 0.53`, `F(7, 56) = 11.42`, `p < 0.001`, VIF `1.28–2.34`, 7/7 `p <= 0.030` | Workbook LC OLS: `Adj R² = -0.0134`, `F(7, 56) = 0.881`, `p = 0.527`, VIF `1.021–1.117`, `0/7` `p < 0.15`; pooled `n = 128` `Adj R² = 0.071` | Fails to reproduce; internal `Beta` weights also conflict with `B × SD_X / SD_Y` |
| Study-design limitations | Authors disclose cross-sectional design, self-report scales, moderate ambulatory cohort, and unmeasured activity/medication/deconditioning | Limitations are fairly stated, but do not address workbook non-reproducibility or internal Table 1–4 discrepancies | Requires original unperturbed dataset and SPSS logs |

## 2. Direct Replication of All 12 Published Within-Long COVID Correlations (`n = 64`)

| # | Pair | Published `r` (`p`) | Exact `p` at `n = 64` | Workbook LC `r` (`p`) | Sign reversed? |
|---|---|---:|---:|---:|---|
| 1 | Trunk Flexion ROM vs Sway Area EC Foam | `-0.42` (`0.002`) | `0.00055` | `-0.1344` (`0.2895`) | No |
| 2 | Trunk Extension ROM vs Stability Index | `+0.45` (`0.001`) | `0.00019` | `-0.1798` (`0.1551`) | Yes |
| 3 | Trunk Extensor Strength vs Stability Index | `+0.52` (`<0.001`) | `0.00001` | `-0.0680` (`0.5933`) | Yes |
| 4 | Trunk Extensor Strength vs Sway Area EC Foam | `-0.41` (`0.003`) | `0.00077` | `-0.2955` (`0.0177`) | No (`q = 0.652`; EC Firm `r = -0.029`) |
| 5 | Trunk Flexor Strength vs Stability Index | `+0.48` (`<0.001`) | `0.00006` | `+0.0917` (`0.4710`) | No |
| 6 | Trunk Flexor Strength vs Sway Velocity | `-0.39` (`0.005`) | `0.00144` | `+0.0510` (`0.6890`) | Yes |
| 7 | FSS vs Sway Velocity | `+0.46` (`0.001`) | `0.00013` | `+0.0672` (`0.5979`) | No |
| 8 | PROMIS Fatigue vs Sway Area EC Foam | `+0.48` (`0.001`) | `0.00006` | `+0.0362` (`0.7765`) | No |
| 9 | Pain Pressure Threshold vs Sway Area EC Foam | `-0.44` (`0.002`) | `0.00027` | `-0.0597` (`0.6391`) | No |
| 10 | Pain Interference vs Stability Index | `-0.40` (`0.004`) | `0.00106` | `-0.0294` (`0.8177`) | No |
| 11 | FSS vs Trunk Flexor Strength | `-0.42` (`0.003`) | `0.00055` | `+0.0750` (`0.5560`) | Yes |
| 12 | SF-36 Physical Function vs Sway Velocity | `-0.51` (`<0.001`) | `0.00002` | `-0.1534` (`0.2262`) | No |

Across all 9 correlations reporting exact `p`-values, the published `p`-values are `3.46×` to `16.73×` larger than the exact two-tailed `t(62)` value for `n = 64`.

## 3. Table 4 Multiple Linear Regression & Internal Standardized-`Beta` Audit

| Predictor (`SD_Y = 5.67`) | Published `B` | Published `Beta` | Exact `B × SD_X / SD_Y` | Ratio (`Implied SD_Y`) | Workbook LC `Beta` (`p`) |
|---|---:|---:|---:|---:|---:|
| Trunk Flexor Strength | `+0.028` | `+0.31` | `+0.1059` | `2.93×` (`1.94`) | `+0.119` (`0.3786`) |
| Trunk Extensor Strength | `+0.032` | `+0.34` | `+0.1336` | `2.55×` (`2.23`) | `-0.082` (`0.5301`) |
| Trunk Flexion ROM | `-0.056` | `-0.29` | `-0.0670` | `4.33×` (`1.31`) | `+0.132` (`0.3274`) |
| FSS Score | `-0.421` | `-0.38` | `-0.0765` | `4.97×` (`1.14`) | `+0.183` (`0.1589`) |
| Pain Pressure Threshold | `+0.215` | `+0.22` | `+0.0246` | `8.93×` (`0.64`) | `+0.041` (`0.7578`) |
| PROMIS Fatigue T-score | `-0.138` | `-0.26` | `-0.1908` | `1.36×` (`4.16`) | `-0.039` (`0.7676`) |
| SF-36 Physical Function | `+0.112` | `+0.28` | `+0.2064` | `1.36×` (`4.18`) | `+0.158` (`0.2408`) |

## 4. Within-Group Duplicate-Construct Pairs, Internal Table 1/3 Mismatches & Digit Distribution

- **Duplicate-construct pairs inside the workbook:** `FSS` vs `PROMIS Fatigue` (LC `r = +0.038, p = 0.766`; HC `r = +0.103, p = 0.418`), `Trunk Rotation Left` vs `Right` (LC `r = +0.066, p = 0.602`; HC `r = -0.001, p = 0.992`), `Sway Area EO Foam` vs `EC Foam` (LC `r = +0.021, p = 0.869`), `Sway Area EC Foam` vs `Stability Index` (LC `r = +0.135, p = 0.289`), and `Trunk Flexor` vs `Extensor Strength` (LC `r = +0.083, p = 0.515`).
- **Internal Table 1 & Table 3 `t`/`p` checks from published Means/SDs (`n = 64`/group):** Table 1 `SBP` exact `t = 1.831, p = 0.0695` (published `0.045`); `HR` exact `t = 2.145, p = 0.0339` (published `0.083`). Table 3 `FSS` published `t = 16.34` vs `19.02` from published stats (`18.87` workbook `ddof = 1`); `SF-36` `-10.21` vs `-10.92`; `Pain Interference` `13.87` vs `14.75`.
- **Privacy-safe scale-bound & scoring-grid summary (zero individual min–max values, `< 5` counts, or per-scale breakdowns printed):** Across all four bounded instruments combined (`FSS` `[1, 7]`, `SF-36 Physical Function` `[0, 100]`, `Pain Interference` `[0, 10]`, and `Stability Index` `[0, 100]`), `18` entries lie outside valid instrument ranges (reported only as one combined four-scale total; combined FSS IQR `2.38–5.67`, combined SF-36 IQR `63.76–82.27`). For scoring-grid granularity, only `12 of 128` FSS values sit on a 2-decimal rounded `k/9` scoring step, and fewer than 5 of 128 SF-36 Physical Function entries (`> 95%` non-multiples of 5) sit on the standard 5-point increment.
- **Adjacent fractional digits (`|d1 - d2| == 1`):** `79 of 90` (`87.8%` vs `18%` uniform null, exact one-sided binomial `p = 7.09e-47`) deduplicated Means and SDs across Tables 1–3 (`77 of 90` non-zero adjacent, `85.6%` vs `16%`, `p = 9.17e-48`; `87 of 102` including the 3 repeated Table 1/3 rows, `85.3%`, `p = 2.99e-49`). Unreported workbook rotation columns also show rounded `ddof = 0` Means/SDs `36.12 ± 4.21`, `39.23 ± 4.56`, `35.98 ± 4.56`, and `38.90 ± 4.34`.

## 5. Exact `MDE80` Power Bounds (`80%` Power, Two-Sided `alpha = 0.05`)

- Two-sample `t`-test (`n = 64` per group): Cohen's `d = 0.499`.
- Within-Long COVID Pearson correlation (`n = 64`): `|r| = 0.344` (`|r| = 0.442` at Bonferroni `alpha = 0.05 / 12`).
- Seven-predictor OLS omnibus `F(7, 56)` (`n = 64`): `f² = 0.253` (`R² = 0.202`).
