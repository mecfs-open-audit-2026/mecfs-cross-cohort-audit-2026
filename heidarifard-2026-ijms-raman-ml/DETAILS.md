# Heidarifard, Moreau, Dehaes et al. (2026, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed by `reproduce.py` directly from `PMC13256881` JATS XML (`DOI 10.3390/ijms27114937`). No individual-level Raman spectra or modeling scripts are publicly deposited. No small counts or range ends are printed.

## 1. Demographics-Only Baseline Discrimination (No Raman Features)

- **Baseline imbalances (`Table 1`, `N = 160`):**
  - Sex: ME `100/115` female (`87.0%`) vs HC `28/45` female (`62.2%`); `OR = 4.05`, Pearson `χ² = 12.37`, `p = 0.00044` (Fisher exact `p = 0.00084`; printed `0.0004`).
  - Age: ME median `45` (IQR `39–58`) vs HC median `42` (IQR `34–51`), printed Mann–Whitney U `p = 0.0205`. Table 1 footnotes also indicate slight missingness in age and questionnaires confined to the ME group.

| Zero-Raman model | Basis | AUC | Share of `T0` lift above `0.50` (`0.35`) |
|---|---|---:|---:|
| Sex alone | Deterministic from `100/115` vs `28/45` | `0.6237` | `35%` |
| Age alone | Analytic Mann–Whitney U `p = 0.0205` (`d = 0.425`) | `0.6180` | `34%` |
| Age + Sex (5-fold CV logistic) | Table 1–calibrated cohorts matching Sex counts & Age `p ≈ 0.0205` | `0.6692 ± 0.0174` | `~48%` |

- **No Raman-only ablation:** Methods Section 4.6 feeds `Age` and `Sex` directly into XGBoost alongside Raman features and reports no Raman-only performance ablation, whereas the Discussion's *"adjusted for sex"* remark applies to univariate peak regressions rather than the XGBoost classifier.

## 2. Pre-CV Feature Selection & Model-Selection Optimism

- **Pure-noise L1-SVM benchmark (`160 × 1,200` standard normal noise, 15 replicates):** Selecting the top 26 noise features via L1-SVM across all 160 samples *before* 5-fold CV yields mean `AUC = 0.968` (`SD = 0.021`), whereas nesting L1-SVM inside each training fold yields `AUC = 0.504` (`SD = 0.075`). Methods mentions a 26-peak *"library"* without showing it was derived externally.
- **Explicit non-nested hyperparameter reporting (Methods 4.6):** *"results are reported for the hyperparameters configuration yielding the highest AUC"* across a 6-hyperparameter grid search within a single 5-fold CV, with Youden's J classification thresholds selected post hoc on the pooled CV ROC curves.

## 3. Confusion Matrices (`Fig. 2` / `Table 3`) & Bayes PPV Across Prevalences

| Model (`N = 160`) | `TN / FP / FN / TP` | Acc / Sens / Spec / FPR / MCC | PPV at `0.40%` | PPV at `0.89%` (FP per TP) | PPV at `2.50%` | PPV at `10%` |
|---|---|---|---:|---:|---:|---:|
| `T0` (Rest, `AUC 0.85`) | `33 / 12 / 21 / 94` | `79.4%` / `81.7%` / `73.3%` / `26.7%` / `0.524` | `1.22%` | **`2.68%`** (`36.3`) | `7.29%` | `25.41%` |
| `T90` (Post-stress, `AUC 0.83`) | `31 / 14 / 11 / 104` | `84.4%` / `90.4%` / `68.9%` / `31.1%` / `0.606` | `1.15%` | **`2.54%`** (`38.3`) | `6.94%` | `24.41%` |

## 4. Peak Multiplicity Bounds, `T90` PEM Verification & Power (`MDE80`)

- **`T0` peaks (`Fig. 1c`):** `4` of `7` extracted peaks carry `*` (`p < 0.05`, none `< 0.01`). Across `m = 26` universal peaks, even `p = 0.011` for all 4 yields `BH-FDR q >= 0.0715` (`0` pass 5% FDR).
- **`T90` peaks (`Fig. 1d`, fair credit):** `3` of `10` extracted peaks (`1133, 1409, 1421 cm⁻¹`) carry `***` (`p < 0.001`) and `2` carry `**` (`p < 0.01`) in age- and sex-adjusted regressions; across `m = 26` pre-specified peaks, `3` peaks at `p < 0.001` survive 5% BH-FDR (`q <= 0.0087`). However, exact p-values and effect sizes are omitted, and `T90` follows 90 minutes of a passive `0–4 psi` pneumatic arm-cuff massager without clinical confirmation that PEM was induced.
- **Author disclosures credited (`PMC13256881`):** Notes sex imbalance, pilot nature, *"modest"* diagnostic performance, need for high specificity in low-prevalence screening, lack of external or disease-control validation, and single 90-minute post-stress timepoint.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t, rounded to 1 decimal):** `115` vs `45` gives `MDE80 ≈ 0.5 SD`.
