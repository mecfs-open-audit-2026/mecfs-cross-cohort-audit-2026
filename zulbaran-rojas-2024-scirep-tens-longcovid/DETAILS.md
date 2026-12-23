# Zulbaran-Rojas et al. (2024, *Sci Rep*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC11549448` XML (`DOI 10.1038/s41598-024-78651-5`), Springer `41598_2024_78651_MOESM1_ESM.docx`, and ClinicalTrials.gov v2 JSON (`NCT05200858`). No small counts or range ends are printed.

## 1. Table 3 Change-from-Baseline Tests vs Printed 4-Week Cross-Sectional Tests

Positive change values in Table 3 indicate symptom reduction (improvement) from baseline to 4 weeks; negative printed 4-week differences indicate lower absolute 4-week scores in the intervention group (IG) than the placebo group (PG):

| Cohort & outcome | PG mean change (SE) | IG mean change (SE) | Recomputed change diff IG - PG (SE) | Change Welch p (95% CI) | Printed 4-wk diff (printed p) | Baseline gap IG - PG (% of 4-wk gap) |
|---|---:|---:|---:|---:|---:|---:|
| All cohort BPI-I (primary) | 0.198 (0.407) | 0.454 (0.503) | +0.256 (0.647) | 0.697 (-1.10 to +1.61) | -2.616 (0.008)* | -2.37 (90.6%) |
| All cohort BPI-S | 0.289 (0.255) | 1.184 (0.815) | +0.895 (0.854) | 0.318 (-0.99 to +2.78) | -1.305 (0.107) | -1.19 (91.2%) |
| All cohort GFI | 2.231 (3.207) | 2.821 (1.504) | +0.590 (3.542) | 0.870 (-7.00 to +8.18) | -0.732 (0.867) | -0.14 (19.1%) |
| FM subgroup BPI-I | 0.079 (0.327) | 1.057 (0.603) | +0.978 (0.686) | 0.201 (-0.67 to +2.63) | -1.397 (0.080) | -0.42 (30.1%) |
| FM subgroup BPI-S | 0.028 (0.164) | 0.500 (0.604) | +0.472 (0.626) | 0.488 (-1.18 to +2.12) | -0.456 (0.587) | +0.07 (—) |
| FM subgroup GFI | 1.747 (1.503) | 6.080 (2.188) | +4.333 (2.655) | 0.143 (-1.83 to +10.50) | -3.806 (0.161) | +0.53 (—) |

*Table 3 prints the 95% CI for All-cohort BPI-I as -4.543, 0.689, which is asymmetric around -2.616 and omits the minus sign on the upper bound (true symmetric interval: -4.543 to -0.689). Reconstructing the unadjusted 4-week cross-sectional gap directly from Tables 2 and 3 yields (3.17 - 0.454) - (5.54 - 0.198) = -2.626.

## 2. Table 2 Dispersion Mislabeling (SE Printed as SD) & Cohen's d Inflation

Table 2's footnote states *"Reported as mean ± standard deviation"*, whereas the printed dispersions match standard errors (SEs) from the paper's generalized estimating equation (GEE) model and directly explain the inflated Cohen's d values:

| Cohort & outcome | PG mean ± disp | IG mean ± disp | Printed p | Wald p if disp = SE | Two-sample p if disp = SD | Printed Cohen's d | SE-based d | True SD-based d | Inflation factor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| All cohort BPI-I | 5.54 ± 0.62 | 3.17 ± 0.81 | 0.021 | 0.020 | 3.01e-8 | 3.30 | 3.30 | 0.94 | 3.52× |
| All cohort BPI-S | 4.79 ± 0.43 | 3.60 ± 0.69 | 0.150 | 0.143 | 3.42e-5 | 2.09 | 2.09 | 0.60 | 3.51× |
| All cohort GFI | 37.89 ± 3.32 | 37.75 ± 2.65 | 0.980 | 0.974 | 0.908 | 0.05 | 0.05 | 0.01 | 3.55× |
| FM subgroup BPI-I | 6.48 ± 0.65 | 6.06 ± 0.66 | 0.650 | 0.650 | 0.274 | 0.64 | 0.64 | 0.23 | 2.76× |
| FM subgroup BPI-S | 5.28 ± 0.47 | 5.35 ± 1.01 | 0.950 | 0.950 | 0.886 | 0.10 | 0.10 | 0.04 | 2.49× |
| FM subgroup GFI | 42.63 ± 2.54 | 43.16 ± 2.38 | 0.880 | 0.879 | 0.704 | 0.21 | 0.21 | 0.08 | 2.79× |

## 3. Gait Verification (`MOESM1.docx` Supplemental Table 2, Table 4, & `NCT05200858`)

Direct XML extraction of `41598_2024_78651_MOESM1_ESM.docx` Supplemental Table 2 (20 gait completers) versus Table 4:

| Walking task & metric | Supp Table 2 Group p | Supp Table 2 Time p | Supp Table 2 Group × Time p | Table 4 PG % change | Table 4 IG % change | Table 4 4-wk between-group p |
|---|---:|---:|---:|---:|---:|---:|
| Single task: Stride time (s) | 0.992 | 0.014 | 0.254 | -2.54% | -5.83% | 0.56 |
| Single task: Double support (%) | 0.525 | 0.364 | 0.437 | -0.39% | -4.31% | 0.82 |
| Single task: Cadence (steps/min) | 0.984 | 0.014 | 0.274 | +2.10% | +5.57% | 0.68 |
| Dual task: Stride time (s) | 0.253 | 0.005 | 0.484 | -11.51% | -8.00% | 0.33 |
| Dual task: Double support (%) | 0.264 | 0.037 | 0.64 | -6.64% | -11.57% | 0.24 |
| Dual task: Cadence (steps/min) | 0.348 | 0.003 | 0.985 | +9.95% | +9.50% | 0.42 |
| Fast walking: Stride time (s) | 0.311 | 0.301 | 0.619 | -1.90% | -3.96% | 0.26 |
| Fast walking: Double support (%) | 0.899 | 0.051 | 0.656 | -7.85% | -12.12% | 0.90 |
| Fast walking: Cadence (steps/min) | 0.339 | 0.229 | 0.602 | +1.59% | +3.89% | 0.30 |

- **Table 4 SE-vs-SD cross-check against `NCT05200858`:** ClinicalTrials.gov reports true 4-week SDs that are 3.08–3.26× larger than Table 4's printed dispersions (3.25× for single-task cadence, 3.26× for single-task double support, 3.08× for dual-task cadence), confirming Table 4 also printed SEs while labeling them as SDs (Table 4's Cohen's d column used true SDs).
- **ClinicalTrials.gov `NCT05200858` reporting anomalies:** Zero statistical analyses were submitted (`analyses: []`), the primary BPI-I entry copies IG's SE (0.503) into both arms (producing Welch p = 0.723), and 8 outcome entries list identical means across IG and PG alongside 6 identical spreads.
- **Additional internal inconsistencies:** Results text prints FM GFI SE = 10.61 (p = 0.005) versus Table 3 SE = 2.188 (6.08 / 2.188 gives Wald p = 0.0055, whereas SE = 10.61 gives p = 0.57); Results prints FM BPI-I p = 0.125 (d = 2.257) versus Table 3 p = 0.080; Discussion claims *"no discontinuations at 4-weeks"* despite Results stating 5 of 30 discontinued during the 4-week blinded phase; and Discussion cites Table 2 for the 4-week BPI-I comparison printed in Table 3. NeuroMetrix supplied the TENS devices in kind and the senior author discloses consulting for BioSensics (inertial-sensor manufacturer).
- **Power:** At 12 versus 13 analyzed participants, two-sided MDE80 (alpha = 0.05) is 1.17 SD nominally.
