# Detailed Verification Notes — Todorova, Maes et al. (2026, `PMC13763008`)

Technical supplement to [README.md](README.md). All figures below reproduce live in
~1.2 s via [`reproduce.py`](reproduce.py) directly from NCBI E-utilities full-text
JATS XML (`efetch.fcgi?db=pmc&id=PMC13763008`, with EuropePMC fallback).

## 1. Table 1 Demographic Confounding and Age-Only AUROC

Healthy controls (`30.28 +/- 12.99` yr, median 26.0, Q1 22.0) are markedly younger
than both patient groups.

| Comparison (`PMC13763008` Table 1) | Age diff (yr) | Cohen's d | Welch p | IQR-skewed age AUC (500x) | Gaussian age AUC | BMI diff (p) |
|---|---:|---:|---:|---:|---:|---:|
| LC (n = 89) vs HC (n = 80) | +18.39 (48.67 vs 30.28) | +1.48 | 1.67e-17 | 0.797 +/- 0.033 | 0.853 | +2.45 (0.00094) |
| ME/CFS (n = 125) vs HC (n = 80) | +14.56 (44.84 vs 30.28) | +1.12 | 5.67e-13 | 0.742 +/- 0.036 | 0.785 | +2.15 (0.00225) |
| LC (n = 89) vs ME/CFS (n = 125) | +3.83 (48.67 vs 44.84) | +0.31 | 0.0264 | — | 0.586 | +0.30 (0.663) |

- **COVID-19 vaccination imbalance (Table 1):** LC 7 of 89 (7.9%) vs HC 22 of 80
  (27.5%; OR = 0.23, Fisher p = 0.00091); ME/CFS 19 of 125 (15.2%; OR = 0.47,
  p = 0.0480).
- **Benchmark against Table 7:** Age alone (0.797 skew-adjusted; 0.853 Gaussian)
  outperforms the authors' Table 7 LC vs HC biomarker logistic model (AUC = 0.577,
  95% CI 0.492–0.659, Hosmer–Lemeshow p < 0.0001).

## 2. Algebraic Inversion of Table 2 ANCOVA (Complete-Case Selection to ~38 of 294)

Using the exact identity `df2 = df1 * F * (1 - eta_p^2) / eta_p^2` across all 16
markers in Table 2:

- **All 15 main 3-group markers** invert to `df1 = 2`, `df2 = 34.0` (IQR 34.0–34.0).
  Assuming one covariate per model (matching Table 2's three single-covariate blocks),
  `N = df2 + df1 + 2 = 38.0` of 294 (complete-case selection across the
  multi-marker block — most individual markers were measured in far more people),
  despite Methods Section 4.6 stating per-variable available-case inclusion.
- Plugging exact `df1 = 2, df2 = 34` back into the F-distribution reproduces all 15 of
  15 published 3-decimal `Age p` values (max `|err|` = 0.0005).
- The 16th row (`CD4+CD95+ *`) inverts to `df1 = 1, df2 = 170.0` (N = 173, two-group
  test).
- **Marker attrition:** Age adjustment attenuates 9 of 16 markers to non-significance
  (p = 0.072–0.789: `IgG-LPS`, `CAT`, `SOD1`, `TLR4`, `ZONULIN`, `CD38-HLA-DR+`,
  `CD38+HLA-DR-`, `CD31+eTreg`, `GARP+eTreg`). BMI adjustment attenuates 10 of 16.

## 3. Contradictions Across Tables 3, 5, 7, Random Forest, and Prose

- **Table 3 (age/BMI-adjusted pairwise):** 0 of 6 surviving markers (`MDA`, `NOS3`,
  `GPX1`, `Th17`, `CD161+eTreg`, `CD15s+CD161-eTreg`) separate LC vs ME/CFS (age-adj
  p = 0.14–1.00; BMI-adj p = 0.10–1.00), contradicting Table 7's unadjusted LC vs
  ME/CFS AUC = 0.777.
- **Table 5 (immune–symptom correlations):** 0 of 5 reported correlations pass BH-FDR
  (q = 0.060–0.480).
- **Random Forest (N = 294, MICE imputation over 40.5% missing Treg/Th17 and 15.3%
  missing `MDA`/`GPX1`):**
  - 3-class RF misclassifies 59 of 89 (66.3%) LC patients (30 correct = 33.7%, 34
    called HC, 25 called ME/CFS), whereas the Discussion misstates "only 57% of LC
    cases were correctly classified" (confusing LC sensitivity 33.7% with overall
    balanced accuracy 0.576).
  - In the ME/CFS vs HC RF (AUC = 0.907), all 3 Treg/Th17 permutation importances sit
    at 0.000–0.008 (`CD161+eTreg` 0.008, `Th17` 0.002, `CD15s+CD161-eTreg` 0.000 vs
    `MDA` 0.210, `GPX1` 0.059); in the 3-class RF, Treg/Th17 importances are
    0.010–0.023.
- **Section 2.5 AUC-as-accuracy errors:** Prose claims the unadjusted,
  non-cross-validated `MDA + GPX1` logistic model (df = 2) "correctly classified 92.4%
  of cases" for ME/CFS vs HC and "57.7% of cases" for LC vs HC, whereas Table 7 lists
  Correct Classification = 86.1% (AUC = 0.924) and 57.4% (AUC = 0.577).
- **ELISA floor censoring (Section 2.3):** Both LC and HC have `Median == Q1` for
  `MDA` (15.62) and `GPX1` (8.97), indicating >= 50% left-censoring at the detection
  limit in both non-ME/CFS groups.
