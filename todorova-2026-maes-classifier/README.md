# Todorova, Maes et al. (2026) — Treg & Oxidative-Stress Classifier Audit (`PMC13763008`)

Todorova, Maes, Nikolova et al. *International Journal of Molecular Sciences* (Oct 22,
2026), DOI [`10.3390/ijms27219422`](https://doi.org/10.3390/ijms27219422),
[`PMC13763008`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13763008/). Public data:
full-text NCBI PMC JATS XML (no raw individual-level CSVs deposited).

**Verdict:** **Not supported** — controls are 15 to 18 years younger and age alone gives an area under the curve (AUC) of 0.74 to 0.85, so the classifiers are not shown to do more than separate older from younger people.

The age-adjusted Table 2 tests rest on about 38 of 294 people (complete-case selection), and 0 of 6 markers separate Long COVID from ME/CFS after age adjustment; raw individual CSVs were not deposited.

## Summary

Todorova, Maes et al. measured regulatory T-cell and oxidative-stress blood markers in
294 people (89 Long COVID, 125 ME/CFS, 80 healthy controls) and reported a classifier
separating ME/CFS from controls with a score (AUC) of 0.924. Checking the published
XML tables uncovers large age differences, complete-case selection to a small
subset, and internal reporting errors. Controls are 18.4 years younger than
Long COVID patients and 14.6 years younger than ME/CFS patients — age alone
gives AUC 0.74 to 0.85, so the classifiers are not shown to do more than
separate older from younger people — and inverting Table 2's statistics implies
that the age-adjusted tests for 15 of 16 main markers rest on about 38 of 294
people (complete-case selection). After age
adjustment, 0 of 6 surviving markers separate Long COVID from ME/CFS, T-cell markers
have near-zero weight in the random-forest models, and Section 2.5 prose reports AUC
scores as classification accuracy in two places.

## Main findings

Table 1 shows large baseline imbalances. Healthy controls average 30.3 years old
(median 26.0) versus 48.7 years in Long COVID (+18.4 yr, p = 1.67e-17) and 44.8 years
in ME/CFS (+14.6 yr, p = 5.67e-13), alongside BMI and vaccination gaps. Age alone —
with zero blood markers — achieves a skew-adjusted discrimination score (AUC) of 0.797
for Long COVID vs controls (Gaussian 0.853) and 0.742 for ME/CFS vs controls
(Gaussian 0.785); in this module's own comparison (not independently checked),
that sits above the authors' Table 7 Long COVID vs controls biomarker model
(AUC = 0.577, Hosmer–Lemeshow p < 0.0001).

Algebraically inverting the exact relationship between partial eta-squared and F
across Table 2 yields `df1 = 2` and `df2 = 34.0` for all 15 main three-group markers.
With one covariate per model (matching Table 2's three single-covariate blocks), that
implies about N = 38 of 294 participants (complete-case selection across the
multi-marker block; most individual markers were measured in far more people), and plugging
`df1 = 2, df2 = 34` back into the F-distribution reproduces all 15 published 3-decimal
age-adjusted p-values (max error 0.0005), contradicting Methods Section 4.6's statement
of available-case inclusion. Age adjustment removes 9 of 16 markers (p = 0.072–0.789),
and BMI adjustment removes 10 of 16.

Further discrepancies span Tables 3, 5, 7, and Results prose. In Table 3, 0 of 6
surviving markers separate Long COVID from ME/CFS after age or BMI adjustment
(p = 0.10–1.00), contradicting Table 7's unadjusted AUC = 0.777. In Table 5, 0 of 5
immune–symptom correlations pass false-discovery rate adjustment (FDR; q = 0.060–0.480). The three-class random forest
classifies only 30 of 89 Long COVID patients (33.7%) correctly (Discussion misquotes
this as 57%, confusing sensitivity with balanced accuracy 0.576), and regulatory
T-cell/Th17 permutation importances sit at 0.000–0.008 in ME/CFS vs controls. At least
half of Long COVID and control values sit at the ELISA detection floor for `MDA`
(15.62) and `GPX1` (8.97), and Section 2.5 misreports both Table 7 AUCs as accuracy
(92.4% vs 86.1%; 57.7% vs 57.4%).

| Audit check (`PMC13763008` XML tables) | Recomputed result |
|---|---|
| Age gap & age-only AUC (Table 1) | LC +18.39 yr (age AUC 0.797 / 0.853; own comparison vs Table 7 0.577); ME/CFS +14.56 yr (0.742 / 0.785) |
| Table 2 ANCOVA inversion (15 markers) | `df1 = 2, df2 = 34.0` -> N ~ 38/294 (complete-case selection; reproduces 15/15 `Age p`) |
| Attrition, Table 3 & Table 5 | 9/16 age-null, 10/16 BMI-null; Table 3 LC vs ME/CFS 0/6; Table 5 FDR 0/5 |
| Random forest & Treg importance | 3-class RF 30/89 (33.7%) LC correct (text says 57%); Treg/Th17 importance 0.000–0.008 |
| ELISA floor & prose errors | >= 50% LC/HC at floor (`MDA` 15.62, `GPX1` 8.97); Sec 2.5 quotes AUC as accuracy |

## What holds up and limits

Individual-level flow-cytometry and ELISA tables were not deposited, so this audit
checks only the published XML tables and prose. The unadjusted ME/CFS elevations in
`MDA` and `GPX1` relative to younger controls are internally consistent in Table 1,
but diagnostic accuracy cannot be verified without age-matched controls,
cross-validation, and left-censored ELISA modeling.

## Questions for the authors

1. Why do all 15 main Table 2 rows invert to `df2 = 34` (N = 38 of 294) when Section
   4.6 describes available-case analysis?
2. What cross-validated accuracy remains after matching for the 14.6–18.4 year age gap
   and modeling `MDA`/`GPX1` floor censoring?
3. Will the team correct the Section 2.5 AUC-as-accuracy text and the 57% vs 33.7%
   Long COVID sensitivity figure, and release anonymized individual-level data
   under controlled access?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~1.2 s live XML fetch). Full Table 1 numbers,
ANCOVA algebra, and classifier checks are in [DETAILS.md](DETAILS.md).

```bash
python todorova-2026-maes-classifier/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 500
```
