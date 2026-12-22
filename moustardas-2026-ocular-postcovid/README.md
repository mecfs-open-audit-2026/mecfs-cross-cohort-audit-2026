# Moustardas et al. (2026): Ocular Symptoms, Tear Proteomics, and Diagnostic Model After COVID-19

Paper: Moustardas, Setterud, Meijer, Andersson, Roth, Dashti, Johansson, Macedo
& Lagali, *Nature Communications* (Jul 8, 2026),
[DOI 10.1038/s41467-026-74858-4](https://doi.org/10.1038/s41467-026-74858-4)
(`PMC13346420`; N = 132: 100 post-COVID ocular symptom cases vs 32 controls).
Public data: Springer Nature Source Data
[`MOESM4_ESM.zip`](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74858-4/MediaObjects/41467_2026_74858_MOESM4_ESM.zip)
(372 KB). Research use only; not clinical advice.

**Verdict:** Main claim affected (91% diagnostic model, tear-protein markers,
and autonomic pupil findings) — leakage-free nested cross-validation drops the
10-feature classifier from 0.91 to 0.742 (no gain over mature corneal dendritic
cells alone, 0.751), global tear-load adjustment leaves 0 of 768 proteins
significant, and 0 of 4 pupil measures pass multiple-testing adjustment; mature
corneal dendritic cells and subbasal nerve density hold up strongly.

## Summary

Moustardas et al. compared 100 Swedish volunteers self-referred for persistent
post-COVID ocular symptoms against 32 post-COVID controls without eye symptoms,
reporting corneal nerve loss, immune-cell elevation, pupil dysautonomia, tear
biomarkers, and a 10-feature classifier reaching 91% cross-validated accuracy.
Re-analyzing the open Source Data shows that the 91% score comes from selecting
and imputing features across the full cohort before cross-validation: keeping
all modeling steps inside each training fold lowers the score to 0.742, adding
nothing over mature corneal dendritic cells alone (0.751). Among 177 deposited
tear proteins, 158 (89.3%) shift upward in patients inversely with Schirmer
tear wetness, and adjusting for overall tear-strip protein load leaves 0 of 768
proteins significant. None of the four pupil measures passes adjustment across
34 clinical tests, and two highlighted vision and blink tests fail permutation
checks because 87%–97% of controls hit the instrument ceiling.

## Main findings

Five of the six tear proteins in the 10-feature model (`FCRL2`, `TRIM5`,
`BMP4`, `VCAN`, `PLA2G10`) did not pass false-discovery correction in the
paper's own proteomics table. Fixed post-selection 5-fold cross-validation
reproduces an AUC of 0.893 (apparent in-sample 0.951), whereas 20 repeats of
leakage-free nested 5-fold cross-validation yield 0.742 on clinical plus 177
pre-screened proteins (below mature corneal dendritic cells alone at 0.751) and
0.620 when 591 simulated null proteins restore the full 768-assay Olink pool.

Schirmer paper strips were eluted in a fixed 300 µL buffer without normalizing
total tear protein. Sample median abundance across the 177 deposited proteins is
+0.310 log2 units higher in patients (Mann-Whitney p = 0.0031) and tracks drier
Schirmer strips (Spearman rho = -0.325, p = 1.6e-4). Adjusting each protein for
age plus leave-one-out median tear load leaves 0 of 768 passing a 5%
false-discovery rate (`ITGB6` shifts from p = 1.4e-4 to 0.0056; `JUN` to 0.949;
`SKAP2` to 0.905). Western-blot samples were also picked after filtering
subjects by the leaked 10-feature threshold.

| Audit check (Source Data, N = 132) | Paper highlight | Leakage-free / adjusted result |
|---|---|---|
| 10-feature classifier (clinical + tear) | 91% CV AUC (clinical-only 77%) | Nested CV: 0.742 (pre-screened 177), 0.620 (full 768 pool) |
| Single feature (`Mature DCs` alone) | One of 10 features | 5-fold CV AUC 0.751 alone (matches multi-omic models) |
| Tear proteomics (177 deposited / 768) | 5 FDR < 0.05 biomarkers | 158/177 (89.3%) up; tracks Schirmer (rho = -0.325); 0/768 after load adj |
| Pupillometry (4 dysautonomia tests) | Unadjusted p = 0.0095–0.026 | 0/4 pass 34-endpoint BH-FDR (0.080–0.098; MWU FDR 0.133–0.143) |
| `Esthesiometry` & `Near Acuity (BC)` | Welch p = 0.0026 & 0.0052 | 87.1% & 96.9% controls at ceiling (15x–23x var); perm p = 0.076 & 0.086 |
| `Mature DCs` & `Nerve Density` (holds) | p < 0.0001 & p = 0.0001 | Survive all checks: perm p = 0.0006 & 0.0003; FDR < 0.0001 & 0.0020 |

Across all 34 participant-level clinical endpoints, adjusting for multiple
testing leaves 0 of 4 pupil measures below 5% FDR (0.080–0.098; pupil size
tracks age at r = -0.638). `Esthesiometry` (87.1% of controls at the 60 mm
ceiling) and `Binocular Near Acuity` (96.9% of controls at -0.301 logMAR) fail
both Levene's test (p = 0.071 and 0.083) and 10,000-label permutation tests
(p = 0.076 and 0.086).

## What holds up and limits

Two confocal microscopy findings hold up across parametric, nonparametric,
quadratic-age, adult-only (>= 18 yr), and permutation checks: `Mature corneal
DCs` (d = +0.80, perm p = 0.0006) and `Corneal subbasal nerve density` (d =
-0.83, perm p = 0.0003). Within-patient and partial correlations (adjusted for
group, age, and tear load) also hold for `ANGPTL2` and `DAPP1` with immature
DCs and `SKAP2` with mature DCs (partial p <= 2.4e-4). Because cases were
self-referred without non-COVID dry-eye or ocular-pain controls, COVID
specificity remains open, and the 591 non-significant Olink proteins were not
deposited in Source Data.

## Questions for the authors

1. Will the authors release all 768 Olink proteins and report leakage-free
   nested cross-validation with selection and imputation inside each fold?
2. Do any tear proteins survive 5% FDR after adjusting for median tear-strip
   NPX or total eluted protein?
3. How do the pupillometry, esthesiometry, and near-acuity findings hold under
   34-endpoint multiple-testing adjustment and exact permutation tests?

## Reproduce

Runs in ~25 seconds cold (~265 MB RSS) directly on Springer Nature's Source Data
ZIP. Complete tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python moustardas-2026-ocular-postcovid/reproduce.py
# Optional: --cache-dir /path/to/cache  --zip <MOESM4_ESM.zip>
```
