# Moustardas et al. (2026): Ocular Symptoms, Tear Proteomics, and Diagnostic Model After COVID-19

Paper: Moustardas, Setterud, Meijer, Andersson, Roth, Dashti, Johansson, Macedo
& Lagali, *Nature Communications* (Jul 8, 2026),
[DOI 10.1038/s41467-026-74858-4](https://doi.org/10.1038/s41467-026-74858-4)
(`PMC13346420`; N = 132: 100 post-COVID ocular symptom cases vs 32 controls).
Public data: Springer Nature Source Data
[`MOESM4_ESM.zip`](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-74858-4/MediaObjects/41467_2026_74858_MOESM4_ESM.zip)
(372 KB; the paper also cites Figshare deposit `10.6084/m9.figshare.30245398`).
Research use only; not clinical advice.

**Verdict:** Upper diagnostic figure affected (0.91 AUC inflated by pre-CV
selection) — corneal dendritic-cell and nerve findings and the clinical-only
0.77 model hold; tear-protein and pupil findings are uncertain rather than
overturned.

## Summary

Moustardas et al. compared 100 Swedish volunteers self-referred for persistent
post-COVID ocular symptoms against 32 post-COVID controls without eye symptoms,
reporting corneal nerve loss, immune-cell elevation, pupil changes, tear
biomarkers, and a 10-feature classifier with a cross-validated AUC of 0.91
(called "accuracy" in the abstract; clinical-only model 0.77). Re-analyzing the
open Source Data shows that the 0.91 figure is inflated by choosing features on
the whole dataset before cross-validation: repeating feature selection inside
each training fold gives an AUC of about 0.74 (0.65 to 0.81), against 0.88–0.90
when features are chosen on everyone first, although the 177 deposited proteins
were already pre-selected on the full cohort. That inside-fold score shows no
clear gain over mature corneal dendritic cells alone (0.751; difference -0.01,
95% CI -0.10 to +0.07), whereas the paper's clinical-only figure (0.77) is
reproduced with selection inside folds (0.775–0.776). Among the 177 deposited
tear proteins, 158 (89.3%) are higher in cases and adjusting for the median of
those 177 deposited proteins shrinks group differences by about 78% (versus
about 0% for random covariates), indicating one shared upward shift whose
technical versus biological cause cannot be determined from these files. The
four pupil differences are nominal, as the figure legend states, and narrowly
miss false-discovery adjustment across all 34 clinical measures, while two
corneal-microscopy findings hold across every check.

## Main findings

Five of the six tear proteins in the 10-feature model (`FCRL2`, `TRIM5`,
`BMP4`, `VCAN`, `PLA2G10`) did not pass false-discovery correction in the
paper's own proteomics table. Evaluating the fixed 10 features in 5-fold
cross-validation reproduces an AUC of 0.893 (apparent in-sample 0.951), whereas
repeating feature selection inside each training fold yields about 0.74 (0.65
to 0.81; our script's L1 model offered all 34 clinical and 177 pre-screened
protein features gives 0.742, SD 0.023), showing no clear gain over mature
corneal dendritic cells alone (0.751; difference -0.01, 95% CI -0.10 to +0.07).
By contrast, the paper's clinical-only score (0.77) reproduces cleanly with
selection inside folds (0.775 in our ridge model; 0.776 in stepwise inside-fold
refits). A sensitivity simulation padding 591 null proteins is reported in
[DETAILS.md](DETAILS.md) with the caveat that its drop depends strongly on the
model and simulation setup.

Schirmer paper strips were eluted in a fixed 300 µL buffer. Across the 177
deposited proteins (deposited because they differed between groups at p < 0.05;
this is not total tear protein or a full-panel median), 158 (89.3%) are higher
in cases and the per-sample median of the 177 proteins is +0.310 log2 units
higher in cases (Mann-Whitney p = 0.0031), correlating inversely with Schirmer
tear wetness (Spearman rho = -0.325, p = 1.6e-4). Adjusting each protein for
the leave-one-out median of the 177 deposited proteins shrinks group
differences by about 78%–79% (versus about 0% for random covariates with the
same group correlation), showing that most of the signal reflects one shared
upward shift. Whether that shift is technical or part of the condition cannot
be determined from these files: Schirmer wetness did not differ clearly between
groups (age-adjusted p = 0.203), and adjusting for Schirmer removes only
12%–15% of the differences. Western-blot samples were selected using the
10-feature model's threshold; those blots were normalized to total protein and
all three tested proteins were nominally higher in cases (p = 0.04–0.05, 7
cases vs 6 controls).

| Audit check (Source Data, N = 132) | Paper highlight | Inside-fold / adjusted result |
|---|---|---|
| 10-feature classifier (clinical + tear) | 0.91 CV AUC ("accuracy" in abstract) | Inside-fold selection: ~0.74 (0.65–0.81; L1 on 211 features 0.742) vs 0.88–0.90 post-selection |
| Clinical-only classifier (holds) | 0.77 CV AUC | Reproduced with selection inside folds (0.775–0.776) |
| Single feature (`Mature DCs` alone) | One of 10 features | 5-fold CV AUC 0.751 alone; diff vs multi-omic -0.01 (-0.10 to +0.07) |
| Tear proteomics (177 deposited / 768) | 5 FDR < 0.05 biomarkers | 158/177 (89.3%) up; median-177 adjustment shrinks diffs ~78% (Schirmer removes 12%–15%, p = 0.20) |
| Pupillometry (4 measures) | Unadjusted p = 0.0095–0.026 (Fig. 2 legend) | Pass within 7 pupil measures (0.039–0.045; joint perm p = 0.0045); narrowly miss 34-test FDR (0.054–0.098) |
| `Esthesiometry` & `Near Acuity (BC)` | Welch p = 0.0026 & 0.0052 | Depend on test chosen because most controls score at the instrument limit (see text) |
| `Mature DCs` & `Nerve Density` (holds) | p < 0.0001 & p = 0.0001 | Hold across every check: d = +0.80 & -0.83; perm p = 0.0006 & 0.0003; FDR < 0.0001 & 0.0020 |

For the four pupil measures, Figure 2's legend explicitly states that its
p-values are unadjusted. All four pass false-discovery adjustment within the
seven pupil measures alone (0.039 to 0.045), and a joint permutation test for
four or more nominal hits gives p = 0.0045; they narrowly miss correction
across all 34 clinical endpoints (0.080 to 0.098 age-adjusted; 0.054 to 0.080
with the paper's p-values), where power for effects of this size is low. For
`Esthesiometry` and `Binocular Near Acuity (BC)`, the result depends on the
test chosen because most controls score at the instrument limit (15x to 23x
variance ratio): median-centered Levene (p = 0.071 and 0.083) and an
equal-variance permutation test (p = 0.076 and 0.086) are above 0.05, whereas
the paper's mean-centered Levene (p = 0.0016 and 0.0006), an unequal-variance
Welch permutation test (p = 0.009–0.012 and 0.027–0.031), and 34-test
adjustment on the paper's p-values (0.019 and 0.032) are below 0.05.

## What holds up and limits

Two confocal microscopy findings hold across parametric, nonparametric,
quadratic-age, adult-only (>= 18 yr), and permutation checks: `Mature corneal
DCs` (d = +0.80, 95% CI 0.59 to 1.04) and `Corneal subbasal nerve density`
(d = -0.83, -1.32 to -0.37). The paper's clinical-only model (0.77) also
reproduces cleanly with inside-fold selection, and within-patient and partial
correlations (adjusted for group, age, and the median of the 177 proteins)
hold for `ANGPTL2` and `DAPP1` with immature DCs and `SKAP2` with mature DCs
(partial p <= 2.4e-4). Because cases were self-referred without non-COVID
dry-eye or ocular-pain controls, COVID specificity remains open. The 591
non-significant Olink proteins are not in Springer Nature's Source Data archive,
though the paper also cites a Figshare deposit (`10.6084/m9.figshare.30245398`)
described as clinical and proteomic data that was not accessible during this
audit.

## Questions for the authors

1. Are all 768 Olink proteins included in the cited Figshare deposit
   (`10.6084/m9.figshare.30245398`), and if not, could the authors release the
   full 768-protein table and report cross-validated AUC with feature selection
   performed strictly inside each training fold?
2. Across all 768 Olink assays, does the shared upward shift appear in the full
   panel median as well, and which individual proteins remain significant after
   accounting for sample-level tear protein concentration?
3. How do the diagnostic model and corneal findings perform against a non-COVID
   dry-eye or ocular-pain comparison group?

## Reproduce

Runs in ~25 seconds cold (~265 MB RSS) directly on Springer Nature's Source Data
ZIP. Complete tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python moustardas-2026-ocular-postcovid/reproduce.py
# Optional: --cache-dir /path/to/cache  --zip <MOESM4_ESM.zip>
```
