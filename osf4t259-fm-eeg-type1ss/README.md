# OSF:4t259 (2026) — Fibromyalgia Working-Memory EEG/tsPCA Type-I SS and Multiplicity Audit

Pre-publication audit of [OSF Project `4t259`](https://osf.io/4t259/) (August 2026;
working title *"Stage-specific electrophysiological correlates of working memory in
fibromyalgia"*; no peer-reviewed paper published yet per Crossref and Europe PMC;
see the same team's 2025 Sternberg-task paper,
[`10.1016/j.ijpsycho.2025.112651`](https://doi.org/10.1016/j.ijpsycho.2025.112651),
participant overlap not checked). **This is a working deposit; the analysis may
change.** Fetches `P2_MANCOVA_MediationAnalyses.omv`, `P3_MANCOVA.omv`,
`encoding_stPCA_table.xlsx`, and `retrieval_stPCA_table.xlsx`. Research use only;
not clinical advice.

## Summary

This working OSF deposit shares EEG brainwave tables and Jamovi analysis files from
a working-memory task in 34 adults (16 with fibromyalgia and 18 healthy controls)
ahead of journal publication. Jamovi's `MANCOVA` module always places the group
factor before covariates (a fixed software order, not an author choice) and computes
sequential Type-I sums of squares. With diagnosis first, both the multivariate Pillai
test (p = 0.032; unadjusted 0.031) and univariate P2 tests (p = 0.017 and p = 0.014)
are valid tests of the unadjusted group difference rather than covariate-adjusted
tests. Adjusting simultaneously for all four covariates (pain, depression, and
trait/state anxiety) moves Pillai's test to p = 0.461 and the two P2 components to
p = 0.295 and p = 0.912 — though because pain tracks fibromyalgia closely (r = 0.872),
dropping pain and adjusting only for mood and anxiety still leaves wide intervals
(p = 0.307 and p = 0.111). Across the four targeted P2/P3 factors, the two P2
results are borderline after false-discovery adjustment (q = 0.046–0.056); across all
40 exported components they sit at q = 0.37, while one factor not tested in the two
deposited bundles (`Encoding TF1SF2`) reaches q = 0.030.

## Main findings

Jamovi's `MANCOVA` module wraps R's `manova()` and `summary.aov()`, whose published
source always places categorical factors before continuous covariates and uses
Type-I (sequential) sums of squares. With `diagnosis` first (`diagnosis + STAIT +
STAIS + NRS-pain + BDI`), the test assigns the unadjusted group sum of squares
(`SS = 4.9928` for `Enc_P2`, 5.9133 for `Ret_P2`) to diagnosis while dividing by the
covariate-reduced residual error. That reproduces the deposited Pillai multivariate
test (V = 0.2258, p = 0.0316; unadjusted MANOVA p = 0.0310) and univariate F-tests
(F = 6.4465, p = 0.0170; F = 6.8298, p = 0.0143) identically. With group first this
is a valid unadjusted test, and the deposit does not describe the table as
covariate-adjusted; with group last (Type-III partial test), the multivariate Pillai
test moves to p = 0.4610 and the univariate P2 effects move to p = 0.2946 (`Enc_P2`
beta = +0.699, matching an OLS table inside the `.omv` bundle) and p = 0.9122
(`Ret_P2` +0.077).

Because `NRS-pain` is closely collinear with diagnosis (6.38 vs 1.28, r = 0.872,
`VIF = 5.32`), including pain widens standard errors. Dropping pain and adjusting
only for mood and anxiety (`BDI + STAIT + STAIS`) gives `Enc_P2` +0.430 (p = 0.3068,
matching the authors' state-anxiety mediation model) and `Ret_P2` +0.735 (95% CI
-0.179 to +1.648, p = 0.1108). In the state-anxiety mediation model for `Ret_P2`,
the direct effect given state anxiety has OLS p = 0.0577 versus p = 0.039 in the
deposited `.omv` output (which uses a different standard error).

Across the four targeted P2/P3 factors, Benjamini-Hochberg adjustment leaves both P2
components borderline (q = 0.056 Welch; q = 0.046 equal-variance). Across all 40
exported temporospatial PCA factors in `encoding_stPCA_table.xlsx` and
`retrieval_stPCA_table.xlsx` (which the authors exported and plotted in a
supplementary script), those four sit at `q_40` = 0.37 to 0.78, whereas one factor
not tested in the two deposited bundles (`Encoding TF1SF2`) passes (`g = -1.23`,
Welch p = 0.00075, `q_40` = 0.0298; mood-adjusted p = 0.0455; 4-covariate p = 0.0520).

| Factor (N = 34) | Unadj beta (p) | Type-I F (p) | Type-III 4-cov (p) | Mood-only (p) | `q_4` (W/S) | `q_40` |
|---|---|---|---|---|---:|---:|
| `Enc_P2` (`TF2SF1`) | +0.768 (0.0230) | 6.45 (0.0170) | +0.699 (0.2946) | +0.430 (0.3068) | 0.056 / 0.046 | 0.3729 |
| `Ret_P2` (`TF4SF1`) | +0.836 (0.0126) | 6.83 (0.0143) | +0.077 (0.9122) | +0.735 (0.1108) | 0.056 / 0.046 | 0.3664 |
| `Enc_P3` (`TF3SF2`) | +0.225 (0.5202) | 0.41 (0.5267) | -0.536 (0.4870) | +0.286 (0.5680) | 0.513 / 0.520 | 0.7844 |
| `Ret_P3` (`TF1SF1`) | -0.434 (0.2112) | 1.65 (0.2099) | -0.611 (0.4115) | -0.990 (0.0414) | 0.298 / 0.282 | 0.6319 |
| `Encoding TF1SF2` | g = -1.23 (0.00075) | Not in `.omv` | -1.342 (0.0520) | -0.881 (0.0455) | — | 0.0298 |

## What holds up and limits

Credit belongs to the authors for openly sharing Jamovi bundles and all 40 PCA
tables while the work is still in progress, and for already including `VIF` checks,
null `P3` models, an `Enc_P2` OLS table, and `STAIS` mediation inside `.omv`. With
N = 34 and cross-sectional measures, confidence intervals are wide, mediation cannot
show causal direction, and separating fibromyalgia from chronic pain requires a
chronic-pain control arm.

## Questions for the authors

1. In the final manuscript, will both unadjusted and Type-III partial effects (plus
   mood-only estimates with 95% intervals) be reported alongside Jamovi's sequential
   `MANCOVA` table?
2. Were the four P2/P3 factors selected a priori blind to group differences, and what
   ERP component does `Encoding TF1SF2` (not tested in the two deposited bundles)
   represent?
3. Does this cohort overlap with the team's 2025 Sternberg-task study?

## Reproduce

Runs from the module folder in ~35 s (Python 3.12 with `numpy`, `pandas`, `scipy`,
`statsmodels`, `openpyxl`):

```bash
python3 reproduce.py
```

See [DETAILS.md](DETAILS.md) for Pillai multivariate tests, full 95% CIs, `VIF`
diagnostics, and `STAIS` mediation outputs.
