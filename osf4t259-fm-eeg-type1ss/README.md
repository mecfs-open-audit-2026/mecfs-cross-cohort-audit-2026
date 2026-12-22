# OSF:4t259 (2026) — Fibromyalgia Working-Memory EEG/tsPCA Type-I SS and Multiplicity Audit

Pre-publication audit of [OSF Project `4t259`](https://osf.io/4t259/)
(August 2026; working title *"Stage-specific electrophysiological correlates of
working memory in fibromyalgia"*; no peer-reviewed paper published yet per
Crossref). Fetches `P2_MANCOVA_MediationAnalyses.omv`, `P3_MANCOVA.omv`,
`encoding_stPCA_table.xlsx`, and `retrieval_stPCA_table.xlsx`. Research use
only; not clinical advice.

## Summary

This public OSF deposit shares EEG brainwave tables and Jamovi analysis files
from a working-memory task in 34 adults (16 with fibromyalgia and 18 healthy
controls) ahead of journal publication. Reproducing the Jamovi files reveals a
software pitfall: Jamovi's `MANCOVA` table tests variables in sequential order
rather than simultaneously, so listing diagnosis first produces the unadjusted
group difference (p = 0.017 and p = 0.014) instead of a covariate-adjusted
test. Adjusting simultaneously for all four covariates (pain, depression, and
trait/state anxiety) leaves both P2 brainwave measures non-significant
(p = 0.295 and p = 0.912) — though because pain tracks fibromyalgia closely
(r = 0.872), dropping pain and adjusting only for mood and anxiety still leaves
wide intervals (p = 0.307 and p = 0.111). Across all 40 extracted EEG
components, none of the four headline P2/P3 factors passes multiple-testing
adjustment, whereas one omitted component (`Encoding TF1SF2`) does (q = 0.0298).

## Main findings

Jamovi's `MANCOVA` module wraps R's `manova()` and `summary.aov()`, which
compute Type-I (sequential) sums of squares. Entering `diagnosis` first
(`diagnosis + STAIT + STAIS + NRS-pain + BDI`) assigns the completely
unadjusted group sum of squares (`SS = 4.9928` for `Enc_P2`, 5.9133 for
`Ret_P2`) to diagnosis while dividing by the smaller covariate-adjusted
residual error. That reproduces Jamovi's F = 6.4465 (p = 0.0170) and
F = 6.8298 (p = 0.0143) identically, but reading that table as a
covariate-adjusted test is a known software pitfall.

Using Type-III (simultaneous) sums of squares across all four covariates makes
diagnosis non-significant on both P2 measures (`Enc_P2` beta = +0.699,
p = 0.2946 — matching an OLS table already inside the `.omv` bundle — and
`Ret_P2` +0.077, p = 0.9122). Because `NRS-pain` is near-collinear with
diagnosis (6.38 vs 1.28, r = 0.872, `VIF = 5.32`), standard errors widen.
Dropping pain and adjusting only for mood and anxiety (`BDI + STAIT + STAIS`)
gives `Enc_P2` +0.430 (p = 0.3068, consistent with the authors' state-anxiety
mediation model) and `Ret_P2` +0.735 (95% CI -0.179 to +1.648, p = 0.1108).

Across all 40 temporospatial PCA factors in `encoding_stPCA_table.xlsx` and
`retrieval_stPCA_table.xlsx`, 0 of 4 headline factors pass 40-factor
Benjamini-Hochberg adjustment (`q_40` = 0.3664 to 0.7844). The sole survivor
is an omitted factor absent from both `.omv` files: `Encoding TF1SF2`
(g = -1.23, Welch p = 0.00075, `q_40` = 0.0298; mood-adjusted p = 0.0455;
4-covariate OLS p = 0.0520).

### Model comparison for headline P2/P3 factors and omitted `Encoding TF1SF2` (N = 34)

| Factor | Unadjusted beta (p) | Jamovi Type-I F (p) | Type-III 4-cov beta (p) | Mood-only beta (p) | 40-factor `q_40` |
|---|---|---|---:|---:|---:|
| `Enc_P2` (`TF2SF1`) | +0.768 (0.0230) | 6.4465 (0.0170) | +0.699 (0.2946) | +0.430 (0.3068) | 0.3729 |
| `Ret_P2` (`TF4SF1`) | +0.836 (0.0126) | 6.8298 (0.0143) | +0.077 (0.9122) | +0.735 (0.1108) | 0.3664 |
| `Enc_P3` (`TF3SF2`) | +0.225 (0.5202) | 0.4110 (0.5267) | -0.536 (0.4870) | +0.286 (0.5680) | 0.7844 |
| `Ret_P3` (`TF1SF1`) | -0.434 (0.2112) | 1.6468 (0.2099) | -0.611 (0.4115) | -0.990 (0.0414) | 0.6319 |
| `Encoding TF1SF2` | g = -1.23 (0.00075) | Not in `.omv` | -1.342 (0.0520) | -0.881 (0.0455) | 0.0298 |

## What holds up and limits

Credit belongs to the authors for openly sharing Jamovi bundles and all 40 PCA
tables before publication, and for already including `VIF` checks, null `P3`
models, an `Enc_P2` OLS table, and `STAIS` mediation inside `.omv`. With N = 34
and cross-sectional measures, confidence intervals are wide, mediation cannot
show causal direction, and separating fibromyalgia from chronic pain requires a
chronic-pain control arm.

## Questions for the authors

1. Will the manuscript report Type-III partial effects and mood-only models
   rather than Jamovi's sequential Type-I `MANCOVA` F-tests (6.4465 and 6.8298)?
2. Were the four P2/P3 factors selected a priori blind to group differences,
   and what ERP component does `Encoding TF1SF2` represent?
3. Given `NRS-pain` collinearity (r = 0.872), can unadjusted, mood-adjusted,
   and full-covariate estimates with 95% CIs be shown side by side?

## Reproduce

Runs from the module folder in ~29–30 seconds (Python 3.12 with `numpy`,
`pandas`, `scipy`, `statsmodels`, `openpyxl`):

```bash
python3 reproduce.py
```

See [DETAILS.md](DETAILS.md) for full 95% CIs, exact `VIF` and `STAIS`
mediation figures, and complete verification details.
