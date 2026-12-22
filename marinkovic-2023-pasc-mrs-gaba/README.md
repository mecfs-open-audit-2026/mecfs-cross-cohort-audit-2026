# Marinkovic et al. (2023) — Occipital MRS GABA+ and Glx Sensitivity Audit in PASC

Sensitivity audit of Marinkovic et al., *Brain Sciences* (2023,
[DOI 10.3390/brainsci13121666](https://doi.org/10.3390/brainsci13121666),
[`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/)) using the
public workbook `marinkovic_2023_data.xlsx` (N = 38: 18 PASC, 20 controls).
Research use only; not clinical advice.

## Summary

Marinkovic et al. used magnetic resonance spectroscopy (a brain scan measuring
chemical concentrations) in 38 young adults and reported lower visual-cortex
GABA+ in post-acute COVID-19 syndrome (PASC) after adjusting for gray matter,
sex, and alcohol intake (p = 0.018). Re-analyzing the authors' public workbook
reproduces that adjusted difference closely (p = 0.0192, -0.78 SD), and every
leave-one-out refit stays below p = 0.05 under the paper's model. However,
statistical significance appears only after controlling for alcohol intake (a
covariate disclosed by the authors); without alcohol, the group difference is
not statistically significant (p = 0.101 unadjusted). Sleep-medication records
are missing for half of the PASC group (9 of 18), leaving medication effects
open, while glutamate-glutamine (`Glx`) did not differ.

## Main findings

The deposited dataset has zero duplicate spectra and valid tissue fractions
(0.990–1.010). Fitting the paper's primary model (`gm_ratio + sex + alcohol`)
reproduces F(1, 33) = 6.07, p = 0.0192 (-0.784 SD, 95% CI -1.43 to -0.14;
permutation p = 0.0198 vs published F = 6.15, p = 0.018). All 38 leave-one-out
fits remain below p = 0.05 under ordinary least squares (max p = 0.0445), and
31 of 38 under HC3 heteroskedasticity-adjusted standard errors (max p = 0.0808).

Statistical significance relies on the alcohol covariate. Unadjusted `GABA+/w`
is -0.535 SD (p = 0.1005), and adjusting for gray matter and sex alone gives
-0.493 SD (p = 0.1215). PASC participants reported more alcohol per drinking
day than controls (4.45 vs 1.69 drinks, Welch p = 0.0313), and adding alcohol
alone yields -0.804 SD (p = 0.0183). The authors disclosed this covariate in
the Abstract and Methods and noted that alcohol did not correlate significantly
with `GABA+/w` overall (r = 0.212, p = 0.202).

Scan quality checks do not explain away the result. All 38 scans met the <=12%
fit-error threshold and quality metrics did not differ by group (Welch
p = 0.101–0.151). Adding the two non-GABA quality metrics (`NAAFWHM` and
`NAAFitError`) leaves `GABA+/w` nearly unchanged (-0.735 SD, p = 0.0425).
Adding `GABAFitError/water` shrinks the estimate (-0.297 SD, p = 0.2825), but
because `GABAFitError` divides fit residuals by fitted GABA+ amplitude
(`SD_resid / GABA_amp`, Spearman rho = -0.504), adjusting for it mixes fit
quality with the outcome itself.

Sleep-medication records (`PSQI_meds`) exist for all 20 controls (all non-users)
but only 9 of 18 PASC participants (3 coded 4, 6 coded 1). Comparing the 6
known PASC non-users to controls gives +0.128 SD (p = 0.682), whereas the 9
PASC participants missing `PSQI_meds` still show -0.782 SD (p = 0.0244). The
result is therefore not driven solely by the 3 known users, though data are too
sparse to evaluate sleep drugs. Neither `Glx/w` (-0.368 SD, p = 0.263) nor
`Glx/GABA+` (+0.121 SD, p = 0.715) differed.

### Key models for occipital `GABA+/w` (full-cohort SD units)

| Model (N = 38 unless noted) | n (PASC/Ctrl) | `GABA+/w` stdb [95% OLS CI] | p_ols (p_fl5k) | LOO < 0.05 |
|---|---:|---|---:|---:|
| Unadjusted (`M0`) | 38 (18/20) | -0.535 [-1.18, +0.11] | 0.1005 (0.0992) | 1/38 |
| `gm_ratio + sex` (no alcohol) | 38 (18/20) | -0.493 [-1.12, +0.14] | 0.1215 (0.1154) | 1/38 |
| Paper `M1` (`gm_ratio + sex + alc`) | 38 (18/20) | -0.784 [-1.43, -0.14] | 0.0192 (0.0198) | 38/38 |
| `M1 + NAA_QC` (non-circular) | 38 (18/20) | -0.735 [-1.44, -0.03] | 0.0425 (0.0412) | 23/38 |
| `M1 + GABAFitError` (coupled) | 38 (18/20) | -0.297 [-0.85, +0.26] | 0.2825 (0.2869) | 0/38 |
| `M1` in PASC missing `PSQI_meds` | 29 (9/20) | -0.782 [-1.45, -0.11] | 0.0244 (0.0258) | 28/29 |

## What holds up and limits

The adjusted `GABA+/w` result reproduces directly from public data, survives
non-circular NAA quality adjustment, and is not driven by one outlier, and the
authors transparently shared data and disclosed the alcohol covariate. Because
N = 38 is small, significance depends on adjusting for alcohol, and
sleep-medication logs are missing for half of PASC, replication in larger
alcohol-matched cohorts with complete medication records is needed.

## Questions for the authors

1. Does lower occipital `GABA+/w` replicate in larger cohorts matched on recent
   alcohol intake?
2. Why are `PSQI_meds` entries missing for 9 of 18 PASC participants, and were
   GABAergic hypnotics used in that unrecorded half (also clarifying code 4)?
3. Is raw spectral fitting-residual SD (unnormalized by GABA+ amplitude)
   balanced between PASC and controls?

## Reproduce

Runs in ~6 seconds on a live download of `marinkovic_2023_data.xlsx` (26 KB):

```bash
python marinkovic-2023-pasc-mrs-gaba/reproduce.py
# Optional: --cache-dir /path/to/cache --xlsx /path/to/marinkovic_2023_data.xlsx
```

See [DETAILS.md](DETAILS.md) for the complete 9-model table (including HC3
standard errors, Freedman-Lane permutations, alcohol-only and `PSQI_meds`
subsets, and `Glx/w`).
