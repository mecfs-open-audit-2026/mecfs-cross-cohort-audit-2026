# DTI-ALPS Methodological Critique (Public GWAS Reanalysis)

Summary-level GWAS critique adding genetic evidence to imaging critiques of
`DTI-ALPS` applied to ME/CFS
([DOI 10.3389/fnins.2026.1875420](https://doi.org/10.3389/fnins.2026.1875420)),
using public UK Biobank (`GCST90454295`, `GCST90244151`, Oxford BIG40) and
DecodeME GWAS-1 ([`OSF:rgqs3`](https://osf.io/rgqs3/)) summary data. Research
use only; does not measure fluid clearance or provide clinical advice.

## Summary

A 2026 MRI study of 31 ME/CFS patients and 27 controls found a lower `DTI-ALPS`
index (1.44 vs 1.51, p = 0.014) and interpreted it as impaired brain waste
clearance via the glymphatic system. Using public genetic summaries from over
31,000 UK Biobank brain scans, we checked how much common genetic variation in
`DTI-ALPS` is shared with white-matter fiber geometry and ventricular size
versus free water and visible perivascular spaces. Tensor mode (`MO`, 44.6%)
and ventricular CSF volume (`VM`, 30.8%) each explain large shares of
`DTI-ALPS` common-variant variance, whereas free water (`ISOVF`, 0.6%) and
perivascular spaces (`PVS`, 0.7%) each explain under 1%. `DTI-ALPS` also shows
no detectable genetic correlation with ME/CFS in DecodeME (`r_g` = +0.027,
p = 0.571), though GWAS summaries cannot measure clearance rates or test
non-inherited brain changes in patients.

## Main findings

Direct imaging studies already show crossing-fiber and geometry confounding of
`DTI-ALPS`. In UK Biobank GWAS summaries, higher `DTI-ALPS` covaries with a
wider `λ2 - λ3` diffusion gap (`r_g` = +0.827 in `SCR`, +0.419 in `SLF`) and
lower overall diffusivity (`λ1` -0.1057, `λ3` -0.1173, `λ2` +0.0476). High
correlation with `λ2 - λ3` is expected because `DTI-ALPS` approximates
`λ2 / λ3` on overlapping scans; Wald tests reject both an isolated middle-axis
shift (p = 1.02e-8) and a fixed-trace perpendicular swap (p = 5.31e-16).

Single-predictor variance shares separate geometry from fluid markers: tensor
mode (`MO`) alone accounts for 44.6% (95% CI 35.9%–53.4%) and ventricular CSF
(`VM`) alone for 30.8% (22.3%–39.2%), whereas free water (`ISOVF`) accounts for
0.6% and perivascular spaces (`PVS`) for 0.7% (despite detectable `PVS`
heritability, z = 5.9). In an exploratory two-predictor model, `MO + VM`
reaches 53.1% (`MO` adds ~22 points over `VM`), while `ISOVF + VM` stays at
30.8% and `ISOVF + PVS` at 0.9%. However, a prespecified same-side minus
opposite-side hemispheric test (`ALPS x -MO`, threshold +0.015) missed its
threshold (+0.0033, p = 0.146). Against DecodeME GWAS-1 (15,579 cases, 259,909
controls), `DTI-ALPS` gives `r_g` = +0.027 (-0.065 to +0.118, p = 0.571;
phase-3 +0.011; 2-trait check +0.024, p = 0.614).

### `DTI-ALPS` common-variant variance shares and genetic tests

| Predictor or genetic test | Primary LD [95% CI] | Phase-3 | Note |
|---|---|---|---|
| Tensor mode (`MO`) R² | 44.6% [35.9%, 53.4%] | 45.2% | 4-region diffusion shape |
| Ventricular CSF (`VM`) R² | 30.8% [22.3%, 39.2%] | 33.2% | Structural volume |
| Free water (`ISOVF`) R² | 0.6% | 0.0% | 4-region free water |
| Perivascular spaces (`PVS`) R² | 0.7% | 0.9% | Heritable (z = 5.9 / 4.1) |
| Exploratory `MO + VM` R² | 53.1% [45.5%, 60.6%] | 55.9% | `ISOVF + VM` = 30.8% |
| Prespecified same-side `ALPS x -MO` | +0.0033 [-0.0012, +0.0078] | +0.0040 | p = 0.146 (threshold +0.015) |
| DecodeME genetic corr (`r_g`) | +0.027 [-0.065, +0.118] | +0.011 | p = 0.571 (2-trait 0.614) |

## What holds up and limits

Huang et al. (*Nat Commun* 2025) already noted ventricular volume genetic
correlations (-0.47 to -0.42) while also reporting that 85.7% of lead ALPS
variants survive whole-brain `FA`/`MD` adjustment, and the evaluated ME/CFS
paper disclosed small sample size and manual placement (accepted before the
originator's 2026 review). Summary GWAS data cannot measure fluid clearance
rates, cannot partition water movement from fiber geometry, and cannot test
acquired ALPS differences in ME/CFS; UK Biobank also uses automated TBSS in
older adults rather than manual 3 mm ROIs in ages 18–65.

## Questions for the authors

1. Does the right-sided `DTI-ALPS` difference in the 31 vs 27 ME/CFS cohort
   persist after adjusting for local tensor mode (`MO`), ventricular volume,
   and crossing-fiber geometry?
2. Can direct CSF-flow or contrast-clearance measures be paired with diffusion
   MRI rather than inferring clearance from `DTI-ALPS` alone?

## Reproduce

Reads pre-computed LDSC jackknife matrices (not bundled); `--download` fetches
29 public EBI/BIG40 files (~7 GB), and DecodeME comes from
[`OSF:rgqs3`](https://osf.io/rgqs3/):

```bash
python dti-alps-2026/reproduce.py --data-dir /path/to/ldsc_outputs
# Optional direct per-SNP LDSC cross-check (O vs AM):
python dti-alps-2026/reproduce.py --data-dir /path/to/ldsc_outputs --snp-dir /path/to/aligned_snps
# Optional download of 29 public EBI/BIG40 GWAS files (~7 GB):
python dti-alps-2026/reproduce.py --data-dir /path/to/download_dir --download
```

See [DETAILS.md](DETAILS.md) for all upstream accessions, `SCR`/`SLF`
eigenvalues, Wald tests, and prior imaging literature.
