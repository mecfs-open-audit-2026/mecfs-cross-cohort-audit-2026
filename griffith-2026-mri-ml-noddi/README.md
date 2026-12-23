# Griffith University / NCNED (Dec 2026) — Structural MRI ML (`PMC13873781`) and NODDI Audits

Audits of Huynh et al., *Frontiers in Neurology* (Dec 2, 2026,
[`PMC13873781`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13873781/),
[DOI 10.3389/fneur.2026.1906190](https://doi.org/10.3389/fneur.2026.1906190))
and Singh et al., *Frontiers in Neuroscience* (Dec 18, 2026,
[DOI 10.3389/fnins.2026.1986467](https://doi.org/10.3389/fnins.2026.1986467)),
parsed live from XML and `Data_Sheet_1.docx`. Neither study deposited raw MRI
features or code. Research use only; not clinical advice.

**Verdict:** **Partial** (two separate papers) — in Singh et al., the two ME/CFS clusters are fragile rather than refuted (surviving correction over the paper's 18 maps, not wider families, while 3 Long COVID brainstem clusters hold).

In Huynh et al., sex/age alone separate groups strongly (sex-only area under the curve, AUC, 0.69; sex + age 0.74) and pre-CV selection yields ~0.87 on simulated noise.

## Summary

Two December 2026 MRI papers from Griffith University / NCNED reported strong
machine-learning classification for ME/CFS (AUC = 0.86, Huynh et al.) and
white-matter microstructural differences in ME/CFS and Long COVID (Singh et
al.), without releasing feature tables or code. In Huynh et al., patients and
controls differed sharply in sex (71.7% vs 34.3% female) and age (45.1 vs 39.9
years) — demographics that alone reach AUC = 0.738 and were preserved by
`CovBat` — while selecting 26 features across all participants before
cross-validation leaks test labels: a simulation of this kind of selection step
on pure white noise gives about 0.87 (vs 0.49 when nested inside folds; our
simulation, not a re-run of the paper's pipeline). In Singh et al.,
false-discovery adjustment ran only on the 11 clusters already filtered below
p = 0.05; three Long COVID brainstem clusters hold up across wider corrections,
whereas the two ME/CFS clusters are fragile rather than refuted (surviving
correction over the paper's 18 maps, dropping out under broader family sizes),
span only 8.6–12.4 native voxels after 8x upsampling, and accompany tables with
impossible 95% confidence intervals.

## Main findings

In Huynh et al. (`PMC13873781`, N = 173: 106 ME/CFS vs 67 controls), sex
(OR = 4.85, p = 1.74e-6) gives zero-biology AUC = 0.687, age (p = 0.0065) gives
0.620, and both combined reach AUC = 0.738 (scanner p = 0.533 is minor).
Passing `age` and `sex` as `mod` into `CovBat` preserves rather than removes
demographic morphology. Selecting features (279 -> 26) across all 10 outer folds leaks test labels: a
simulation of this kind of selection step on pure white noise gives about 0.87
(LR AUC = 0.867 and SVM = 0.857 vs leak-free 0.489 and 0.492; our simulation,
not a re-run of the paper's pipeline), and adding `CovBat`-preserved demographic morphology hits 0.898 and
0.892. `Data_Sheet_1.docx` also notes post-hoc hyperparameter narrowing (`SVM`
`C` in a 0.10 log10-decade range), and Table 5 shows `Testing > Validation` AUC
in 4 of 5 models.

In Singh et al. (`10.3389/fnins.2026.1986467`), 4-decimal recomputation
confirms Benjamini–Hochberg false-discovery rate (BH-FDR) ran only on the 11 pre-filtered p < 0.05 clusters. Correcting
across 18 named directional maps keeps 8 of 11 clusters (both ME/CFS clusters
stay at q = 0.013 and 0.036); one drops at m = 25 (q = 0.050), and both drop at
m = 70 (0.050 and 0.140), m = 100, or Bonferroni over 18 maps (0.090 and
0.288). Unsmoothed (`FWHM = 0 mm`) 2 mm³ -> 1 mm³ resampling violates SPM12
RFT smoothness assumptions and inflates voxel counts 8x (69–99 reported voxels
= 8.6–12.4 native voxels on the cortical CSF boundary where control `FWF` hits
0.51). Two Table 95% CIs are impossible: right amygdala ME/CFS (0.54 ± 0.04)
reports [0.50, 0.54] (exact [0.527, 0.553]), and left pons (0.70 ± 0.03)
reports [0.67, 0.70] (exact [0.690, 0.710]). BMI and head motion are omitted,
Long COVID is 9.42 years older (p = 0.0136), and 0 clinical correlations pass
FDR.

### Core simulation and multiplicity checks

| Audit check | Live-computed result | Comparison |
|---|---|---|
| Huynh Table 1 `Sex + Age` alone (N = 173) | Zero-biology AUC = 0.7381 | Preserved by `CovBat` `mod` |
| Huynh-style 3-stage selection on white noise (our simulation) | Leaked LR = 0.8674, SVM = 0.8572 | Leak-free 0.4889 / 0.4920 (not a re-run of paper's pipeline) |
| Huynh noise + `Sex + Age` proxy | Leaked LR = 0.8978, SVM = 0.8922 | Leak-free 0.5983 / 0.6021 (+0.30) |
| Singh BH on pre-filtered m = 11 | 11/11 pass (2/2 ME/CFS) | Exact 4-decimal match |
| Singh BH m = 18 / m = 70 / Bonf 18 | 8/11 -> 4/11 (2/2 -> 0/2 ME/CFS) | 3/3 LC brainstem NDI survive all |
| Singh unsmoothed 2 mm³ -> 1 mm³ | 69–99 voxels = 8.6–12.4 native | `FWHM = 0 mm`; 2 impossible CIs |

## What holds up and limits

In Singh et al., the three Long COVID brainstem `NDI` clusters survive every
family size tested, and scanner balance in Huynh et al. is minor (p = 0.533).
Because neither study released feature tables or scripts, these checks use
published tables, supplements, and matched-dimension simulations.

## Questions for the authors

1. For Huynh et al., what AUC results when feature selection and tuning run
   entirely inside each training fold on sex- and age-matched controls?
2. For Singh et al., which values are right for the two impossible 95% CIs, and can native
   cluster sizes be reported with age, head-motion covariates, and map-level FDR?

## Reproduce

```bash
python griffith-2026-mri-ml-noddi/reproduce.py
# Optional: --n-rep 25  (default 10 runs in ~45 seconds)
```

See [DETAILS.md](DETAILS.md) for the full zero-biology breakdown, all family
sizes (m = 11 to 100), and the winner's-curse simulation.
