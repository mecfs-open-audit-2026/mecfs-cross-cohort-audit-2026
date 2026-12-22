# Han et al. (2026): Circulating MicroRNA Ratios in Long COVID

Paper: Han, Lukovic, Müller-Zlabinger, Hasimbegovic, Gyöngyösi, Hamzaraj et al.,
*Communications Medicine* (Aug 20, 2026),
[DOI 10.1038/s43856-026-01854-6](https://doi.org/10.1038/s43856-026-01854-6)
(`PMC13824411`; Vienna POSTCOV Registry).
Public data: Springer Nature workbooks
[`MOESM4`](https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-026-01854-6/MediaObjects/43856_2026_1854_MOESM4_ESM.xlsx)
(discovery RNA-seq, n = 40) and
[`MOESM5`](https://static-content.springer.com/esm/art%3A10.1038%2Fs43856-026-01854-6/MediaObjects/43856_2026_1854_MOESM5_ESM.xlsx)
(PCR training n = 104 and external test n = 127). Research use only; not
clinical advice.

**Verdict:** Main claim affected — discovery RNA sequencing and both PCR
validation cohorts point in exact opposite directions on all four validated
microRNAs and both headline ratios, and PCR batch drift exceeds the disease gap;
within PCR alone, both ratios stay lower in Long COVID across both batches.

## Summary

Han et al. profiled serum microRNAs across three Vienna cohorts and proposed two
ratios (`hsa-miR-484/hsa-miR-126-3p` and `hsa-miR-345-5p/hsa-miR-223-3p`) as
Long COVID biomarkers, stating that the ratios were consistently lower in
patients across both RNA sequencing and PCR. Re-analyzing the deposited raw
sequencing counts and PCR source tables shows a 180-degree sign flip: all four
validated microRNAs and both ratios are higher in Long COVID in RNA sequencing
yet lower in both PCR cohorts. Between the two PCR batches, technical drift is
2.3 to 4.0 times larger than the patient-control gap, explaining why the locked
probability cutoff gave 3.2% external specificity (1 of 31 controls). Neither
ratio reaches p < 0.05 in the paper's multivariable logistic models, and all 71
healthy controls were pre-vaccine May–June 2020 samples stored 1 to 3 years
longer than patient draws.

## Main findings

In `MOESM4` (20 Long COVID vs 20 controls, 1,869 microRNAs), `hsa-miR-484`,
`hsa-miR-345-5p`, and `hsa-miR-210-3p` are higher in Long COVID (+0.41 to +0.56
log2 fold change) and `hsa-miR-9-5p` is lower (-0.27), matching Supplementary
Tables S3–S4. On the library-size-invariant log2 ratio scale,
`miR-484/miR-126-3p` is +0.964 higher in Long COVID (p = 5.9e-5; score 0.873
for higher-in-LC versus 0.128 for lower-in-LC). In both PCR cohorts (`MOESM5`,
where inverted cycle thresholds assign higher numbers to higher abundance), all
four microRNAs and both ratios flip direction completely.

| Biomarker or ratio | Discovery RNA-seq (20 vs 20) | PCR Batch 1 (85 vs 19) | PCR Batch 2 (96 vs 31) | Concordance |
|---|---|---|---|---|
| `hsa-miR-484` | +0.564 higher (p = 3.1e-4) | -0.410 lower (p = 0.011) | — | Reversed 180 deg |
| `hsa-miR-345-5p` | +0.453 higher (p = 8.8e-4) | -0.461 lower (p = 0.013) | — | Reversed 180 deg |
| `hsa-miR-210-3p` | +0.413 higher (p = 0.066) | -0.551 lower (p = 0.0058) | — | Reversed 180 deg |
| `hsa-miR-9-5p` | -0.274 lower (p = 0.189) | +1.054 higher (p = 0.017) | — | Reversed 180 deg |
| `miR-484 / miR-126-3p` | +0.964 higher (p = 5.9e-5; AUC lo 0.128) | -0.580 lower (p = 2.0e-4; AUC lo 0.774) | -0.340 lower (p = 0.032; AUC lo 0.629) | Reversed |
| `miR-345-5p / miR-223-3p` | +0.495 higher (p = 0.057; AUC lo 0.323) | -0.709 lower (p = 0.0089; AUC lo 0.693) | -0.714 lower (p = 5.4e-5; AUC lo 0.742) | Reversed |

From PCR Batch 1 to Batch 2 (`Fig 4E`–`4F`), `miR-484/miR-126-3p` shifted by
-1.358 cycles in controls (p = 2.3e-7) and -1.118 in patients (p = 4.5e-18),
which is 2.34 times the Batch 1 gap (-0.580) and 3.99 times the Batch 2 gap
(-0.340); `miR-345-5p/miR-223-3p` drifted -0.948 cycles (1.34x its gap). In
Table 2 multivariable logistic regression, neither ratio passes p < 0.05
(Model 1 p = 0.121 and 0.136; adjusted Model 2 p = 0.085 and 0.164). Both
denominators (`miR-126-3p`, `miR-223-3p`) are platelet-enriched in serum, while
a red-cell hemolysis proxy in RNA-seq did not differ (p = 0.337).

## What holds up and limits

The authors deserve credit for releasing raw counts, PCR source tables, and
Transparent Peer Review files, and for openly disclosing external miscalibration
(3.2% specificity) and the 1-to-3-year storage and vaccination gap of the
May–June 2020 controls. Within PCR alone, both ratios stay lower in Long COVID
across both batches (`miR-345-5p/miR-223-3p` Batch 2 AUC = 0.742). Without
sample-level platelet counts or PCR scripts, this audit cannot distinguish a
sequencing label swap, a PCR sign inversion, or a matrix shift, nor exclude a
modest difference against time-matched post-COVID controls.

## Questions for the authors

1. Why do all four validated microRNAs and both headline ratios reverse sign
   between deposited `MOESM4` sequencing counts and `MOESM5` PCR tables?
2. Were `MOESM4` group columns inverted, or were PCR cycle thresholds left
   un-inverted before global-mean subtraction?
3. Do either ratio separate Long COVID from time-matched, vaccinated 2021–2023
   recovered controls run in the same PCR batch?

## Reproduce

Runs in ~2–3 seconds cold (~230 MB RSS) directly on Springer Nature's `MOESM4`
and `MOESM5` workbooks. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python han-2026-postcov-mirna-ratios/reproduce.py
# Optional: --cache-dir /path/to/cache  --moesm4 <xlsx>  --moesm5 <xlsx>
```
