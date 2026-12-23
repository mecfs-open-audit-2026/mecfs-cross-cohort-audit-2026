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

**Verdict:** **Main result holds** — both ratios are lower in Long COVID across both
PCR cohorts as the abstract reports; however, the deposited RNA-seq counts
contradict the Discussion's statement that `miR-484/miR-126-3p` was consistently
lower across both platforms (+0.96 log2 higher in RNA-seq vs -0.58 and -0.34
lower in PCR).

## Summary

Han et al. profiled serum microRNAs across three Vienna cohorts and proposed two
ratios (`hsa-miR-484/hsa-miR-126-3p` and `hsa-miR-345-5p/hsa-miR-223-3p`) as
Long COVID biomarkers. The abstract's main claim reproduces in the deposited PCR
tables: both ratios are lower in Long COVID in the PCR training cohort and in
the external PCR cohort (where `miR-484/miR-126-3p` is borderline), and the
locked two-ratio logistic model reaches an external discrimination score of
0.715 (the paper reports 0.676 with age and sex). However, the Discussion states
that `miR-484/miR-126-3p` appeared *"in both the RNA-seq and the RT-qPCR cohort
with consistently lower ratio values in long COVID patients compared to
controls"*, whereas the deposited RNA-seq counts show the opposite direction
(+0.96 log2 higher in Long COVID), matching the paper's own Supplementary Table
S3 for the individual microRNAs listed there. Separately, a shift between PCR
cohorts explains the poor specificity (3.2%) of a fixed cutoff, and healthy
controls were unvaccinated May–June 2020 donors recruited about 9 to 35 months
earlier than Long COVID patients.

## Main findings

In the deposited discovery RNA-seq counts (`MOESM4`, 20 Long COVID vs 20
controls, 1,869 microRNAs), `hsa-miR-484` (+0.56), `hsa-miR-345-5p` (+0.45),
and `hsa-miR-210-3p` (+0.41) are higher in Long COVID, in the same direction as
Supplementary Table S3 for those three microRNAs (the paper's own Table S3
therefore reflects the opposite direction from PCR; `hsa-miR-9-5p` is not in
Table S3 and Table S4 lists target genes). On the library-size-invariant log2
ratio scale, `miR-484/miR-126-3p` is +0.964 higher in Long COVID (95% CI +0.542
to +1.386, Welch p = 5.8e-5; discrimination 0.873 for higher-in-LC vs 0.128 for
lower-in-LC).

In `MOESM5`, single-microRNA measurements are deposited for the PCR training
cohort (Batch 1) only (`Fig 3A`), while both ratios are given for both PCR
cohorts (`Fig 4E`–`4F`). The Transparent Peer Review file states that PCR values
were computed as `45 - Ct` minus the per-sample panel mean, and PCR levels rise
with sequencing abundance across the 15-microRNA panel (rank correlation +0.73
to +0.82), confirming that higher PCR numbers represent higher abundance. Thus
the disagreement is not a sign-convention artifact: direction reverses clearly
for `hsa-miR-484`, `hsa-miR-345-5p`, and `miR-484/miR-126-3p`, shows the same
non-significant tendency for `hsa-miR-210-3p` (+0.41, 95% CI -0.03 to +0.86)
and `miR-345-5p/miR-223-3p` (+0.50, 95% CI -0.02 to +1.01), and shows no clear
sequencing difference for `hsa-miR-9-5p` (-0.27, 95% CI -0.69 to +0.14; median
difference near zero). The deposited `MOESM4` labels agree with Table S3 in sign
for all 17 microRNAs listed there (`hsa-miR-126-3p` is not in Table S3); the
files do not show why the platforms disagree.

| Biomarker or ratio | Discovery RNA-seq mean diff, 95% CI (20 vs 20; Welch p) | PCR Batch 1 mean diff, 95% CI (85 vs 19; Welch / rank p) | PCR Batch 2 mean diff, 95% CI (96 vs 31; Welch / rank p) | Cross-platform pattern |
|---|---|---|---|---|
| `hsa-miR-484` | +0.56 (+0.28 to +0.85; p = 3.1e-4) | -0.37 (-0.63 to -0.10; p = 0.0073 / 0.011) | — (not deposited) | Opposite sign |
| `hsa-miR-345-5p` | +0.45 (+0.20 to +0.71; p = 8.8e-4) | -0.51 (-0.94 to -0.08; p = 0.021 / 0.013) | — (not deposited) | Opposite sign |
| `hsa-miR-210-3p` | +0.41 (-0.03 to +0.86; p = 0.066) | -0.65 (-1.14 to -0.16; p = 0.012 / 0.0058) | — (not deposited) | Opposite tendency (seq NS) |
| `hsa-miR-9-5p` | -0.27 (-0.69 to +0.14; p = 0.189) | +1.06 (+0.18 to +1.95; p = 0.020 / 0.017) | — (not deposited) | No clear seq diff |
| `miR-484 / miR-126-3p` | +0.96 (+0.54 to +1.39; p = 5.8e-5) | -0.58 (-0.95 to -0.21; p = 0.0033 / 2.0e-4) | -0.34 (-0.69 to +0.01; p = 0.055 / 0.032) | Opposite sign (B2 borderline) |
| `miR-345-5p / miR-223-3p` | +0.50 (-0.02 to +1.01; p = 0.059) | -0.71 (-1.18 to -0.24; p = 0.0044 / 0.0089) | -0.71 (-1.04 to -0.39; p = 5.4e-5 / 5.4e-5) | Opposite tendency (seq NS) |

*Note: Table reports mean differences (Long COVID minus control) and 95% Welch
intervals throughout; median differences for PCR Batch 1 single microRNAs are in
[DETAILS.md](DETAILS.md). In PCR Batch 2, `miR-484/miR-126-3p` is borderline
(rank test p = 0.032, Welch t-test p = 0.055; the paper's Figure 4 legend notes
it as not significant in the test cohort).*

Rebuilding the two-ratio logistic model on PCR Batch 1 from `MOESM5` matches
Table 2 exactly (odds ratios 0.516 and 0.600; multivariable p = 0.121 and
0.136). Neither ratio passes p < 0.05 when entered together because the two
ratios are correlated (r = 0.56); together they are associated with group
(likelihood-ratio p = 0.005), and each is associated alone (p = 0.009 and
0.008). Locked on Batch 1 and evaluated on Batch 2, the two-ratio model reaches
an external area under the curve (AUC) of 0.715 (95% bootstrap CI 0.60 to 0.82), compared with 0.676
(0.564 to 0.792) reported in the paper for the model including age and sex.

Between PCR Batch 1 and Batch 2, both controls and patients shifted downward by
similar amounts: for `miR-484/miR-126-3p`, the shift in controls (-1.36 cycles,
p = 2.3e-7) is 2.3 times the Batch 1 gap (-0.58) and 4.0 times the Batch 2 gap
(-0.34), while patients shifted -1.12 cycles; for `miR-345-5p/miR-223-3p`, the
control shift (-0.95 cycles) is 1.3 times its gap (-0.71), and patients shifted
-0.95 cycles. As the authors themselves discuss, this shift between PCR cohorts
explains the poor specificity of a fixed cutoff (3.2% external specificity), not
the within-cohort case-control differences. Supplementary Table S5 notes
platelet enrichment for `miR-223-3p`, while a red-cell hemolysis proxy in
RNA-seq did not differ between groups (p = 0.337).

## What holds up and limits

The paper's abstract claim holds in the deposited PCR source files: both ratios
are lower in Long COVID in both PCR cohorts (`miR-345-5p/miR-223-3p` Batch 2
AUC = 0.742; locked two-ratio external AUC = 0.715), though Batch 2
`miR-484/miR-126-3p` is borderline. The authors deserve credit for releasing raw
counts, PCR source tables, and Transparent Peer Review files, and for openly
disclosing the external cutoff miscalibration (3.2% specificity), recruitment
dates, vaccination status, and the lack of time-matched controls. All 71 healthy
controls were COVID-naive, unvaccinated May–June 2020 donors recruited about 9
to 35 months earlier than the March 2021–April 2023 Long COVID patients, which
implies longer storage (our inference; the authors disclose recruitment dates
and vaccination status rather than storage time). Without sample-level platelet
counts, run dates, or sequencing-to-PCR bridging samples, the deposited files do
not show why the two platforms disagree or whether the PCR gap persists against
time-matched, vaccinated post-COVID controls.

## Questions for the authors

1. Why do `hsa-miR-484`, `hsa-miR-345-5p`, and the `miR-484/miR-126-3p` ratio
   have opposite signs in the deposited `MOESM4` sequencing counts (and
   Supplementary Table S3) compared with the `MOESM5` PCR tables, despite the
   Discussion stating that `miR-484/miR-126-3p` was consistently lower in both
   cohorts?
2. Could the authors check the `MOESM4` group labels for `hsa-miR-126-3p` (not
   listed in Table S3) and whether any samples were assayed on both RNA-seq and
   RT-qPCR to clarify the cross-platform discrepancy?
3. Do either ratio separate Long COVID from time-matched, vaccinated 2021–2023
   recovered controls run in the same PCR cohort?

## Reproduce

Runs in ~2–3 seconds cold (~230 MB peak memory) directly on Springer Nature's `MOESM4`
and `MOESM5` workbooks. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python han-2026-postcov-mirna-ratios/reproduce.py
# Optional: --cache-dir /path/to/cache  --moesm4 <xlsx>  --moesm5 <xlsx>
```
