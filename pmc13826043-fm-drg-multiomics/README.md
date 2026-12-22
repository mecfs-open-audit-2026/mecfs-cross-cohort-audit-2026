# Hall et al. (2026) — Fibromyalgia DRG RNA-Seq and Metabolomics Audit (`PMC13826043`)

Hall et al. (NIH/NIDCR & UT Dallas). *Neurobiology of Pain* 20, 100243 (2026), PMID
43129711, [`PMC13826043`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13826043/), DOI
[`10.1016/j.ynpai.2026.100243`](https://doi.org/10.1016/j.ynpai.2026.100243) (raw
sequencing listed under dbGaP `phs004768`). Public data checked here: open-access
workbook `mmc1.xlsx` from NCBI PMC (`Table 1`, `S1`–`S5`).

## Summary

Hall et al. profiled post-mortem L5 sensory nerve ganglia (dorsal root ganglia) from
fibromyalgia donors and controls (5 vs 7 women for RNA sequencing; 4 women vs 6
controls for metabolomics), highlighting lower `SIGLEC10` expression and presenting
tentative metabolite findings (outside the title and abstract). The supplementary
metabolomics sheet's `TT` column uses one-tailed equal-variance tests (footnote says
Welch's t-test), whereas the published Figure 5 marks are consistent with two-tailed
tests (13 of 14 plotted metabolites). Across 335 testable metabolites, 0 pass a 5%
false-discovery rate under any test we tried (0 or 1 at 10%), and a group-wide
scaling step still leaves detected patient metabolites about 1.55 times higher. In
RNA-seq, `SIGLEC10` passes both adjusted columns in the workbook and survives every
single-covariate check, though 12 samples cannot separate diagnosis cleanly from
combined body-mass index, tissue-composition, and donor-code-year differences.

## Main findings

In `S5 Metabolites`, Column `I` (`TT`) uses one-tailed equal-variance tests
(`=TTEST(..., 1, 2)` in 472 rows, plus a subset-dropped one-tailed formula in
Column `J` for 169 rows), while the footnote names Welch's t-test and methods name
no test. The published Figure 5 significance marks match two-tailed tests (13 of 14
plotted metabolites); the one-tailed column appears only in the supplementary sheet.
Across 335 testable metabolites, 0 pass q < 0.05 under every test we tried, and 0
or 1 passes q < 0.10 (one hits q = 0.066 under two-tailed equal-variance tests with
undetected values dropped). Nominal p < 0.05 counts span 18 (raw Welch) to 62–75
(equal-variance or log2). Part of that excess may reflect the paper's scaling step:
all patient values were multiplied by 5.36 to set the median ratio to 1, yet
detected metabolites still have a 1.55x median ratio in patients, making moderate
increases hard to interpret.

Per-donor intensity normalization (`PQN`) on the 235 metabolites detected in all 10
donors shows a 3.95-fold spread (0.550 to 2.170), leaving 31 of 335 nominal hits
and 0 passing q < 0.10 (min q = 0.349; female-only 4v4: 14 of 333 nominal, min
q = 0.778). Plotted medium-chain fatty acids are non-significant after `PQN`
(octanoic p = 0.94, decanoic 0.34, undecanoic 0.23, tridecanoic 0.22, lauric 0.076).

In RNA-seq (5 vs 7 women), `SIGLEC10` passes both adjusted columns in `S2`:
`padj = 0.0050` (standard independent filtering, ~21,600 genes) and
`ManAdjP = 0.0103` (same correction without independent filtering, ~44,500 genes,
where 4 of 7 coding DEGs sit above 0.05), and RT-PCR confirms lower expression
(p < 0.0005, largely in the same donors). Groups differ in BMI (39.5 vs 29.2),
`RNAlater` storage (0/5 vs 3/7), and a year inferred from the donor code (not a
field in `S1`; median 2021 vs 2017, p = 0.026). `SIGLEC10` survives every single
adjustment tried — BMI (p = 0.0037), storage (0.0017), snap-frozen only (0.0044),
inferred year alone (0.045), fat module (0.008), and macrophage module (0.014). Its
correlation with inferred year is -0.75 overall and -0.43 within groups (p = 0.16).
Adding two or three covariates in 12 donors shifts the estimate from -2.03 (-3.06
to -1.01) to between -0.92 and -1.31 with intervals crossing zero. No difference
was detected across 9 sensory ion channels (p = 0.094–0.972), though 95% CIs span
0.59–1.39 log2 units either side so moderate shifts cannot be excluded.

| Audit check (`mmc1.xlsx`) | Recomputed result |
|---|---|
| `S5` formulas vs Figure 5 | Col `I` is 1-tailed (472 rows); Fig. 5 marks match 2-tailed (13/14) |
| `S5` scaling & `PQN` (235 complete) | Remaining median ratio 1.55x after 5.36x scaling; `PQN` spread 3.95x |
| `S5` BH-FDR (335 testable) | 0/335 q < 0.05 under all tests (0–1 at q < 0.10; 18–75 nominal) |
| `SIGLEC10` in `S2` & covariate checks | Passes `padj` 0.0050 & `ManAdjP` 0.0103; survives all 1-cov checks (p <= 0.045) |
| Power (80% MDE, Student t) | 4v6: 2.1 SD nominal / 5.3 SD corrected; 5v7: 1.8 SD / 6.6 SD |

## What holds up and limits

The authors present metabolite findings tentatively ("hint at potential bacterial
imbalances", "may suggest dysbiosis", "while limited in sample size"), disclose the
BMI gap ("did not use BMI as a covariate since obesity can contribute to FMS pain"),
and list raw sequencing under dbGaP `phs004768`. With 4 vs 6 and 5 vs 7 donors, 80%
power needs 2.1 and 1.8 SD nominally (5.3 and 6.6 SD corrected), so failing
correction does not show metabolites are unchanged, and joint attenuation in 12
donors does not rule out a true `SIGLEC10` shift in a larger matched cohort.

## Questions for the authors

1. Why does `S5` Column `I` use one-tailed equal-variance formulas (and `J` drop
   three donors) when the footnote cites Welch's t-test and Figure 5 aligns with
   two-tailed tests?
2. Why does a 1.55-fold median ratio remain across detected metabolites after the
   5.36-fold scaling step, and do any plotted fatty-acid differences survive
   per-donor normalization?
3. Does the `SIGLEC10` reduction replicate in an independent cohort matched for BMI,
   tissue composition, storage buffer, and collection period?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~9 s live PMC download; prints zero donor codes
or individual medical details). Full tables are in [DETAILS.md](DETAILS.md).

```bash
python pmc13826043-fm-drg-multiomics/reproduce.py
```
