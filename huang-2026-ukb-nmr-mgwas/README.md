# Huang et al. (2026): UK Biobank Blood-Metabolite Genetic Study

Paper: Huang, Muneeb, Armstrong et al., *iScience* 29(1):114316 (Jan 2026), [DOI
10.1016/j.isci.2025.114316](https://doi.org/10.1016/j.isci.2025.114316)
(`PMC12796752`, PMID 41536999).
Public data: Supplementary workbook (`mmc2.xlsx`, Data S1–S8), Supplemental Table S2
(`mmc1.pdf`), and full Mendeley summary statistics
([`doi:10.17632/ch3mb4x8jk.1`](https://doi.org/10.17632/ch3mb4x8jk.1)). Research use
only; not clinical advice.

**Verdict:** Main claim affected (ME/CFS-specific genetic differences) — ordinary regression on the authors' Mendeley summary statistics yields 0 of 65 (and 0 of 4,050) gene-by-disease hits; shared population metabolite genes (104 of 112) and raw unadjusted metabolite shifts (87 of 135) reproduce, and differences below ~0.27 SD remain open.

## Summary

Huang et al. analyzed 135 nuclear magnetic resonance (NMR) blood metabolites in 875
UK Biobank participants with self-reported ME/CFS and 36,033 healthy controls,
reporting 112 genetic associations in ME/CFS and 65 SNP–metabolite pairs whose
genetic effects appeared to differ between groups. Testing patients versus controls
on the authors' own ordinary-regression summary statistics on Mendeley yields 0 of
65 published hits and 0 of 4,050 tested pairs passing Bonferroni correction
(smallest p = 9.78e-5 at `HSD11B1`). Exact reproduction of all 4,050 heterogeneity
statistics traces the 65 hits to unequal metabolite-proxy conditioning under the
Covariate Multi-phenotype Studies (CMS) method, plus 4 control p-values that
underflowed to zero. Ordinary regression has 80% power only for differences of about
0.27 SD, so smaller real genetic differences stay open, while shared population
metabolite genes (104 of 112) and raw unadjusted metabolite shifts (87 of 135)
reproduce directly.

## Main findings

Comparing patient and control effects on the authors' own ordinary-regression
columns (`_betaMA`, `_pvalMA` in Mendeley) leaves 0 of 65 published hits and 0 of
4,050 computable pairs below the Bonferroni cutoff of 1.23e-5. The smallest ordinary
p-value is 9.78e-5 at `HSD11B1` (`SCGN` p = 0.093, `LINC01701` p = 0.068).

| Audit domain | What reproduces directly | Key methodological finding |
|---|---|---|
| Ordinary-regression heterogeneity (`_betaMA`) | 0 of 65 hits and 0 of 4,050 pairs pass P < 1.23e-5 | Min P = 9.78e-5 (`HSD11B1`); 80% power requires ~0.27 SD |
| Exact `METAL` heterogeneity (`Data S6`) | 4,050 of 4,050 rows match to 3 decimals (r = 1.000000) | Inverse-variance `METAL` on CMS gives 499–534 hits (more, not fewer) |
| Unequal CMS proxy conditioning | Proxies absorb 87.1% variance in ME/CFS vs 0.6% in controls | Shrinks p-values in 38 ME-only pairs; removes patient effects in 26 control-only pairs (slope +0.73 -> -0.07) |
| Zero-p underflow (`c2_pval = 0`) | 4 of 65 hits enter `METAL` capped at `1e-300` (`CPS1`, 3 `TMEM258`) | `CPS1 rs1047891–Gly` shows no difference in any version (P = 0.034–0.939) |
| Shared mQTLs & raw shifts (`Data S2`/`S3`) | 104 of 112 population mQTLs and 87 of 135 raw NMR shifts reproduce | Table 1 baseline gaps: sex (75% vs 53% F), meds (19%–40% vs <1%), comorbidities (7%–26% vs 0%) |

Switching `METAL`'s weighting formula alone would not remove the 65 hits:
inverse-variance testing on CMS estimates yields 499 to 534 hits. The core driver is
unequal CMS conditioning (87.1% vs 0.6% variance absorbed by metabolite proxies
alone). In 38 ME/CFS-only pairs, extra proxies shrank patient p-values; in 26
control-only pairs (median 15 vs 2.5 proxies), conditioning removed the patient
genetic effect itself, dropping the patient-on-control slope from +0.73 in ordinary
regression to -0.07 under CMS (e.g., `LDLR–LDL_P` fell from +0.156 to -0.013 in
patients while staying +0.222 in controls). As an exception, `SCGN`, `ADAP1`, and
`CD40` had high absorbed variance in both groups and are settled by the
ordinary-regression test.

## What holds up and limits

The authors deserve credit for posting full ordinary and CMS summary statistics on
Mendeley, printing ordinary p-values in `Data S3`, and framing their findings as
preliminary; the paper itself also discusses winner's curse and the limits of
self-reported diagnosis. General-population mQTLs (104 of 112) and raw metabolite shifts (87 of
135) reproduce cleanly, though baseline medication and comorbidity gaps require
individual-level UK Biobank adjustment. Ordinary regression has 80% power only for
differences around 0.27 SD (median SE_diff = 0.0516), so smaller genuine
gene-by-ME/CFS interactions are not ruled out.

## Questions for the authors

1. Because the deposited ordinary-regression estimates (`_betaMA`, `_pvalMA`) yield
   0 of 65 (0 of 4,050) heterogeneity hits while unequal CMS proxy selection moves
   the 26 control-only pairs from slope +0.73 to -0.07, should future tests use
   matched covariates or ordinary regression?
2. Can the authors confirm `Data S6` used `METAL`'s sample-size Z scheme with `p =
   0` set to `1e-300` and signs from `cfs_beta_adj` (reproducing 4,050 of 4,050
   rows)?
3. How many of the 87 unadjusted NMR shifts in `Data S2` remain significant after
   adjusting for age, sex, BMI, fasting time, medications, and comorbidities?
4. Inside GREAT's +/- 1,000 kb window on the 24 lipid-dominated DeGAs components
   (99.97%–100% lipid variance), do `SLC18A1` (18 of 18 shared with `LPL`), `NLRC5`
   (6 of 7 with `CETP`), and `AQP9` (8 of 9 with `LIPC`) survive conditioning on
   those lead loci?

## Reproduce

Runtime is about 3.5 minutes cold (streams and SHA-256 verifies Mendeley stats
without saving 8.8 GB files) or 6 seconds with `--skip-mendeley`. Full formulation
comparisons, per-locus tables, underflow rows, and DeGAs details are in
[DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python huang-2026-ukb-nmr-mgwas/reproduce.py
# Fast workbook-only checks (~6 s):
OMP_NUM_THREADS=1 python huang-2026-ukb-nmr-mgwas/reproduce.py --skip-mendeley
```
