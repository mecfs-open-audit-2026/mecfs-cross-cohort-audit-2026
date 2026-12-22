# Slaughter et al. (2026): TarGene Biobank ME/CFS Genetic Study

Paper: Slaughter, Labayle, Roskams-Hieter, Dibble, McGrath, Beentjes, Khamseh &
Ponting, *medRxiv* v2 (Nov 16, 2026), [DOI
10.64898/2026.09.09.26362115v2](https://doi.org/10.64898/2026.09.09.26362115v2).
Public data and code: `ME_CFS_supplementary_tables.xlsx` (medRxiv v2),
`UKB1_Downsampled_Results.csv` (`edbiomedai/post_analyses_biobank_mecfs`), and
`TMLE.jl` (`TARGENE/TMLE.jl`).

**Verdict:** Main claim affected — exact tests on the preprint's own genotype tables overturn all 15 discovery and 7 replication claims (0 of 5 in *All of Us* reach p < 0.05); whether true loci emerge under calibrated tests remains open.

## Summary

Slaughter et al. applied a machine-learning genetic method (`TarGene` / `TMLE.jl`
with tuned XGBoost) to UK Biobank and *All of Us*, reporting 15 genome-wide
significant ME/CFS loci in discovery and 7 replicated loci, mostly rare variants
that appeared protective. When we apply standard exact statistical tests directly to
the preprint's own published genotype count tables, none of the 15 discovery hits
reaches genome-wide significance and none of the 7 claimed replications survives
multiple-testing correction; in *All of Us*, none of the 5 claimed replications even
reaches a raw p-value below 0.05. Reading the live `TMLE.jl` source code explains
why: with about 89 controls per case and rare variants, combining in-sample machine
learning with a small-count Wald variance formula shrinks the estimated uncertainty
whenever only a handful of patients carry the variant. This check shows that the
reported p-values reflect statistical miscalibration rather than replicated ME/CFS
risk genes, while leaving open whether true signals exist under properly calibrated
rare-variant methods.

## Main findings

Testing the authors' own published genotype counts with exact Fisher and Score tests
removes all 15 UKB1 discovery hits (0 of 176 reach p < 5e-8) and all 7 claimed
replications (0 of 168 in UKB2 and 0 of 173 in *All of Us* pass a 5% false-discovery
rate). At the strongest claimed replication, CSMD1 `rs73175505` (6 heterozygous
cases versus 1,217 controls), the exact Fisher p-value is 0.0348 rather than the
reported 3.33e-7 (a 104,474-fold gap). In addition, while 174 of 176 discovery
variants had fewer minor alleles in cases than controls, only 89 of 168 (53.0%) kept
that direction in independent UKB2.

| Claimed replicated locus (cohort) | TarGene p-value | Exact Fisher p-value | Ratio (Fisher / TarGene) |
|---|---:|---:|---:|
| `rs73175505`, CSMD1 (UKB2) | 3.33e-7 | 0.0348 | 104,474x |
| `rs117553493`, CLYBL (UKB2) | 4.34e-4 | 0.0450 | 104x |
| `rs261902`, BICD1 (AoU) | 5.71e-5 | 0.0593 | 1,038x |
| `rs76847656`, 16p11.2/TUFM (AoU) | 1.17e-4 | 0.0997 | 851x |
| `rs115186419`, ETV5 (AoU) | 1.18e-4 | 0.1405 | 1,187x |
| `rs74963073`, GRIN2A (AoU) | 2.52e-4 | 0.1195 | 474x |
| `rs72741654`, RORA (AoU) | 1.25e-3 | 0.1433 | 114x |

*(Small-cell genotype counts from the preprint's controlled-access biobank tables are omitted here; all exact Fisher tests are recomputed live from the preprint's supplementary workbook.)*

Two code-level mechanisms produce this gap. First, `TMLE.jl` tests significance
using a Wald standard error evaluated at observed cell proportions; when a rare
variant happens to have fewer cases than expected (say 6 instead of 13.6), that
standard error shrinks sharply and produces false positives only on the protective
side. Second, all 176 rows in `UKB1_Downsampled_Results.csv` used
`WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` without cross-fitting (`resampling = nothing`),
deflating standard errors further inside small case cells. The preprint's Table S9
null simulation checked error rates only at p < 0.05 (where left- and right-tail
errors nearly cancel, giving 0.0563), missing roughly 1,500-fold to 10,000-fold
false-positive inflation at the genome-wide threshold of 5e-8.

## What holds up and limits

Because individual UK Biobank and *All of Us* covariates require controlled access,
our script evaluates the unadjusted 2x2 and 2x3 genotype tables published in
`ME_CFS_supplementary_tables.xlsx` rather than individual-level covariate-adjusted
models. Still, the large gap between TarGene's standard errors and exact Score
standard errors (2.20-fold on average across the 7 loci) is a direct property of the
estimator and does not depend on covariates. Showing that this software
configuration is miscalibrated at low allele frequencies does not rule out genuine
ME/CFS genetic risk variants under calibrated methods such as
saddlepoint-approximated Score tests (`SAIGE` or `REGENIE`).

## Questions for the authors

1. If the 7 claimed replicated loci and 15 discovery loci are re-tested in UKB1,
   UKB2, and *All of Us* with a saddlepoint-approximated or Firth-corrected Score
   test (`SAIGE` or `REGENIE`) adjusting for ancestry and covariates, do any remain
   significant after multiple-testing correction?
2. Why did the published pipeline run `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` without
   cross-fitting (`resampling = nothing`), and what does the Table S9 null check
   show when evaluated at p < 1e-5 and p < 5e-8 instead of p < 0.05?
3. How do the authors explain that 174 of 176 discovery hits had rarer minor alleles
   in cases while independent UKB2 showed near-chance directional agreement (89 of
   168, 53.0%)?

## Reproduce

Runtime is about 5 seconds (< 250 KB downloaded live). Full standard-error
comparisons, exact hypergeometric tail rates, the 200,000-SNP null simulation table,
and external DecodeME/MVP/FinnGen context are in [DETAILS.md](DETAILS.md).

```bash
python targene-2026-gwas/reproduce.py
# Optional: --n-sim 50000 (default 200000 runs in ~4-5 s)
```
