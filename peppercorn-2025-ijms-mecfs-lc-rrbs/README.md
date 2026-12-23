# Peppercorn, Sharma, Tate et al. (2025): ME/CFS and Long COVID PBMC DNA-Methylation Audit

Paper: Katie Peppercorn, Sayan Sharma, Christina D. Edgar, Peter A. Stockwell, Euan J. Rodger, Aniruddha Chatterjee, and Warren P. Tate, *International Journal of Molecular Sciences* (Jul 10, 2025; vol. 26, issue 14, 6631), [DOI 10.3390/ijms26146631](https://doi.org/10.3390/ijms26146631) (`PMC12294161`, PMID 40724879).  
Public data: NCBI GEO `GSE297189` (`GSE297189_LC_ME_PBMC_processed.txt.gz`, 342,055 blood immune-cell reduced-representation bisulfite sequencing fragments across 15 participants: 5 ME/CFS, 5 Long COVID, 5 healthy controls) and `PMC12294161` XML.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — across all 73,239 complete methylation fragments, nominal hits sit below chance (4.59%), zero pass multiple-testing adjustment, and both the Figure 2 clusters and shared-control overlap match random label shuffling.

## Summary

Peppercorn, Tate, and colleagues profiled blood immune-cell DNA methylation in five ME/CFS patients, five Long COVID patients, and five healthy controls, reporting 429 Long COVID fragments, 214 ME/CFS fragments, 118 shared fragments (R = 0.88), and three separated diagnostic clusters on principal-component plots. Re-analyzing the deposited GEO matrix reproduces every headline count verbatim on the 73,239 complete 5-versus-5-versus-5 fragments, yet shows that the 3,363 nominal p < 0.05 fragments (4.59%) sit below the 5.0% expected by chance (3,662) and zero pass a 5% false-discovery rate (FDR) across ANOVA or any pairwise test. Across 200 random label shuffles (both unrestricted and preserving each group's sex balance), shuffled labels reproduce the hit counts, the shared-control overlap correlation, and tighter Figure 2 clusters than the real data (shuffled median silhouette 0.775 vs observed 0.729, p = 0.677). Testing participant sex across the exact same 15 samples recovers 272 fragments passing 5% FDR (185 on `chrX`, 86 autosomal), showing the assay cleanly detects real biological signal at N = 15.

## Main findings

| Check (`GSE297189` & `PMC12294161` XML) | Paper reported | Public-file audit |
|---|---|---|
| Exact reproduction on 73,239 complete fragments | 429 LC vs HC, 214 ME/CFS vs HC, 118 common, 26 segregating, raw R = 0.88 | Exact match: 3,363 DMAP2 Pr < 0.05 (4.59% vs 5.0% chance = 3,662), 429 LC (281 hyper / 148 hypo), 214 ME/CFS (145 hyper / 69 hypo), 118 common, 26 segregating, raw r = 0.8822 (baseline r(ME, HC) = 0.7792) |
| 5% FDR on complete 73,239 fragments | Unadjusted p < 0.05 + >10% shift (omission of FDR disclosed) | 0 of 73,239 pass 5% FDR for 3-group ANOVA (min q = 0.318) or any pairwise test (Student LC vs HC 0.393, ME vs HC 0.844, ME vs LC 0.055; Welch >= 0.937) |
| Incomplete-fragment artifact (268,816 rows) | Filtered to complete fragments for main analysis | Pooling all 342,055 rows yields 388 apparent 5% FDR hits (382 incomplete + 6 complete via rank inflation): 300 of 382 have literal Pr = 0.0, F = inf, and zero within-group variance; 323 of 382 have a group with n < 2 |
| 200 label permutations (unrestricted & sex-matched) | Figure 2 three distinct clusters; shared overlap correlation | Observed ANOVA hits (3,357 vs shuffled median 3,225, p = 0.408), common DMFs (129 vs 97, p = 0.244), shared-control r(LC - HC, ME - HC) (0.850 vs 0.846, p = 0.483), and circular PCA silhouette (0.729 vs 0.775, p = 0.677; sex-matched 0.803) match chance; unsupervised PCA silhouette is -0.030 |
| Positive control (participant sex) | Not evaluated as positive control | Testing sex across the same 15 samples recovers 272 hits at 5% FDR (185 `chrX`, 1 `chrY`, 86 autosomal); `chrX` is not inflated in disease tests (OR = 0.568, p = 0.011) |

## What holds up and limits

The authors deserve credit for depositing the full 342,055-fragment GEO matrix openly, noting the small five-per-group sample size, and stating explicitly that they omitted false-discovery adjustment so as not to miss exploratory candidates. Every raw count reproduces cleanly from the deposited DMAP2 columns, and sex balance is identical across groups. At five participants per group, two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 2.02 standard deviations (SD) nominally and 10.42 SD under Bonferroni adjustment across 73,239 fragments, so these data show no detectable signal above random shuffling while leaving modest differences in larger cohorts open.

## Questions for the authors

1. Because random label shuffles yield tighter Figure 2 clusters (median silhouette 0.775 vs observed 0.729, p = 0.677) after ANOVA p < 0.05 pre-selection, do the three clusters separate without pre-filtering or under nested out-of-sample validation?
2. Since subtracting the same five controls induces a baseline 0.50 correlation and a shuffled median of 0.846 on common fragments (vs 0.850 observed, p = 0.483), does the ME/CFS–Long COVID overlap hold across independent control splits?
3. Could per-sample leukocyte composition estimates or raw bisulfite coverage tables be shared under controlled access?

## Reproduce

Runs cold in about 8 seconds (~343 MiB peak memory), downloading `PMC12294161` XML and NCBI GEO `GSE297189` live and running 200 unrestricted plus 200 sex-matched permutations. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python peppercorn-2025-ijms-mecfs-lc-rrbs/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
