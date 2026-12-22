# Tate / Peppercorn / Sharma (2025) — RRBS DNA Methylation Audit (`GSE297189` & `GSE304805`)

Papers: Peppercorn et al., *IJMS* (Jul 2025,
[`PMC12294161`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12294161/),
[`GSE297189`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297189):
5 HC, 5 Long COVID, 5 ME/CFS); Sharma et al., *IJMS* (Sep 2025,
[`PMC12429597`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12429597/),
[`GSE304805`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304805):
5 ME/CFS, 2 HC at 0 h, 24 h, and 48 h post-exercise). Research use only; not
medical advice.

## Summary

Two 2025 studies from the Tate laboratory measured DNA chemical marks
(methylation) in blood cells across small cohorts: 5 people per group comparing
Long COVID, ME/CFS, and controls, and 5 ME/CFS patients plus 2 controls sampled
before and after exercise. Re-analyzing all three public GEO tables reproduces
the authors' p-values (r = 0.99999) and shows three statistical limits: zero
complete DNA fragments survive multiple-testing control in either study; the
exercise analysis treated 15 repeated draws from 5 patients as unrelated
individuals; and the tight group and timepoint clusters in the grouping plots
(PCA) come from pre-selecting fragments with raw p < 0.05 on the same samples. Because 5
people per group only has power for very large shifts, these findings show
absence of detectable signal in small pilots rather than evidence of no
methylation difference.

## Main findings

Across complete-case fragments, 0 of 73,239 in `GSE297189` (min q = 0.3179) and
0 of 188,343 in `GSE304805` ME/CFS (min q = 0.6724) pass a 5% false-discovery
rate. The share of fragments with raw p < 0.05 is slightly below the 5.0% null
expectation (4.59% and 2.80%). Adjusting all 342,055 rows of `GSE297189` yields
388 nominal hits, but 300 are zero-spread degeneracies (`Pr == 0`) in sparse
incomplete rows; requiring at least 3 samples per group and 12 total leaves
just 1 of 178,221 fragments.

In the exercise cohort (`GSE304805`), `DMAP` ran an unpaired one-way ANOVA
F(2, 12) across 15 repeated samples from 5 ME/CFS patients, ignoring 36.9%
median subject-identity variance. Switching to a paired repeated-measures ANOVA
F(2, 8) restores the null median p-value (0.5829 to 0.5046), leaves 0 of
188,343 false-discovery hits (min q = 0.9952; 0 across all three paired
t-tests), and gives 4.27% raw p < 0.05 — matching 4.47% (range 3.83%–5.46%)
when timepoints are shuffled inside each person.

The clear group and timepoint clusters in the papers' PCA plots result from
pre-filtering to fragments with raw p < 0.05 on the same samples. Full-methylome
PCA shows no group or time separation (`GSE297189` F = 1.00; `GSE304805` time
F = 0.04 vs subject identity F = 39.34). Pre-filtering to raw p < 0.05
reproduces the published `GSE304805` variance (49.7% vs 49.2%) and jumps time
F 2,170-fold (0.04 to 84.23), yet applying the same pre-filter to pure Gaussian
white noise creates even stronger fake clusters (50 runs: silhouette +0.9509,
mean F = 1,838.9).

| Audit Check (`GSE297189` & `GSE304805`) | Complete Frags | Raw p < 0.05 | BH-FDR q < 0.05 (min q) | Unbiased vs Filtered PCA (F) |
|---|---:|---:|---:|---|
| `GSE297189` (5 HC / 5 LC / 5 ME) | 73,239 | 4.59% | 0 (0.3179) | Group F: 1.00 vs 62.01 |
| `GSE304805` ME — unpaired F(2, 12) | 188,343 | 2.80% | 0 (0.6724) | Time F: 0.04 vs 84.23 (Subj 39.34) |
| `GSE304805` ME — paired RM F(2, 8) | 188,343 | 4.27% | 0 (0.9952) | Shuffle null: 4.47% raw p < 0.05 |
| `GSE304805` HC — paired RM F(2, 2) | 367,711 | — | 0 (0.5818) | Excludes 15 zero-error ties |
| Pure Gaussian white noise (50 runs) | 20,000 | ~5% | 0 | Filtered PCA: Sil +0.951, F = 1,838.9 |

## What holds up and limits

The authors deposited full processed tables enabling exact reproduction of
`DMAP` p-values (r = 0.99999). At 5 people per group (with 2 of 5 ME/CFS
subjects appearing in both studies, counted internally with zero IDs printed),
zero false-discovery hits is expected for all but very large shifts, so these
results do not exclude subtle effects in larger cohorts. Externally, checking
`GSE297189` intervals and 18 headline genes in `GSE327255` (1,212 CpGs) also
yields 0 slide-adjusted hits.

## Questions for the authors

1. Do any fragments in `GSE297189` or `GSE304805` pass Benjamini-Hochberg
   false-discovery control after handling sparse rows and paired subjects?
2. Could full-methylome PCA plots without raw p < 0.05 pre-filtering be shown
   alongside the current figures?
3. Should cross-study comparisons note that 2 of 5 ME/CFS subjects appear in
   both `GSE297189` and `GSE304805`?

## Reproduce

Downloads all three GEO FTP tables live in ~12.7 s cold with zero sample IDs
printed. Incomplete-row counts, paired t-tests, and simulations are in
[DETAILS.md](DETAILS.md).

```bash
python tate-2025-rrbs-methylation/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 50
```
