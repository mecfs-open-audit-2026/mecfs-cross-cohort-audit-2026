# Tate / Peppercorn / Sharma (2025) RRBS Audit — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live in ~12.7 s cold by [`reproduce.py`](reproduce.py) from three
NCBI GEO FTP tables: `GSE297189_LC_ME_PBMC_processed.txt.gz` (22.3 MB),
`GSE304805_ME_PEM_PBMC_processed.txt.gz` (35.1 MB), and
`GSE304805_Controls_PEM_PBMC_processed.txt.gz` (21.9 MB). Research use only;
not medical advice.

## 1. Exact Multiple-Testing and Repeated-Measures Audit

| Dataset & Test | Complete Fragments | p < 0.05 (%) | Median p (Null 0.500) | BH-FDR q < 0.05 (min q) | Notes |
|---|---:|---:|---:|---:|---|
| `GSE297189` (5 HC / 5 LC / 5 ME) DMAP 1-way ANOVA | 73,239 | 3,363 (4.59%) | 0.4998 | 0 (0.3179) | Exact r = 0.99999 vs recomputed ANOVA; pairwise t-tests ME 0 (min q = 0.8434), LC 0 (0.3927) |
| `GSE304805_ME` (5 ME x 0/24/48h) Paper unpaired F(2, 12) | 188,343 | 5,272 (2.80%) | 0.5829 | 0 (0.6724) | Ignores 36.9% median subject-identity variance |
| `GSE304805_ME` Paired RM-ANOVA F(2, 8) | 188,343 | 8,034 (4.27%) | 0.5046 | 0 (0.9952) | Restores null median p; still zero FDR |
| `GSE304805_ME` Paired t-tests (24v0 / 48v0 / 48v24) | 188,343 | — | — | 0 / 0 / 0 | min q = 0.0536 / 0.6911 / 0.8681 |
| `GSE304805_HC` (2 HC x 0/24/48h) Paired RM-ANOVA F(2, 2) | 367,711 | — | — | 0 (0.5818) | Finite F only (excludes 15 exact n = 2 zero-error ties; DMAP's 45 q < 0.05 rows include 8 exact Pr == 0) |

- **Incomplete-row artifacts in full `GSE297189` (342,055 rows):** Adjusting
  the entire table yields 388 rows at BH q < 0.05 (382 incomplete); 323 of 382
  have <= 1 sample in at least one group, and 300 have exact `Pr == 0` zero
  within-group variance degeneracies. Requiring >= 3 observations per group and
  >= 12 total leaves 1 of 178,221 passing BH-FDR (7 of 212,672 without the
  >= 12 total filter).
- **Within-person time-label shuffle (`GSE304805_ME`):** Paired RM-ANOVA yields
  4.27% of complete fragments at p < 0.05, compared with 4.47% (range
  3.83%–5.46% across 25 within-person time-label permutations) — no excess over
  chance.
- **Same-lab overlap:** 2 of 5 ME/CFS subjects appear in both `GSE297189` and
  `GSE304805` (counted internally without printing any sample identifiers).

## 2. In-Sample p < 0.05 Filtered PCA vs Unbiased PCA and White Noise

| PCA Input | PC1 + PC2 Var (%) | Group / Time Silhouette | Group / Time pseudo-F | Subject Silhouette (F) |
|---|---:|---:|---:|---:|
| `GSE297189` Unbiased full methylome (73,239 frags) | 27.3% | -0.0294 | 1.00 | — |
| `GSE297189` Filtered p < 0.05 (3,363 frags) | 51.6% | +0.7278 | 62.01 | — |
| `GSE304805_ME` Unbiased full methylome (188,343 frags) | 37.1% | -0.2026 | 0.04 | +0.3799 (39.34) |
| `GSE304805_ME` Filtered p < 0.05 (5,272 frags) | 49.7% (paper 49.2%) | +0.7778 | 84.23 (2,170x increase) | -0.3378 |
| 50x Pure Gaussian white noise (5/5/5 x 20k, p < 0.05) | 48.1% ± 0.3% | +0.9509 | 1,838.9 (min 777.6) | — |

## 3. External Lookup Context

Cross-cohort lookup of `GSE297189` ME-DMF intervals (±500 bp, 466 EPIC CpGs)
and 18 headline promoter/exon genes (746 EPIC CpGs) in independent `GSE327255`
EPIC arrays (N = 75, 14 slides) yields 0 of 1,212 slide-adjusted BH-FDR CpGs
and near-chance sign concordance (52.1% and 48.9%). This external lookup is not
auto-downloaded by `reproduce.py` so runtime stays under 15 s.
