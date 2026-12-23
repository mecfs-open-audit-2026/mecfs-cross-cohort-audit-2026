# Peppercorn, Sharma, Tate et al. (2025, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12294161` XML (`DOI 10.3390/ijms26146631`) and NCBI GEO `GSE297189` (`GSE297189_LC_ME_PBMC_processed.txt.gz`). No small counts or range ends are printed.

## 1. Exact Reproduction & Multiple-Testing Audit on Complete 5v5v5 Fragments (73,239)

| Test family (73,239 complete fragments) | Nominal p < 0.05 (%) | 5% BH-FDR hits | 10% BH-FDR hits | Smallest q-value |
|---|---:|---:|---:|---:|
| 3-group ANOVA (DMAP2 printed `Pr`) | 3,363 (4.59%) | 0 | 0 | 0.3179 |
| 3-group ANOVA (recomputed exact) | 3,357 (4.58%) | 0 | 0 | 0.3183 |
| Pairwise Student t-test: LC vs HC | 4,157 (5.68%) | 0 | 0 | 0.3930 |
| Pairwise Student t-test: ME/CFS vs HC | 2,663 (3.64%) | 0 | 0 | 0.8435 |
| Pairwise Student t-test: ME/CFS vs LC | 3,250 (4.44%) | 0 | 1 | 0.0552 |
| Pairwise Welch t-test: LC vs HC | 3,359 (4.59%) | 0 | 0 | 0.9372 |
| Pairwise Welch t-test: ME/CFS vs HC | 2,169 (2.96%) | 0 | 0 | 1.0000 |
| Pairwise Welch t-test: ME/CFS vs LC | 2,609 (3.56%) | 0 | 0 | 0.9986 |

Using DMAP2 printed group means (`Controls_meth`, `LongCovid_meth`, `ME_meth`) and DMAP2 `Pr < 0.05` plus a >10% mean shift reproduces every published count verbatim: 3,363 nominal ANOVA fragments (below the 3,662 expected at 5.0% by chance), 429 LC vs HC (281 hypermethylated, 148 hypomethylated), 214 ME/CFS vs HC (145 hypermethylated, 69 hypomethylated), 118 common fragments, 26 segregating (>10% between LC and ME/CFS), and raw-level correlation r(LC_meth, ME_meth) = 0.8822 (matching printed R = 0.88; baseline r(ME_meth, HC_meth) across the same 118 fragments is 0.7792 due to baseline methylation variation across genomic loci).

## 2. Incomplete-Fragment Artifact Check (268,816 Incomplete Rows of 342,055 Total)

- Running 5% Benjamini–Hochberg FDR across all 342,055 rows (including the 268,816 incomplete fragments) yields 388 apparent hits: 382 incomplete rows plus 6 complete rows pulled below 5% strictly via rank inflation from those 382 incomplete rows.
- Among the 382 incomplete apparent hits: 300 have literal Pr = 0.0, `Test` string containing `inf`, and exact zero within-group sum of squares (SSW = 0); 323 of 382 have at least one group with fewer than two observations (n < 2).

## 3. 200-Permutation Label-Shuffle Audit (Unrestricted & Sex-Matched)

| Metric (73,239 complete fragments) | Observed | Unrestricted shuffled median (5th–95th pct) | Empirical p | Sex-matched shuffled median | Empirical p |
|---|---:|---:|---:|---:|---:|
| ANOVA p < 0.05 count | 3,357 | 3,225 (2,627–4,743) | 0.408 | 3,143 | 0.368 |
| Common ME/CFS + LC DMFs (>10%, unweighted means) | 129 | 97 (63–227) | 0.244 | 88 | 0.199 |
| Shared-control r(LC - HC, ME - HC), all 73,239 | 0.5406 | 0.4852 (0.309–0.610) | 0.194 | — | — |
| Shared-control r(LC - HC, ME - HC), common DMFs | 0.8504 | 0.8456 (0.588–0.921) | 0.483 | 0.8555 | 0.522 |
| Unsupervised genome-wide PCA 2D silhouette | -0.0296 | -0.0990 (-0.160 to 0.062) | 0.199 | — | — |
| Circular pre-selected PCA 2D silhouette (ANOVA p < 0.05) | 0.7292 | 0.7751 (0.622–0.875) | 0.677 | 0.8030 | 0.766 |

Subtracting the same five healthy controls from both patient groups mechanically yields a theoretical baseline correlation of 0.500 across independent null noise (0.5406 observed across all 73,239 fragments, empirical p = 0.194).

## 4. Biological Positive Control (Participant Sex) & Author Disclosures

- **Sex positive control:** Testing participant sex across the exact same 15 samples and 73,239 complete fragments recovers 272 fragments passing 5% Benjamini–Hochberg FDR: 185 on `chrX`, 1 on `chrY`, and 86 autosomal.
- **No `chrX` inflation in disease contrast:** Sex balance is identical across all three diagnostic groups; `chrX` fragments are depleted rather than enriched in the disease ANOVA p < 0.05 set (odds ratio 0.568, Fisher p = 0.011).
- **Author disclosures credited:** Full `GSE297189` matrix deposited publicly; small sample size (5 per group) noted; exploratory omission of false-discovery rate adjustment explicitly stated.
- **Statistical power:** At 5 versus 5 participants, two-sided 80% minimum detectable effect (MDE80, alpha = 0.05) is 2.02 standard deviations (SD) nominally and 10.42 SD under Bonferroni adjustment across 73,239 fragments.
