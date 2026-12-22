# Detailed Verification Notes — Xie et al. (2025, `PXD059686` / `IPX0010784000`)

Technical supplement to [README.md](README.md). All figures below are computed live in
~18 s via [`reproduce.py`](reproduce.py) directly from `download.iprox.org`
(`IPX0010784000`, `sub004` [N = 50 PCC serum samples x 336 proteins] and `sub007`
[N = 74 unannotated runs x 248 proteins]), ProteomeXchange (`PXD059686` dataset XML),
and UniProt REST API. Zero raw sample IDs are printed.

## 1. Multiple-Testing, Ratio Inversion, and Shuffled-Label Check (`sub004`, 336 Proteins)

- The deposited regulation columns are labeled `_(Pvalue_0.05_FC_1)_regulated`
  (unadjusted p < 0.05 with any FC > 1.0).
- **Ratio inversion verified via ProteomeXchange summary:** The authors' public
  ProteomeXchange dataset description for `PXD059686` states that between VD sufficient
  and VD insufficient groups, 11 proteins were upregulated and 4 were downregulated in
  the VD insufficient group (and 4 up, 8 down in VD deficient vs insufficient). In
  `sub004`, `medium-VD_vs_high-VD` records 4 up and 11 down, and `low-VD_vs_medium-VD`
  records 8 up and 4 down — establishing that the table's ratios are inverted relative
  to their column labels (`second / first`).
- Note two typographical variants in the public PubMed abstract and dataset summary:
  `JCHAJN` (`JCHAIN`) and `GHV4-34` (`IGHV4-34`).

| Contrast (`sub004`, M = 336) | Observed raw p < 0.05 (table up / down) | Shuffled-label P(>= obs) | BH-FDR q < 0.10 | Min raw p | Min BH q | 5th / 50th pct p |
|---|---:|---:|---:|---:|---:|---:|
| `medium-VD vs high-VD` | 15 (4 / 11) | 23.2% | 0 / 336 | 0.00326 | 0.8345 | 0.054 / 0.436 |
| `low-VD vs high-VD` | 8 (4 / 4) | 50.4% | 0 / 336 | 0.00530 | 0.9986 | 0.108 / 0.552 |
| `low-VD vs medium-VD` | 12 (8 / 4) | 30.5% | 0 / 336 | 0.00692 | 0.7848 | 0.073 / 0.420 |

- **Correlated-protein shuffled-label distribution:** Across the 336 log2-transformed
  proteins, mean pairwise `|r|` is 0.40 (effective independent features ~4). Under
  5,000 random 17/17/16 label shuffles (two-sample Student t-tests on log2 values), the
  per-contrast p < 0.05 hit count has mean 16.1, median 8, and 90% range 2–72; 80.3% of
  shuffled contrasts fall below the independent-null mean of 16.8, while 23.2% reach
  >= 15, 30.5% reach >= 12, and 50.4% reach >= 8. Because true group sizes are not
  deposited, unequal splits and Welch/raw-scale variants give similar wide null ranges.
- **Unchecked evidence:** The abstract also reports correlations with continuous vitamin
  D levels; those correlations cannot be checked because no per-sample vitamin D values
  are deposited.

## 2. Abstract-Named Proteins (7) and ProteomeXchange-Summary Proteins (2)

Approximate 95% CIs on `log2FC` are reconstructed from each protein's deposited `log2FC`
and two-sided `Pvalue` (`SE = |log2FC| / z`, assuming a normal approximation on log2
scale), because sample-to-stratum keys are not deposited in `sub004`. `C7` and `CD5L`
are not in the PubMed abstract, but are explicitly named in the authors' ProteomeXchange
dataset summary alongside the five immunoglobulins.

| Source | Gene | UniProt | Floor < 1e4 (/50) | Best vitamin D contrast | Deposited `log2FC` | Reconstructed 95% CI | Raw p | BH-FDR q |
|---|---|---|---:|---|---:|---|---:|---:|
| Abstract | `JCHAIN` | `P01591` | 6 / 50 | `medium-VD vs high-VD` | -1.814 | [-3.12, -0.50] | 0.0067 | 0.8345 |
| Abstract | `ALB` | `P02768` | 0 / 50 | `low-VD vs medium-VD` | +0.349 | [+0.07, +0.63] | 0.0142 | 0.7848 |
| Abstract | `IGHV4-34` | `P06331` | 0 / 50 | `medium-VD vs high-VD` | -1.089 | [-2.02, -0.16] | 0.0222 | 0.8345 |
| Abstract | `IGLV1-47` | `P01700` | 5 / 50 | `low-VD vs medium-VD` | +0.943 | [+0.12, +1.77] | 0.0249 | 0.7848 |
| Abstract | `IGLV2-11` | `P01706` | 0 / 50 | `medium-VD vs high-VD` | -0.888 | [-1.73, -0.04] | 0.0396 | 0.8345 |
| Abstract | `IGHV4-28` | `A0A0C4DH34` | 1 / 50 | `medium-VD vs high-VD` | -1.115 | [-2.20, -0.03] | 0.0435 | 0.8345 |
| Abstract | `IGHM` | `P01871` | 0 / 50 | `medium-VD vs high-VD` | -1.275 | [-2.53, -0.02] | 0.0471 | 0.8345 |
| PX summary | `C7` | `P10643` | 0 / 50 | `medium-VD vs high-VD` | +0.431 | [+0.04, +0.83] | 0.0326 | 0.8345 |
| PX summary | `CD5L` | `O43866` | 0 / 50 | `medium-VD vs high-VD` | -1.995 | [-3.85, -0.14] | 0.0350 | 0.8345 |

## 3. Floor Imputation (`sub004`) and Companion Prefix-Asymmetry Check (`sub007`)

- **Floor imputation in `sub004`:** 1,270 of 16,800 matrix cells (7.56%) fall below 1e4
  (median 5,597.9 vs overall matrix median 1.32e7, > 2,300-fold lower), with at most one
  distinct low floor constant per sample (consistent with sample-level minimum
  imputation), including 6 of 50 samples for `JCHAIN` and 5 of 50 for `IGLV1-47`.
- **Companion table `sub007` (N = 74, `Ren-N vs Ren-H`, 248 proteins, 207 tested):**
  Lacks clinical group metadata keys. Overall zero fraction is 15.26% in prefix A/B
  (30 runs) vs 13.32% in prefix C/D (44 runs). Some individual proteins show sharp
  prefix zero asymmetry (`FLNA`: 29 of 30 vs 5 of 44, Fisher p = 2.38e-14; `CFL1`: 25
  of 30 vs 0 of 44, Fisher p = 4.06e-15). However, neither `FLNA` nor `CFL1` is among
  the 4 proteins passing BH q < 0.10 in `sub007`, and those four adjusted hits do not
  clearly share prefix zero asymmetry: `IGLC2` (`P0DOY2`, 0/30 vs 0/44, Fisher p = 1.00),
  `APOC4` (`P55056`, 1/30 vs 0/44, p = 0.41), `CFHR3` (`Q02985`, 3/30 vs 0/44, p = 0.06),
  and `PRG4` (`Q92954`, 0/30 vs 0/44, p = 1.00).
