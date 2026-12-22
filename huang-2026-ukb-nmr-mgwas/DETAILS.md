# Huang et al. (2026, UK Biobank NMR Metabolite GWAS) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` from `mmc2.xlsx` (Data S1–S8), `mmc1.pdf` (Table S2), and the authors' full Mendeley summary statistics ([`doi:10.17632/ch3mb4x8jk.1`](https://doi.org/10.17632/ch3mb4x8jk.1): `MECFS_complete_sumstats.txt` and `HC_complete_sumstats.txt`), streamed and SHA-256 verified on the fly.

## 1. Heterogeneity Survival Across Formulations (`P < 1.23e-5`, All 4,050 Computable Rows)

| Heterogeneity formulation | Of 65 published hits | Of all 4,050 rows | Note |
|---|---:|---:|---|
| Ordinary regression (authors' own `_betaMA` and SEs) | 0 / 65 | 0 / 4,050 | Min P = 9.78e-5 (`HSD11B1`); 80% MDE = 0.27 SD (median SE_diff = 0.0516) |
| Sample-size Z formula on ordinary p-values (`_pvalMA`) | 2 / 65 | 2 / 4,050 | Both are `p = 0` underflow rows |
| Inverse-variance on CMS estimates (unadjusted `cfs_beta`) | 30 / 65 (22 HC-only, 8 ME-only) | 499 / 4,050 | Switching METAL weighting alone gives more hits, not fewer |
| Inverse-variance on CMS estimates (WC-adjusted `cfs_beta_adj`) | 17 / 65 (15 HC-only, 2 ME-only) | 534 / 4,050 | Canonical lipid loci with asymmetric proxy counts |
| Published `METAL` sample-size Z on CMS (`p=0 -> 1e-300`, `adj` sign) | 65 / 65 | 65 / 4,050 | Exact 4,050 / 4,050 reproduction (r = 1.000000, max abs err = 0.0005) |

## 2. Exact METAL Reproduction and Two Routes of Unequal CMS Conditioning

All 4,050 computable rows in `Data S6` match METAL's sample-size Z-score formula to three decimals (r = 1.000000, median ratio 1.0000, max `|Q_repro - HetChiSq| = 0.0005`) using per-variant sample sizes (`Data S7`), `p = 0` entered as `1e-300`, and only the sign of Winner's-Curse-adjusted patient effects (`cfs_beta_adj`, which flips sign relative to raw `cfs_beta` on 95 rows while ignoring magnitudes). Inverse-variance formulas correlate with `Data S6` only at r = 0.26–0.55.

Across the 61 non-underflow hits, all covariates together absorbed a median 89.0% of variance in ME/CFS versus 20.4% in controls (ordinary covariates alone: 13.4% vs 14.2%), meaning metabolite proxies alone absorbed 87.1% vs 0.6%:

- **Route 1 — 38 "ME/CFS only" pairs (p-value shrinkage):** Conditioning on a median 8.0 vs 0.0 metabolite proxies kept the patient-on-control effect slope nearly unchanged (+1.34 ordinary to +1.36 CMS) while shrinking patient p-values in 38 of 38 pairs.
- **Route 2 — 26 "HC only" pairs (patient effect removal):** Conditioning on far more correlated proxies in patients (median 15.0 vs 2.5 in controls) absorbed most of the patient genetic effect itself, dropping the patient-on-control slope from +0.73 (ordinary) to -0.07 (CMS) and shrinking patient p-values in only 8 of 26 pairs. At `LDLR` (`rs6511720–LDL_P`, 23 proxies in patients vs 0 in controls), the patient effect falls from +0.156 (ordinary) to -0.013 (CMS) while the control effect stays +0.222. Across all 275 HC-only rows with patient `Yrsq >= 0.80` and HC `Yrsq < 0.30`, the patient-on-control slope similarly drops from +0.99 (ordinary) to +0.04 (CMS).
- **Important exception:** `SCGN` (94% vs 99% absorbed variance, 11 vs 10 proxies), `ADAP1` (95% vs 91%), and `CD40` (85% vs 71%) absorb high variance in both groups, so asymmetric conditioning does not explain those three loci. Under CMS standard errors, `HSD11B1`, `SCGN`, `LINC01701`, `ADAP1`, `NR1H3`, and `CD40` all pass P < 1.23e-5 using unadjusted CMS effects (P = 5.59e-10 to 9.56e-6) and fall below threshold after Winner's-Curse shrinkage (P = 2.58e-5 to 0.0107); the ordinary-regression test (0 of 65, 0 of 4,050) settles them directly.

## 3. Highlighted Loci Detail (Mendeley Ordinary vs. CMS Estimates)

| Gene (`gene_ass`) | SNP | Biomarker | Ordinary beta (ME vs HC) | Ordinary P | CMS unadj P | CMS WC-adj P | Absorbed var (ME vs HC, proxies) |
|---|---|---|---:|---:|---:|---:|---:|
| `CPS1` | `rs1047891` | `Gly` | -0.668 vs -0.572 | 0.0337 | 0.289 | 0.939 | 39% vs 0% (24 vs 8) |
| `HSD11B1` (`CAMK1G`) | `rs2179311` | `XL_VLDL_PL` | +0.324 vs +0.006 | 9.78e-5 | 8.13e-9 | 0.00552 | 89% vs 23% (11 vs 0) |
| `SCGN` (`CARMIL1`) | `rs13203202` | `Total_FA` | -0.095 vs -0.013 | 0.0931 | 5.59e-10 | 2.58e-5 | 94% vs 99% (11 vs 10) |
| `LINC01701` | `rs12402423` | `LDL_FC` | +0.191 vs +0.008 | 0.0680 | 9.56e-6 | 0.0107 | 96% vs 4% (17 vs 0) |
| `ADAP1` | `rs10951261` | `ApoB` | -0.074 vs +0.025 | 0.0435 | 2.88e-7 | 0.00208 | 95% vs 91% (13 vs 4) |
| `NR1H3` | `rs4752983` | `L_HDL_P` | +0.023 vs -0.040 | 0.221 | 6.65e-9 | 0.000232 | 94% vs 66% (6 vs 6) |
| `CD40` | `rs10432735` | `L_LDL_CE` | +0.053 vs -0.032 | 0.204 | 2.58e-7 | 0.00144 | 85% vs 71% (6 vs 3) |

## 4. Four Control `p = 0` Underflow Rows Among the 65 Hits

31 rows in `Data S6` have `c2_pval = 0` in the 36,033 controls; 4 of the 65 hits enter METAL as `1e-300`:

| Gene | SNP | Biomarker | Reported Q (P) | Uncapped-Z Q | Ordinary beta (ME vs HC, P) | CMS raw P / WC-adj P |
|---|---|---|---:|---:|---:|---:|
| `CPS1` | `rs1047891` | `Gly` | 69.95 (6.07e-17) | 5.2–9.6 | -0.668 vs -0.572 (0.034) | 0.289 / 0.939 |
| `TMEM258` | `rs102275` | `Unsaturation` | 33.70 (6.44e-9) | 15.7–20.2 | +0.325 vs +0.356 (0.497) | 0.905 / 0.758 |
| `TMEM258` | `rs102275` | `Omega_3_pct` | 22.79 (1.81e-6) | 3.0–5.5 | +0.463 vs +0.412 (0.252) | 0.566 / 0.871 |
| `TMEM258` | `rs102274` | `Omega_3` | 19.62 (9.44e-6) | 6.7–9.7 | +0.432 vs +0.357 (0.102) | 0.111 / 0.240 |

For `rs102275–Unsaturation`, removing the `1e-300` cap still leaves Q = 15.7–20.2 on the Z scale, whereas direct effect-size comparison is null across every model (P = 0.497 ordinary, 0.905 unadjusted CMS, 0.758 WC-adjusted CMS).

## 5. Reproducing Shared mQTLs, Raw NMR Shifts, and DeGAs/GREAT Windows

- **Shared population mQTLs (`Data S3`):** 104 of 112 ME/CFS mQTLs replicate in UKB HCs at P < 5e-8 (107 of 112 at P < 1e-3). 91 of 112 need CMS in ME/CFS to reach 1.61e-9, and 83 of those 91 are genome-wide significant in controls' ordinary regression, so needing CMS alone is not evidence against a hit. For `HSD11B1`, `SCGN`, and `LINC01701`, ordinary p-values are printed transparently in `Data S3` (6.50e-5, 0.0488, 0.0532), none is associated in 36,033 controls (HC ordinary P = 0.064–0.613; HC CMS P = 0.564–0.613), and none passes ordinary heterogeneity.
- **Unadjusted NMR distributions (`Data S2`):** 87 of 135 metabolites differ at BH p.adj < 0.05 in raw Wilcoxon tests (e.g., `GlycA` d = +0.335 [+0.268, +0.402], `VLDL_TG` +0.122 [+0.055, +0.189], `HDL_CE` -0.146 [-0.213, -0.079], `Creatinine` -0.173 [-0.240, -0.106]). Table 1 shows baseline differences in sex (75.2% vs 53.2% female), medications (19.4% vs 0.8% cholesterol-lowering; 40.1% vs 0.2% blood-pressure), and listed comorbidities (6.5%–25.5% vs 0%).
- **DeGAs/GREAT (`Table S2`, `Data S8`):** 114 of 135 panel traits are lipids, lipoproteins, or fatty acids by design, carrying 99.97%–100.00% of variance across all 24 DeGAs components (non-lipid max 0.024%). Inside GREAT's stated +/- 1,000 kb window, 18 of 18 variants assigned to `SLC18A1` (20 of 24 PCs; which the paper itself notes was not significant in its own summary statistics) are shared with `LPL`, 6 of 7 `NLRC5` variants with `CETP`, 8 of 9 `AQP9` variants with `LIPC`, and 4 of 8 `FEN1` variants with `FADS1` (`TMEM258`: 0 of 7 with `FADS1`). `DDR1` is discussed in the paper as a collagen-receptor / mechanical-signaling locus.
