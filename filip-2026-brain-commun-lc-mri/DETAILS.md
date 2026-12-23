# Filip et al. (2026, Brain Communications Long COVID MRI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed directly by `reproduce.py` from `fcag344_supplementary_data.zip` (MD5 `51e8845bf2c211c5f0dc70151cff57e0`) in Zenodo `10.5281/zenodo.24113399` (`PMC13599023`). All MRI regression models here are age-only (the paper adjusts for age and sex). Zero individual subject records are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13599023`) discloses | Independent verification on `Zenodo 24113399` | Assessment |
|---|---|---|---|
| Cohort & archive contents | 77 Long COVID vs 32 healthy controls; 62 women / 47 men; median age +5.9 yr older in LC; subset with Newcastle score; deposit described as MRI metrics only | Decoded MATLAB MCOS `Subjects` table gives `77 LC / 32 HC` (plus the subset with non-missing `NC_Score`; sub-counts omitted), median age `46.0 vs 40.0 yr` (`+6.0 yr`, Welch `p = 0.0107`). As decoded here, `Subjects.Sex` reads `'M'` for all `109/109` people (does not match Table 1; not confirmed in authors' software), so sex could not be adjusted; cognitive scores are not part of the MRI-only deposit. | Sex column unusable as decoded; MRI-only deposit |
| Univariate MRI across 3,577 features | Supplementary Table 3 explicitly reports *"no systematic univariate patterns"* (near-0.50 Vargha-Delaney A values) | Age effects are clearly visible: `1,641/3,577 (45.9%)` at `p < 0.05` and `1,321/3,577` at 5% BH-FDR (`min p = 1.64e-15`), showing biological signal (though not guaranteeing detection of modest group effects). Age-only LC vs HC yields `91/3,577 (2.54%)` at `p < 0.05` — ordinary under shuffled labels (`17.2%` of 500 shuffles in `reproduce.py` give `<= 91`, median 149; ~18% in an independent seed) — and `0/3,577` at 5% BH-FDR (`min q = 1.000`). Differences below ~0.6 SD in a single measure could be missed, and sex could not be adjusted. | Matches Supp Table 3; modest single-measure effects open |
| Joint Hotelling T² & "indispensable MRI" | Disclosed `72.6%` of `D²` from cognition and `27.4%` from MRI (`D² = 0.848, T² = 19.17, perm p = 0.020`); cautioned inferences *"remain tentative"* and causality *"speculative"*, while Discussion called MRI *"indispensable"* | Block order confirmed by Supp Table 2 (`0.615` + first 3, 4, 5 MRI entries match printed values). Cognition alone separates groups: `D² = 0.615`, `F(3, 105) = 4.55, p = 0.0049` (or `F(3, 103) = 4.55, p = 0.0049` at `df = n - 4`). Adding 5 MRI PCs gives no detectable gain: added `D² = 0.232`, `F(5, 98) = 0.868, p = 0.505` (`F(5, 100) = 0.871, p = 0.503`), though power was low (~32%). Supp Table 2 weakens overall from `p = 0.016` to `0.148`. Joint separation itself is not challenged. | MRI contribution not demonstrated (low power); joint separation unchallenged |
| Aim 3 Newcastle severity link | Regressed in-sample `LC vs HC` LDA score against `NC_Score` across the pooled subset with Newcastle scores (`partial R² = 0.178`, domains `0.102–0.137`); Methods define LC via persistent complaints or `>= 2` items on Newcastle Q2–14 persisting `>= 2` months and controls as `< 2` items | `NC_Score >= 2` cleanly separates Long COVID from controls (`partial R² = 0.5247, p = 5.08e-17`; per-group extreme ranges omitted). Across 10,000 sims with `d_M = 0.921` and zero within-group link, pooled partial `R²` averages `0.0817` (95% CI `0.0076–0.1914`), reaching `0.178` in ~4% of sims (`0.102–0.137` in 13%–30%). Within Long COVID patients with Newcastle scores, no MRI–symptom link was detected (global 5-PC LDA `r = -0.15`, 95% CI `-0.37 to 0.10`, `R² = 0.0213`, `p = 0.23`; `|r| < 0.33` could be missed; `0/3,577` FDR). Joint within-LC link cannot be recomputed exactly (Fig 3 shows a weak positive trend whose interval reaches zero). | Pooled link partly circular; within-LC MRI null (`|r| < 0.33` open) |
| Systemic inflammation biomarkers | Disclosed in Limitations that systemic inflammation markers were not incorporated | Zero blood or peripheral inflammatory biomarkers exist in the paper or Zenodo archive. | Fair credit to disclosure |

## 2. Per-Metric Univariate MRI Breakdown (Age-Only OLS, 511 Parcels Each)

Before preprocessing, `MRI_metrics` `(109, 7, 511)` contains `1,085` missing values across `5` participants, filled by parcel-wise median imputation, `[0.5%, 99.5%]` winsorization, and z-scoring matching Methods.

| MRI metric | Parcels at age-adjusted p < 0.05 (of 511) | Share (%) | Smallest nominal p | Smallest within-metric BH q |
|---|---:|---:|---:|---:|
| `T1rho` | 4 | 0.8% | 0.0076 | 0.9940 |
| `T2rho` | 10 | 2.0% | 0.0061 | 0.9998 |
| `T1_map` | 8 | 1.6% | 0.0063 | 0.9893 |
| `T2_map` | 14 | 2.7% | 0.0057 | 0.9093 |
| `NODDI_Bingh_mean_fintra` (`NDI`) | 22 | 4.3% | 0.0017 | 0.4260 |
| `NODDI_Bingh_mean_fiso` (`ISO`) | 13 | 2.5% | 0.0078 | 0.9467 |
| `NODDI_Bingh_ODItot` (`ODI`) | 20 | 3.9% | 0.0030 | 0.9906 |
| **All 7 metrics combined (`3,577`)** | **91** | **2.54%** | **0.0017** | **1.0000** |

## 3. Multivariate MRI-Only Hotelling T² Sensitivity Grid (13 Overlapping Subsets × Nested Component Counts `m = 1–20`, `λ = 1e-4`, 2,000 Permutations)

*(Because the 13 subsets overlap and component counts `m = 1–20` are nested, these 260 rows are correlated sensitivity checks rather than independent tests; no consistent multivariate MRI-only separation was found.)*

| MRI feature subset | m = 5 perm p | Best m (of 1–20) | Best perm p | Counts with p < 0.05 (of 20 nested m) |
|---|---:|---:|---:|---:|
| All MRI (Global PCA, Age-adjusted) | 0.9650 | 1 | 0.4748 | 0 |
| All MRI (Global PCA, Unadjusted) | 0.6292 | 18 | 0.2899 | 0 |
| All MRI (Per-metric 93→top m, Age-adjusted) | 0.8031 | 12 | 0.4648 | 0 |
| All MRI (Per-metric 93→top m, Unadjusted) | 0.7191 | 3 | 0.4173 | 0 |
| Cortical-only (2,520 features, Age-adjusted) | 0.9610 | 1 | 0.3613 | 0 |
| Cortical-only (2,520 features, Unadjusted) | 0.5477 | 20 | 0.2874 | 0 |
| Subcortical/cerebellar/brainstem (763, Age-adjusted) | 0.9930 | 20 | 0.0115 | 1 |
| White-matter-only (294, Age-adjusted) | 0.9250 | 1 | 0.4708 | 0 |
| White-matter-only (294, Unadjusted) | 0.5367 | 1 | 0.1549 | 0 |
| NODDI-only (`ISO + NDI + ODI`, Age-adjusted) | 0.9180 | 20 | 0.1634 | 0 |
| `ISO`-only (511, Age-adjusted) | 0.8231 | 1 | 0.3978 | 0 |
| `NDI`-only (511, Age-adjusted) | 0.7881 | 12 | 0.0755 | 0 |
| Relaxometry-only (`T1/T2/T1rho/T2rho`, Age-adjusted) | 0.9795 | 19 | 0.4083 | 0 |

## 4. Strictly Nested 10×5 Cross-Validation on MRI-Only (`mean AUC ± SD`)

All age residualization, scaling, PCA, and hyperparameter selection were fit strictly inside each training fold. MRI-only classifiers did not perform above chance (shuffled labels give values around 0.35–0.65); age alone achieves `AUC = 0.6443`.

| Dataset | `L2_LogReg` | `Linear_SVM` | `RandomForest` | `PLS_DA` | `PCA5_LDA` |
|---|---:|---:|---:|---:|---:|
| All MRI (3,577) Age-adjusted in-fold | 0.460 ± 0.119 | 0.482 ± 0.123 | 0.490 ± 0.125 | 0.420 ± 0.123 | 0.340 ± 0.109 |
| All MRI (3,577) Unadjusted | 0.519 ± 0.116 | 0.526 ± 0.111 | 0.476 ± 0.135 | 0.469 ± 0.127 | 0.445 ± 0.120 |
| NODDI-only (1,533) Age-adjusted | 0.463 ± 0.134 | 0.491 ± 0.126 | 0.533 ± 0.126 | 0.429 ± 0.127 | 0.319 ± 0.094 |
| Cortical-only (2,520) Age-adjusted | 0.436 ± 0.120 | 0.462 ± 0.123 | 0.550 ± 0.145 | 0.406 ± 0.120 | 0.370 ± 0.092 |
| WM-only (294) Age-adjusted | 0.411 ± 0.098 | 0.379 ± 0.100 | 0.403 ± 0.125 | 0.370 ± 0.101 | 0.426 ± 0.106 |

## 5. Aim 3 Empirical MRI-Only Scores vs. Newcastle Score (`NC_Score`)

*(Within Long COVID patients with Newcastle scores, 80% power covers `|r| >= 0.33`; smaller correlations could be missed.)*

| MRI-only score (age-only adjusted) | Pooled scored subset partial R² (p) | Within-Long-COVID partial r / R² (p) |
|---|---:|---:|
| In-sample MRI-only LDA (Global PC1–5) | 0.0005 (0.8317) | r = -0.15 (-0.37 to 0.10), R² = 0.0213 (0.2318) |
| In-sample MRI-only LDA (Per-metric top 5) | 0.0013 (0.7247) | R² = 0.0082 (0.4587) |
| Out-of-fold 5-fold CV MRI score (3,577 L2) | 0.0173 (0.1988) | R² = 0.0073 (0.4863) |
| Unsupervised MRI Global PC1 | 0.0006 (0.8188) | R² = 0.0140 (0.3327) |
| Univariate across all 3,577 features within LC | — | 77/3,577 (2.15%) p < 0.05; 0/3,577 BH-FDR (`min q = 0.0972`) |
