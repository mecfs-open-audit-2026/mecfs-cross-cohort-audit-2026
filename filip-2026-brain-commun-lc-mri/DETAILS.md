# Filip et al. (2026, Brain Communications Long COVID MRI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed directly by `reproduce.py` from `fcag344_supplementary_data.zip` (MD5 `51e8845bf2c211c5f0dc70151cff57e0`) in Zenodo `10.5281/zenodo.24113399` (`PMC13599023`). Zero individual subject records are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13599023`) discloses | Independent verification on `Zenodo 24113399` | Assessment |
|---|---|---|---|
| Cohort & archive contents | 77 Long COVID vs 32 healthy controls; 62 women / 47 men (64% F in LC vs 40% F in HC); median age +5.9 yr older in LC; `N = 97` (`69 LC`, `28 HC`) with Newcastle score | Decoded MATLAB MCOS `Subjects` table confirms `77 LC / 32 HC`, `69 LC / 28 HC` with `NC_Score`, median age `46.0 vs 40.0 yr` (`+6.0 yr`, Welch `p = 0.0107`). `Subjects.Sex` records `'M'` for all `109/109` participants (contradicting Table 1's 62 women and 47 men); cognitive scores are not included in `.mat` or `.docx`. | Uniform `'M'` sex field + cognitive scores not deposited |
| Univariate MRI across 3,577 features | Reported near-0.50 Vargha-Delaney A values in Supplementary Table 3; did not report univariate FDR hits | Exact age positive control yields `1,641/3,577 (45.9%)` at `p < 0.05` and `1,321/3,577` at 5% BH-FDR (`min p = 1.64e-15`). Age-adjusted LC vs HC yields `91/3,577 (2.54%)` at `p < 0.05` and `0/3,577` at 5% BH-FDR (`min q = 1.000`). | Strong positive control; null LC MRI |
| Joint Hotelling T² & "indispensable MRI" | Disclosed `72.6%` of `D²` from cognition and `27.4%` from MRI (`D² = 0.848, T² = 19.17, perm p = 0.020`), but Discussion claimed MRI was *"indispensable for achieving full group separation"* | Closed-form Rao F-test on Table 2: cognition alone `F(3, 105) = 4.55, p = 0.0049` (or `F(3, 103) = 4.55, p = 0.0049` with `df = n - 4`); adding 5 MRI PCs yields `F(5, 98) = 0.868, p = 0.505` (`F(5, 100) = 0.871, p = 0.503`). MRI block alone `F(5, 101) = 1.009, p = 0.417`. | Does not support "indispensable MRI" claim |
| Aim 3 Newcastle severity link | Regressed in-sample `LC vs HC` LDA score against `NC_Score` across pooled `N = 97` (`partial R² = 0.178`, domains `0.102–0.137`) | `NC_Score >= 2` classifies `LC` (`2–13`) vs `HC` (`0–1`) with `100.00%` accuracy (`partial R² = 0.5247, p = 5.08e-17`). Pure group-jump circularity floor (10,000 sims, `d_M = 0.921`, zero within-group link): pooled `R²` mean `0.0817` (95% CI `0.0076–0.1914`). Within-LC MRI-only `R² = 0.0073–0.0213` (`p = 0.23–0.49`; `0/3,577` FDR). Joint within-LC cannot be checked without cognitive scores. | Circular pooled design; MRI-only null within LC |
| Systemic inflammation biomarkers | Disclosed in Limitations that systemic inflammation markers were not incorporated | Zero blood or peripheral inflammatory biomarkers exist in the paper or Zenodo archive. | Fair credit to disclosure |

## 2. Per-Metric Univariate MRI Breakdown (Age-Adjusted OLS, 511 Parcels Each)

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

## 3. Multivariate MRI-Only Hotelling T² Permutation Grid (260 Tests, `λ = 1e-4`, 2,000 Permutations)

| MRI feature subset | m = 5 perm p | Best m (of 1–20) | Best perm p | Tests with p < 0.05 (of 20) |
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
| **Total across 260 tests** | — | — | — | **1 / 260 (13.0 expected by chance)** |

## 4. Strictly Nested 10×5 Cross-Validation on MRI-Only (`mean AUC ± SD`)

All age residualization, scaling, PCA, and hyperparameter selection were fit strictly inside each training fold. Age alone achieves `AUC = 0.6443`.

| Dataset | `L2_LogReg` | `Linear_SVM` | `RandomForest` | `PLS_DA` | `PCA5_LDA` |
|---|---:|---:|---:|---:|---:|
| All MRI (3,577) Age-adjusted in-fold | 0.460 ± 0.119 | 0.482 ± 0.123 | 0.490 ± 0.125 | 0.420 ± 0.123 | 0.340 ± 0.109 |
| All MRI (3,577) Unadjusted | 0.519 ± 0.116 | 0.526 ± 0.111 | 0.476 ± 0.135 | 0.469 ± 0.127 | 0.445 ± 0.120 |
| NODDI-only (1,533) Age-adjusted | 0.463 ± 0.134 | 0.491 ± 0.126 | 0.533 ± 0.126 | 0.429 ± 0.127 | 0.319 ± 0.094 |
| Cortical-only (2,520) Age-adjusted | 0.436 ± 0.120 | 0.462 ± 0.123 | 0.550 ± 0.145 | 0.406 ± 0.120 | 0.370 ± 0.092 |
| WM-only (294) Age-adjusted | 0.411 ± 0.098 | 0.379 ± 0.100 | 0.403 ± 0.125 | 0.370 ± 0.101 | 0.426 ± 0.106 |

## 5. Aim 3 Empirical MRI-Only Scores vs. Newcastle Score (`NC_Score`)

| MRI-only score (age-adjusted) | Pooled `N = 97` partial R² (p) | Within-Long-COVID `n = 69` partial R² (p) |
|---|---:|---:|
| In-sample MRI-only LDA (Global PC1–5) | 0.0005 (0.8317) | 0.0213 (0.2318) |
| In-sample MRI-only LDA (Per-metric top 5) | 0.0013 (0.7247) | 0.0082 (0.4587) |
| Out-of-fold 5-fold CV MRI score (3,577 L2) | 0.0173 (0.1988) | 0.0073 (0.4863) |
| Unsupervised MRI Global PC1 | 0.0006 (0.8188) | 0.0140 (0.3327) |
| Univariate across all 3,577 features within LC (`n = 69`) | — | 77/3,577 (2.15%) p < 0.05; 0/3,577 BH-FDR (`min q = 0.0972`) |
