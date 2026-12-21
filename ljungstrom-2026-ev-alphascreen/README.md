# Ljungström / Oltra et al. (Nov 2026) — EV AlphaScreen Diagnostic Preprint Audit

- **Publication:** Ljungström, Oltra et al., *bioRxiv* (posted Nov 10, 2026), DOI [`10.64898/2026.11.10.765688v1`](https://doi.org/10.64898/2026.11.10.765688v1)
- **Public Upstream Data (Live-Downloaded by `reproduce.py`):** Full bioRxiv supplementary workbook `media-1.xlsx` (`462 KB`, containing `S1_RawData_Demographics`, `S3` NTA, `S12` raw/post-outlier AlphaScreen wells, `S12_CombinedAUC`/`Pred`, and `S13_All correlations`).

**Bottom line:** The primary ME/CFS vs HC claims and the `AUC = 0.914` headline break down directly inside the authors' own public `media-1.xlsx` workbook (runs in `<4 s`):
1. **Double technical-replicate pseudoreplication + asymmetric `12.5%` outlier deletion:** NTA treated `5` video captures/sample as `n = 40–50/group` (`LC-19` had only `40/5 = 8` samples), and AlphaScreen treated `2` duplicate wells/patient (`ICC_log10 = 0.047–0.341`) as **`n = 20 subjects/group`**, while deleting `75 / 600 (12.5%)` wells (`4/20 = 20%` of HC wells vs `0/20 = 0%` of LC-19 in `CD41/61`).
2. **Four-step sensitivity across all `60` pairwise tests (`18 → 8 → 7 → 1` of 60):** Fixing duplicate-well pseudoreplication alone (retaining outlier deletion) drops hits from `18/60` to `7/60` (`0/6` ME/CFS vs HC, while `2/6` LC-19 vs HC markers remain `< 0.05` at the person level post-outlier). Skipping asymmetric outlier deletion while still pseudoreplicated drops to `8/60` (`0/6` ME/CFS vs HC, `0/6` LC-19 vs HC, `CD41/61 p = 0.0565`). Fixing **both** (true patient level `n = 10/group`, pre-outlier) leaves **`1 / 60` unadjusted `p < 0.05`** (below the `3.0` chance expectation) and **`0 / 60` BH-FDR (`min q = 0.980`)**, with `0/6` `ME/CFS vs HC` and `0/6` `LC-19 vs HC` (`p = 0.241–0.791`).
3. **Shared `1 / NTA_conc` denominator artifact:** `LC-19` mean NTA concentration (`2.86 × 10⁷`) is **`7.04×` lower than HC** (`4.91×–25.22×` lower than ME/CFS/COD/FM). Dividing all 6 AlphaScreen markers by `NTA_conc` creates massive patient-level collinearity (**median off-diagonal Spearman `rho = 0.763`**, range `0.571–0.956`, `CX3CR1 ↔ ACE1 rho = 0.956`). Cancelling `NTA_conc` algebraically via **`Marker / CD63`** yields **`0 / 50` BH-FDR (`min q = 0.234`)** and `LC-19 vs HC p = 0.308–0.850`.
4. **Irreconcilable `AUC = 0.914` vs own `Table S12 = 0.7253 / 0.6957`, patient-level CV collapse (`0.432`), & zero-biology `Age alone` (`AUC = 0.7554`) beating their 6-marker panel!**

---

## Live-Reproduced Findings (`python ljungstrom-2026-ev-alphascreen/reproduce.py`)

### 1. Collapse Across All `60` Pairwise AlphaScreen Tests (`5` Groups × `6` Markers)

| Statistical Regime (`60` pairwise MWU tests; `50` for `CD63`-ratio) | Total Hits (`<0.05`) | `ME/CFS vs HC` | `LC-19 vs HC` | `CD41/61` `ME/CFS vs HC` |
|---|---:|---:|---:|---:|
| **Published** (Pseudorep `n ≤ 20` + Post-Outlier, unadj `p < 0.05`) | **`18 / 60`** | `1 / 6` | `5 / 6` | `p = 0.0081` |
| **No Outlier Deletion** (Pseudorep `n = 20`, Pre-Outlier `p < 0.05`) | `8 / 60` | **`0 / 6`** | **`0 / 6`** | `p = 0.0565` (NS) |
| **TRUE Patient-Level (`n = 10/grp`) Post-Outlier** (unadj `p < 0.05`) | `7 / 60` | **`0 / 6`** | `2 / 6` | `p = 0.0725` (NS) |
| **TRUE Patient-Level (`n = 10/grp`) Pre-Outlier** (unadj `p < 0.05`) | **`1 / 60`** (`<3.0` chance) | **`0 / 6`** | **`0 / 6`** (`p = 0.241–0.791`) | `p = 0.0539` (NS) |
| **TRUE Patient-Level (`n = 10/grp`) Pre-Outlier + BH-FDR (`q < 0.05`)** | **`0 / 60`** (`min q = 0.980`) | **`0 / 6`** | **`0 / 6`** | `q = 0.980` |
| **TRUE Patient-Level `Marker / CD63` (`NTA` cancelled, BH-FDR)** | **`0 / 50`** (`min q = 0.234`) | **`0 / 5`** | **`0 / 5`** (`p = 0.308–0.850`) | `q = 0.234` |

- Duplicate-well `ICC_log10` across `n = 49–50` patients is noisy (`CD74 = 0.047`, `CD13 = 0.153`, `CX3CR1 = 0.208`, `ACE1 = 0.210`, `CD41/61 = 0.334`, `CD63 = 0.341`), confirming duplicate wells are neither independent subjects nor highly reproducible measurements.

### 2. Irreconcilable `AUC = 0.914` vs `Table S12`, Patient-Level CV, & Zero-Biology `Age` Baseline

| Classifier / Baseline (`LC-19` vs All Other) | In-Sample / Sheet AUC | `20×5`-Fold Patient CV | Patient LOOCV |
|---|---:|---:|---:|
| Preprint Abstract / Fig 4B Claim (*"See Supplementary Table S12"*) | **`0.914`** *(contradicts S12 by `+0.189`)* | — | — |
| Own `S12_CombinedAUC_PostOutlier` (`n = 73` wells, verified from `S12_CombinedPred`) | **`0.7253`** (`0.550–0.901`) | — | — |
| Own `S12_CombinedAUC_PreOutlier` (`n = 97` wells, verified from `S12_CombinedPred`) | **`0.6957`** (`0.544–0.847`) | — | — |
| Patient-Level (`n = 50`) Linear 6-marker logistic (exact `S12` scale) | `0.7325` | **`0.4316 ± 0.0838`** | **`0.0825`** |
| Patient-Level (`n = 50`) `log1p` 6-marker logistic | `0.7600` | `0.6372 ± 0.0595` | `0.5950` |
| Patient-Level (`n = 50`) `log2` 5-marker `CD63`-ratio (NTA cancelled) | `0.7500` | `0.6115 ± 0.0656` | `0.5700` |
| **Zero-Biology `Age alone` (`LC-19` youngest, `n = 47`)** | **`0.7554`** (`MWU p = 0.0144`) | **`0.7554`** | **`0.7554`** |

- Additionally, `LC-19` BMI is `100%` missing (`10/10`), ME/CFS BMI is `+5.17 kg/m²` higher than HC (`29.47 vs 24.30`, Welch `p = 0.0156`), and `S13` clinical correlations show `69 / 1,296 (5.32%)` nominal `p < 0.05` vs `5.0%` chance and **`0 / 1,296` global BH-FDR (`min q = 0.362`)**.

---

## Run

```bash
python ljungstrom-2026-ev-alphascreen/reproduce.py
```
