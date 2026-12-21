# Vahdani, Raj, Moreau et al. (ICanCME, 2026) — 4-miRNA ME/CFS vs POTS Diagnostic Audit (`zenodo:23896435`)

- **Deposit:** [`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435) (deposited December 2, 2026; `12` CSVs + `12` Python Random Forest scripts; `N = 137` unique participants by numeric values [`43` HC, `32` POTS, `32` ME, `30` ME+POTS]; `138` by raw ID strings due to the shifted ID rows in `POTS_vs_HC*.csv`). Associated title: *"MicroRNA Signatures Distinguish POTS with and without Myalgic Encephalomyelitis and Identify hsa-miR-181a-5p as a Potential Modulator of Cardiac Calcium Homeostasis"*.
- **Upstream Data:** Live-downloaded directly from `https://zenodo.org/api/records/23896435` (`<120 KB`). Zero raw participant numbers are printed; participant IDs are reduced strictly to anonymized site/cohort prefix patterns (`POTS-#` [Site-A / Calgary], `TEM-#` / `ME-#-T0` / `EM-#` / `#-T0` [Site-B / Montreal]).

**Bottom line:** The reported `0.94–0.99` Random Forest AUCs reflect an interlocking stack of **multi-biobank/site confounding proven *inside* identical clinical diagnoses**, **severe age/sex imbalances (`Age + Sex` alone hits `0.947` OOF AUC in `POTS vs HC`)**, **magic-seed cherry-picking (`seed = 31` at the `94.0th` percentile)**, **test-set Youden threshold and calibration leakage**, and an **Excel off-by-one ID shift in `26/32` (`81.2%`) of POTS rows in `POTS_vs_HC*.csv`**. Inside **`ME+POTS` alone (`n = 30`, identical clinical diagnosis)**, the 4 miRNAs predict Calgary (`POTS-#`) vs Montreal at **5-fold CV `AUC = 0.8523`** (`3-prefix OvR = 0.8751`). Once restricted to same-site Calgary (`POTS-#`), the title biomarker **`hsa-miR-181a-5p` collapses and reverses sign (`8.94×, p = 3.71e-6 → 0.45×, AUC = 0.473, p = 0.829`)**, and adjusting pooled `ME+POTS vs POTS` (`N = 62`) for `Site + Age` collapses **all 4 miRNAs to null (`p = 0.118–0.526`; `Site` effect `-4.313 log2FC [20×], p = 4.57e-6`)**.

---

## Live-Reproduced Findings (Computed Directly From Zenodo `23896435` CSVs & Scripts)

### 1. 100% Biobank/Site Confounding Proven *Inside* Identical Clinical Diagnoses

| Clinical Group | `n` | `% Female` | Age Mean ± SD | Anonymized Site/Cohort Prefix Counts | `mir-181a-5p` Median |
|---|---:|---:|---:|---|---:|
| **HC** | `43` | **`51.2%`** | `47.8 ± 10.2` | `100%` Montreal (`TEM-#`: `43`) | `0.714` |
| **POTS** | `32` | **`96.9%`** | **`29.6 ± 8.3`** | `100%` Calgary (`POTS-#`: `32`) | `0.268` |
| **ME** | `32` | `81.2%` | **`49.9 ± 10.9`** | `100%` Montreal (`ME-#-T0`: `26`, `EM-#`: `6`) | `0.797` |
| **ME+POTS** | `30` | `93.3%` | `39.3 ± 12.9` | Mixed: Montreal (`#-T0`: `12`, `EM-#`: `10`) + Calgary (`POTS-#`: `8`) | `2.396` |

- **Zero site overlap in `POTS vs HC` and `ME vs POTS`:** `100%` of `POTS` (`32/32`) originate from Calgary (`POTS-#`) while `100%` of `HC` (`43/43`) and `100%` of `ME` (`32/32`) originate from Montreal, making site confounding mathematically unidentifiable in those two contrasts.
- **Direct within-diagnosis site prediction (same disease, different biobank prefix) vs. within-site disease prediction:**
  - **Within `ME+POTS` alone (`n = 30`):** 5-fold CV Random Forest predicts Calgary (`POTS-#`, `n = 8`) vs Montreal (`n = 22`) at **`AUC = 0.8523`** (LogReg `0.8182`; `0.86–0.90` across within-diagnosis site classifiers), and predicts all 3 prefixes (`#-T0` vs `EM-#` vs `POTS-#`) at **macro-OvR `AUC = 0.8751`**. Inside `ME+POTS` alone, **`mir-181a-5p` varies `117×` across prefixes**: Calgary `POTS-#` median `0.122`, Montreal `#-T0` `2.289` (`19×`), Montreal `EM-#` `14.194` (`117×`; Calgary vs Montreal MWU `p = 1.19e-4`, Kruskal-Wallis `p = 1.52e-4`).
  - **Within `ME` alone (`n = 32`):** 5-fold CV Random Forest predicts `EM-#` (`n = 6`) vs `ME-#-T0` (`n = 26`) at **`AUC = 0.8462`**.
  - **Within one site (Montreal `ME` vs `HC`):** The 4 miRNAs separate ME from controls at `AUC = 0.63–0.79` (compared to `Age + Sex = 0.68`), far below the `0.86–0.90` site separation seen inside a single diagnosis.

### 2. Collapse & Sign Reversal of `hsa-miR-181a-5p` (and All 4 miRNAs) Upon `Site + Age` Adjustment (`ME+POTS vs POTS`, `N = 62`)

| miRNA (`ME+POTS vs POTS`, `N = 62`) | Pooled Unadjusted Ratio / AUC (`MWU p`) | **`Site + Age` OLS `log2FC` (`p`)** | **`Site` Term `log2FC` (`p`)** | **Same-Site Calgary Only (`8` vs `32`) Ratio / AUC (`MWU p` / `Age-adj p`)** |
|---|---:|---:|---:|---:|
| **`mir-181a-5p` *(title biomarker)*** | `8.94×` / `0.843` (`3.71e-6`) | **`+0.565` (`p = 0.526`, NULL)** | **`-4.313` (`20×`, `p = 4.57e-6`)** | **`0.45×` *(flips sign!)* / `0.473` (`p = 0.829` / `0.536`)** |
| `mir-452-3p` | `0.37×` / `0.233` (`3.20e-4`) | `-1.111` (`p = 0.118`, NULL) | `+0.192` (`p = 0.778`) | `0.31×` / `0.160` (`p = 0.002` / `0.023`) |
| `mir-5010-3p` | `4.75×` / `0.768` (`3.03e-4`) | `+1.707` (`p = 0.151`, NULL) | `-1.533` (`p = 0.181`) | `2.41×` / `0.641` (`p = 0.235` / `0.187`) |
| `mir-3940-3p` | `0.34×` / `0.206` (`7.33e-5`) | `-1.100` (`p = 0.389`, NULL) | `+0.011` (`p = 0.993`) | `0.54×` / `0.242` (`p = 0.025` / `0.610`) |

- **Fair nuance — within-Montreal subsets & HC sex effect:**
  - Inside **Montreal `EM-#` only** (`10` ME+POTS vs `6` ME), a 20-year age gap (`p = 0.0065`) drives the separation; all 4 miRNAs drop to null after age adjustment (`OLS p = 0.073–0.791`).
  - Inside **Montreal `-T0`** (`12` `#-T0` ME+POTS vs `26` `ME-#-T0` ME), age is comparable (`p = 0.144`) and **`mir-181a-5p` (`+1.389 log2FC, OLS p = 0.0023`)** and **`mir-5010-3p` (`+1.793 log2FC, OLS p = 1.38e-4`)** retain age-adjusted signal — though even here the two groups carry distinct ID naming conventions (`#-T0` vs `ME-#-T0`), leaving sub-study/plate batch confounding unresolved without run metadata.
  - Inside **`HC` alone (`n = 43`)**, `mir-181a-5p` is **`2.68×` higher in males than females** (`1.545` vs `0.576`, MWU `p = 0.0073`), directly compounding the `48.8%` vs `3.1%` male sex gap in `POTS vs HC`.

### 3. `Age + Sex` Alone Hits `0.947` OOF AUC, Magic `seed = 31` (`94.0th` Pct), Test-Set Youden Leakage & Excel ID Shift
Live parsing of all 4 primary Zenodo `.py` scripts confirms **four different `train_test_split` seeds (`31, 16, 42, 3`)**, **test-set Youden threshold selection (`roc_curve(y_test, y_proba)`)**, and **test-set probability recalibration (`np.mean(y_test)`)** in every primary script:

| Comparison (`N`) | Author Seed & AUC (`100`-Seed Pct Rank) | `100`-Seed Mean / Med `[P05–P95]` | Author Test-Youden Acc vs Honest Train-OOB Mean | **`100×5` Nested LogReg OOF AUC: `Age+Sex`** | **`100×5` LogReg OOF AUC: `4-miRNA` (`Δ`, boot `p`)** |
|---|---:|---:|---:|---:|---:|
| **`ME_POTS_vs_ME`** (`62`) | **`seed=31`: `0.967` (`94.0th`)** | `0.850 / 0.869` `[0.667–0.978]` | **`89.5%` vs `74.2%` (`+15.3 pp`)** | `0.685` | **`0.678` (`Δ = -0.007, p = 0.937`)** |
| **`ME_POTS_vs_POTS`** (`62`) | `seed=16`: `0.944` (`75.0th`) | `0.902 / 0.911` `[0.789–0.989]` | `89.5%` vs `82.5%` (`+6.9 pp`) | `0.684` | `0.898` (`Δ = +0.214, p = 0.012`) *(site-confounded)* |
| **`ME_vs_POTS`** (`64`) | `seed=42`: `0.990` (`42.0th`) | `0.989 / 1.000` `[0.960–1.000]` | `95.0%` vs `92.3%` (`80.0%` on `s=42`) | **`0.932`** | `0.996` (`Δ = +0.064, p = 0.002`) *(100% site-confounded)* |
| **`POTS_vs_HC`** (`75`) | `seed=3`: `0.985` (`85.0th`) | `0.957 / 0.969` `[0.885–1.000]` | **`95.7%` vs `86.2%` (`+9.4 pp`)** | **`0.947`** | **`0.957` (`Δ = +0.010, p = 0.733`, NULL)** |

- **Excel off-by-one ID shift in `POTS_vs_HC*.csv`:** All `32/32` numeric `(age, sex, 4-miRNA)` POTS rows match `ME_POTS_vs_POTS` and `ME_vs_POTS` identically (so within-file ML metrics are unaffected), **yet `26/32` (`81.2%`) of `Patients` IDs in `POTS_vs_HC*.csv` are shifted downward by 1 row** (`25` exact `+1`-row shifts; naive ID merge creates apparent age errors up to `29` years and `mir-3940-3p` discrepancies up to `55.93`).

---

## Scope Note

This audit evaluates the public CSVs and Python scripts deposited in `Zenodo 23896435`. Because sample-processing plate/date metadata and multi-site prospective replication samples are absent, it cannot exclude a smaller biological miRNA signal inside Montreal's `-T0` subset; it proves that the pooled `0.94–0.99` diagnostic performance and the headline `hsa-miR-181a-5p` separation between `ME+POTS` and `POTS` do not survive same-site or `Site + Age` control.

## Run

```bash
python icancme-2026-mirna/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --full-grid-sweep   # re-runs full GridSearchCV inside all 100 seeds
```
