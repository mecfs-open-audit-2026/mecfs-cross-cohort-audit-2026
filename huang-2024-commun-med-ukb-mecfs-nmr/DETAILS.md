# Huang, Armstrong et al. (2024, *Communications Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below (except `*`-marked independent re-derivation figures) is recomputed live by `reproduce.py` directly from Springer Nature aggregate workbooks `MOESM7`, `MOESM9`, `MOESM10`, `MOESM12`, and `MOESM16`–`MOESM19` (`DOI 10.1038/s43856-024-00669-7`, `PMC11599898`). Controlled-access UK Biobank individual-level records were not accessed. No small counts or range ends are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC11599898`) statement or disclosure | Independent verification (`MOESM7`, `9`, `10`, `12`, `16`–`19`) | Assessment |
|---|---|---|---|
| Test precision & false-positive share | Discussion explicitly states *"the models with good recall generally had poor precision resulting in many false positives"*; Main text states *"FPR = 0.20, FNR = 0.30"*; Abstract gives *"AUC of 0.83 and recall of 0.70"*; Plain Language Summary states *"classify... correctly 83% of the time"* | Blind-test `LGBM` (`N = 16,876`, `1.375%` prevalence): `PPV = 4.69%` (`163` TP vs `3,316` FP, `20.3` FP/TP, `F1 = 0.0878`, `MCC = 0.1449`, accuracy `0.799*`); across all 13 models `93.3%–95.4%` of positive calls are wrong (`1 - PPV`), while true false-positive rates are `14%–20%*` | Disclosed in Discussion; `0.83` is the AUC, while `80%` were classified correctly |
| Baseline-only vs 9-NMR classifier | Results notes *"other forward feature selection models had slightly better performance metrics"*, explaining 9-NMR LightGBM was *"preferred over baseline characteristics only as to reduce the possibility of selecting too many subjective features"*; Supp Fig. 11 (image not recomputed here) reports biomarker-only LASSO `AUC 0.69–0.71` | Zero-NMR `AdaBoost` (`20` base: `AUC 0.860, PPV 5.56%, Spec 0.8254`) beats 9-NMR `LGBM` (`AUC 0.827, PPV 4.69%, Spec 0.8008`) on every metric; zero-NMR `XGBoost` (`6` base: `AUC 0.829, PPV 4.71%`) has slightly lower specificity (`0.7982 vs 0.8008`) and accuracy (`0.797 vs 0.799*`); `9` NMR markers carry `30.9%` of LightGBM Mean SHAP, while `5 / 9` are not significant in the separate logistic score | Two models without blood markers did about as well or better; no like-for-like test is tabulated |
| Sex-stratified metabolic claims | Notes sample-size differences might explain lack of male-only pathways, while Discussion highlights female alanine/energy/ketone shifts | Female vs Male `log(OR)` `r = 0.9173` (`slope = 1.038`), `SE_M / SE_F = 1.646` (theory `1.681`; unequal precision alone predicts `~61` women-only and `~3` men-only*), `58 / 62` F-only same sign in males; exact sex interaction **`1 / 249`** (`S_LDL_C_pct`, stronger in males); `Ala p_int = 0.866, q = 0.891`; ketones `p = 0.060–0.105` (`0.06–0.10*`) | No sex difference is shown for these markers; none is ruled out (power gap explains most, not all, of the pattern) |
| `MOESM16` (`SD13`) supplement table misprints | Main text correctly states `FPR = 0.20, FNR = 0.30`; `MOESM16` prints `Specificity(Test)` and `Precision(CV)` across 13 models | Confined to `MOESM16`: all `7` forward-selection rows print `Specificity(Test) = Recall(Test) + 0.001..0.002` (`0.704` vs true `0.8008` for `LGBM`); all `6` `LASSO` rows are exact; `RF (15)` prints `Precision(CV) = 0.3969` vs `738 / 917 = 0.8048` | Supplement-table misprint across 7 forward-selection rows (makes models look worse, not better) |
| Comorbidity, medication & `SD15` stratification | Discloses self-reported diagnosis, multimorbidity (`83%`), healthy-volunteer bias, *"Thirty-one of the initial 168 ME/CFS biomarker associations remained significant"* in subset, and Methods adjustment for two medication classes | ME/CFS `log(OR)` correlates `r = +0.940` with hypothyroidism, `+0.865` hypertension, `+0.821` depression (mostly smaller effects: median `9%–62%` of ME/CFS sizes*); lower-comorbidity subset (`n = 354`) attenuates `158 / 168` (`94.0%`, median `-34.3%`; `165 / 168` keep sign*); BP/statin use is `14%–20%` vs `0.1%–1.1%`; `SD15` groups by a score holding 9 tested NMR markers (`175` high vs `0` low hits) | Similar pattern in other conditions, mostly with smaller effects; `SD15` grouping is partly circular by design (by how much is unknown) |

## 2. Exact Two-Sample Sex-Interaction Audit (`249` NMR Biomarkers, `MOESM9` vs `MOESM10`)

Bonferroni threshold `p < 0.05 / 249 = 2.008e-4`: Full = `168`, Female = `156` (`62` F-only + `94` shared), Male = `108` (`14` M-only + `94` shared). Female vs Male `log(OR)` Pearson `r = 0.9173` (`p = 9.23e-101`), Spearman `rho = 0.9180`, OLS slope Male on Female `= 1.0375`. Median reconstructed `SE_F = 0.0375`, `SE_M = 0.0609`, empirical ratio `SE_M / SE_F = 1.6462` vs theoretical $\sqrt{882/312} = 1.6813$. Unequal precision alone would yield about `61` women-only and `3` men-only markers*, accounting for the women-only count and most, though not all, of the `14` men-only hits. Median sex-interaction `MDE80` (`80%` power, `alpha = 0.05`): `0.201` in `log(OR)` (`1.22x` odds-ratio ratio).

| Biomarker | Female `OR` (`p`) | Male `OR` (`p`) | Exact interaction `p` | `BH q` (`249` markers) | Note |
|---|---:|---:|---:|---:|---|
| `S_LDL_C_pct` | `0.982` (`0.646`) | `0.729` (`1.35e-8`) | **`1.25e-5`** | **`0.0031`** | Sole `q < 0.05` hit (stronger in **men**) |
| `Ala` (Alanine) | `1.151` (`7.12e-5`) | `1.138` (`0.0287`) | `0.8658` | `0.8908` | No sex difference shown for this marker |
| `Total_BCAA` | `1.083` (`0.0266`) | `1.113` (`0.0601`) | `0.6849` | `0.7512` | No sex difference shown for this marker |
| `PUFA_pct` | `0.850` (`1.02e-4`) | `0.860` (`5.67e-3`) | `0.8625` | `0.8908` | No sex difference shown for this marker |
| `PUFA_by_MUFA` | `0.771` (`4.44e-11`) | `0.795` (`1.35e-4`) | `0.6686` | `0.7470` | No sex difference shown for this marker |
| `bOHbutyrate` | `0.899` (`3.29e-3`) | `1.030` (`0.639`) | `0.0597` | `0.1791` | No adjusted sex difference shown (`p = 0.060`) |
| `Acetone` | `0.879` (`8.13e-4`) | `0.992` (`0.887`) | `0.0855` | `0.2107` | No adjusted sex difference shown (`p = 0.085`) |
| `Acetoacetate` | `0.941` (`0.0945`) | `1.051` (`0.388`) | `0.1046` | `0.2398` | No adjusted sex difference shown (`p = 0.105`) |

## 3. LightGBM 28-Feature SHAP & Separate Logistic Score Audit (`MOESM17` / `SD14`)

Total Mean SHAP `= 23.45`: `19` baseline traits = `69.10%` (`10` symptom questions = `47.29%`; tiredness/lethargy alone `22.48%`, whole-body pain `7.61%`), vs `9` NMR biomarkers = `30.90%` (`64.3%` of tree splits).

| NMR biomarker in 28-feature score | Mean SHAP | Logistic `Score Beta` (`p`) | Statin/fish-oil `Adj Score p` | Univariable `Indiv p` vs `C2` | Status in logistic score |
|---|---:|---:|---:|---:|---|
| `S-LDL-P` | `0.964` | `+0.375` (`3.31e-4`) | **`1.94e-4`** | `2.44e-7` | Only NMR passing `0.05 / 28` after adjustment |
| `PUFA %` | `0.804` | `+0.567` (`0.00124`) | `0.00321` | `1.38e-6` | Flips sign vs univariable (`-0.160`); fails `0.05/28` adj |
| `Total-P` | `1.049` | `-0.184` (`0.00755`) | `0.00717` | `1.19e-16` | Fails `0.05/28` adj |
| `S-LDL-TG` | `1.037` | `+0.254` (`0.00649`) | `0.01138` | `3.46e-21` | Fails `0.05/28` adj |
| `Acetone` | `0.651` | `-0.172` (`0.116`) | `0.120` | `2.75e-3` | Not significant in logistic score |
| `Acetoacetate` | `0.791` | `-0.091` (`0.763`) | `0.285` | `0.291` | Not significant individually or in logistic score |
| `L-VLDL-FC` | `0.801` | `+0.020` (`0.755`) | `0.627` | `8.62e-7` | Not significant in logistic score (flips sign after adjustment) |
| `M-VLDL-P` | `0.343` | `-0.045` (`0.893`) | `0.525` | `6.27e-12` | Not significant in logistic score (flips sign vs univariable) |
| `Leucine` | `0.807` | `-0.0004` (`0.996`) | `0.782` | `0.397` | Not significant individually or in logistic score (flips sign) |

## 4. Complete Blind-Test Confusion Matrix & `Specificity(Test)` Audit (`MOESM16` / `SD13`, `N = 16,876`)

| Model (`MOESM16`) | Feats (`NMR / Base`) | Test `AUC` | `Recall` | Printed `Spec` | True `Spec` (`TN/(TN+FP)`) | Test `PPV` | `FP : TP` | `F1` | `MCC` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Full LASSO` (orig wt) | `96` (`42 / 54`) | `0.877` | `0.7371` | `0.8566` | `0.8566` | `6.68%` | `14.0` | `0.1226` | `0.1928` |
| `Sig LASSO` (orig wt) | `55` | `0.876` | `0.7414` | `0.8550` | `0.8550` | `6.65%` | `14.0` | `0.1221` | `0.1928` |
| `Full ADABOOST` | `20` (**`0 / 20`**) | **`0.860`** | **`0.7371`** | `0.7380` *(err)* | `0.8254` | **`5.56%`** | `17.0` | **`0.1034`** | **`0.1696`** |
| `Full EBM` | `12` (`1 / 11`) | `0.864` | `0.7284` | `0.7300` *(err)* | `0.8295` | `5.62%` | `16.8` | `0.1044` | `0.1698` |
| `Full RF` (19) | `19` | `0.847` | `0.7284` | `0.7300` *(err)* | `0.8214` | `5.38%` | `17.6` | `0.1002` | `0.1645` |
| `Full RF` (15) | `15` | `0.841` | `0.7155` | `0.7170` *(err)* | `0.8072` | `4.92%` | `19.3` | `0.0920` | `0.1522` |
| `Full XGBOOST` | `6` (**`0 / 6`**) | **`0.829`** | **`0.7155`** | `0.7170` *(err)* | `0.7982` | **`4.71%`** | `20.2` | **`0.0884`** | **`0.1471`** |
| **`Full LGBM` (selected)** | **`28` (`9 / 19`)** | **`0.827`** | **`0.7026`** | **`0.7040` *(err)*** | **`0.8008`** | **`4.69%`** | **`20.3`** | **`0.0878`** | **`0.1449`** |
| `Full LGBM` (unscaled) | `28` (`9 / 19`) | `0.826` | `0.6897` | `0.6910` *(err)* | `0.8003` | `4.59%` | `20.8` | `0.0861` | `0.1409` |

All 7 forward-selection rows in `MOESM16` print `Specificity(Test) = Recall(Test) + 0.001..0.002` (below the true specificities computed from the counts, so the misprint makes models look worse, not better); all 6 `LASSO` rows match `TN / (TN + FP)` to 4+ decimals (`RF` 15-feature row also prints `Precision(CV) = 0.3969` vs `738 / 917 = 0.8048`). True false-positive rates (`1 - true specificity`) are `14%–20%*` (matching the main text's `FPR = 0.20` for LightGBM), whereas `93.3%–95.4%` of positive calls are wrong (`1 - PPV`).

## 5. Comorbidity Correlations, Lower-Comorbidity Subset, Medications & `SD15` Stratification

- **ME/CFS vs 7 comorbid cohorts (`MOESM7`, 249 NMR `log(OR)` Pearson `r`):** Hypothyroidism `+0.9401`, Hypertension `+0.8654`, Depression `+0.8205`, IBS `+0.7763`, Migraine `+0.6675`, Hay fever `+0.5213`, Asthma `+0.4015` (mostly with smaller effects: median `9%–62%` of ME/CFS sizes*).
- **Lower-comorbidity subset (`MOESM12`, `n = 354` vs `n = 1,194` across `168` Bonferroni markers):** `158 / 168` (`94.0%`) show smaller `|log(OR)|`; median `logOR_sub / logOR_full = 0.657` (`34.3%` median attenuation); `165 / 168` keep their sign* (authors report `31 / 168` remain significant).
- **Medication imbalance (`MOESM19` / `SD16`, ME/CFS vs `C2` controls):** Blood-pressure drugs: Males `60 (19.2%)` vs `65 (0.3%)`, Females `157 (17.8%)` vs `34 (0.1%)`. Cholesterol-lowering drugs: Males `62 (19.9%)` vs `283 (1.1%)`, Females `125 (14.2%)` vs `163 (0.6%)`. (Methods adjusted the main regressions for two medication classes.)
- **Partly circular `SD15` score-percentile stratification (`MOESM18`):** High (`96–100th`): `175` Bonferroni hits (`median |logOR| = 1.447x` full cohort); Medium (`81–95th`): `68`; Low (`1–80th`): `0` Bonferroni hits (`1 / 249` at `p < 0.05`, `median |logOR| = 0.087x` full cohort).

*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.
