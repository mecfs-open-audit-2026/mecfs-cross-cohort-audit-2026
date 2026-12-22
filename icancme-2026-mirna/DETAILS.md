# Vahdani, Raj, Moreau et al. (`Zenodo 23896435`) — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live by [`reproduce.py`](reproduce.py) directly from
`https://zenodo.org/api/records/23896435` (< 120 KB; 12 CSVs + 12 Python
scripts; N = 137 unique participants by numeric values, 138 by raw ID strings).
Zero raw participant numbers are printed; IDs are reduced to anonymized
site/cohort prefix patterns (`POTS-#` [Site-A / Calgary], `TEM-#`, `ME-#-T0`,
`EM-#`, `#-T0` [Site-B / Montreal]). Research use only; not medical advice.

## 1. Cohort Demographics and Site/Prefix Composition

| Clinical Group | n | % Female | Age Mean ± SD | Anonymized Site/Cohort Prefix Counts | `mir-181a-5p` Median |
|---|---:|---:|---:|---|---:|
| HC | 43 | 51.2% | 47.8 ± 10.2 | 100% Montreal (`TEM-#`: 43) | 0.714 |
| POTS | 32 | 96.9% | 29.6 ± 8.3 | 100% Calgary (`POTS-#`: 32) | 0.268 |
| ME | 32 | 81.2% | 49.9 ± 10.9 | 100% Montreal (`ME-#-T0`: 26, `EM-#`: 6) | 0.797 |
| ME+POTS | 30 | 93.3% | 39.3 ± 12.9 | Montreal (`#-T0`: 12, `EM-#`: 10) + Calgary (`POTS-#`: 8) | 2.396 |

- **Zero site overlap in `POTS vs HC` and `ME vs POTS`:** 32 of 32 POTS samples
  are Calgary (`POTS-#`), whereas 43 of 43 HC and 32 of 32 ME are Montreal.
- **Within-diagnosis site prediction:**
  - Inside `ME+POTS` (n = 30): 5-fold CV Random Forest predicts Calgary
    (`POTS-#`, n = 8) vs Montreal (n = 22) at AUC = 0.8523 (LogReg 0.8182;
    0.86–0.90 across within-diagnosis site classifiers) and predicts all 3
    prefixes (`#-T0` vs `EM-#` vs `POTS-#`) at macro-OvR AUC = 0.8751.
    `mir-181a-5p` varies 117-fold across prefixes: Calgary `POTS-#` median
    0.122, Montreal `#-T0` 2.289 (19x), Montreal `EM-#` 14.194 (117x; Calgary
    vs Montreal MWU p = 1.19e-4, Kruskal-Wallis p = 1.52e-4).
  - Inside `ME` (n = 32): 5-fold CV Random Forest predicts `EM-#` (n = 6) vs
    `ME-#-T0` (n = 26) at AUC = 0.8462.
  - Within Montreal (`ME vs HC`): the 4 miRNAs give AUC = 0.63–0.79 (vs Age +
    Sex = 0.68), below the 0.86–0.90 within-diagnosis site separation.

## 2. `Site + Age` Adjustment and Same-Site Calgary Check (`ME+POTS vs POTS`, N = 62)

| miRNA (`ME+POTS vs POTS`, N = 62) | Pooled Ratio / AUC (MWU p) | `Site + Age` OLS log2FC (p) | `Site` Term log2FC (p) | Calgary Only (8 vs 32) Ratio / AUC (MWU / Age-adj p) |
|---|---:|---:|---:|---:|
| `mir-181a-5p` (title biomarker) | 8.94x / 0.843 (3.71e-6) | +0.565 (p = 0.526) | -4.313 (20x, p = 4.57e-6) | 0.45x / 0.473 (p = 0.829 / 0.536) |
| `mir-452-3p` | 0.37x / 0.233 (3.20e-4) | -1.111 (p = 0.118) | +0.192 (p = 0.778) | 0.31x / 0.160 (p = 0.002 / 0.023) |
| `mir-5010-3p` | 4.75x / 0.768 (3.03e-4) | +1.707 (p = 0.151) | -1.533 (p = 0.181) | 2.41x / 0.641 (p = 0.235 / 0.187) |
| `mir-3940-3p` | 0.34x / 0.206 (7.33e-5) | -1.100 (p = 0.389) | +0.011 (p = 0.993) | 0.54x / 0.242 (p = 0.025 / 0.610) |

- **Within-Montreal subsets and HC sex effect:**
  - Inside Montreal `EM-#` (10 ME+POTS vs 6 ME): a 20-year age gap (p = 0.0065)
    drives separation; all 4 miRNAs attenuate to OLS p = 0.073–0.791 after age
    adjustment.
  - Inside Montreal `-T0` (12 `#-T0` ME+POTS vs 26 `ME-#-T0` ME): age is
    comparable (p = 0.144), and `mir-181a-5p` (+1.389 log2FC, OLS p = 0.0023)
    and `mir-5010-3p` (+1.793 log2FC, OLS p = 1.38e-4) retain age-adjusted
    signal, though distinct ID conventions (`#-T0` vs `ME-#-T0`) leave
    sub-study/plate confounding unresolved without run metadata.
  - Inside `HC` alone (n = 43): `mir-181a-5p` is 2.68-fold higher in males than
    females (1.545 vs 0.576, MWU p = 0.0073), compounding the 48.8% vs 3.1%
    male gap in `POTS vs HC`.

## 3. Seed Sensitivity, Leakage Audit, and `POTS_vs_HC*.csv` Row Shift

Live parsing of the 4 primary Zenodo `.py` scripts confirms four distinct
`train_test_split` seeds (31, 16, 42, 3), test-set Youden thresholding
(`roc_curve(y_test, y_proba)`), and test-set probability recalibration
(`np.mean(y_test)`):

| Comparison (N) | Author Seed & AUC (100-Seed Pct) | 100-Seed Mean / Med [P05–P95] | Test-Youden Acc vs Train-OOB | 100x5 Nested OOF AUC: Age+Sex | 100x5 Nested OOF AUC: 4-miRNA (delta, boot p) |
|---|---:|---:|---:|---:|---:|
| `ME_POTS_vs_ME` (62) | seed=31: 0.967 (94.0th) | 0.850 / 0.869 [0.667–0.978] | 89.5% vs 74.2% (+15.3 pp) | 0.685 | 0.678 (-0.007, p = 0.937) |
| `ME_POTS_vs_POTS` (62) | seed=16: 0.944 (75.0th) | 0.902 / 0.911 [0.789–0.989] | 89.5% vs 82.5% (+6.9 pp) | 0.684 | 0.898 (+0.214, p = 0.012; site-confounded) |
| `ME_vs_POTS` (64) | seed=42: 0.990 (42.0th) | 0.989 / 1.000 [0.960–1.000] | 95.0% vs 92.3% (80.0% on s=42) | 0.932 | 0.996 (+0.064, p = 0.002; 100% site-confounded) |
| `POTS_vs_HC` (75) | seed=3: 0.985 (85.0th) | 0.957 / 0.969 [0.885–1.000] | 95.7% vs 86.2% (+9.4 pp) | 0.947 | 0.957 (+0.010, p = 0.733) |

**Excel off-by-one ID shift in `POTS_vs_HC*.csv`:** All 32 of 32 numeric
`(age, sex, 4-miRNA)` POTS rows match `ME_POTS_vs_POTS` and `ME_vs_POTS`
identically (so within-file ML metrics are unaffected), yet 26 of 32 (81.2%)
`Patients` IDs in `POTS_vs_HC*.csv` are shifted down by 1 row (25 exact +1-row
shifts). Naive merging by ID introduces apparent age errors up to 29 years and
`mir-3940-3p` discrepancies up to 55.93.
