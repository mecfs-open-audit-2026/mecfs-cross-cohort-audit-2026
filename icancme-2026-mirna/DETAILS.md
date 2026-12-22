# Vahdani, Raj, Moreau et al. (`Zenodo 23896435`) — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live by [`reproduce.py`](reproduce.py) directly from
`https://zenodo.org/api/records/23896435` (< 120 KB; 12 CSVs + 12 Python
scripts; N = 137 unique participants by numeric values) and companion GEO record
`GSE352406`. Zero raw participant numbers are printed; IDs are reduced to
anonymized prefix patterns (`POTS-#` [Calgary-type, inferred from prefixes and
affiliations], `TEM-#`, `ME-#-T0`, `EM-#`, `#-T0` [Montreal-type, inferred]).
Small sex cells (n < 5) are masked as `>90% F`, and no single-row maxima are
reported. Research use only; not medical advice.

## 1. Cohort Demographics, Prefix Composition, and Within-Site Checks

| Clinical Group | n | % Female | Age Mean ± SD | Anonymized Prefix Counts (Site Inferred) | `mir-181a-5p` Median |
|---|---:|---:|---:|---|---:|
| HC | 43 | 51.2% | 47.8 ± 10.2 | Montreal-type (`TEM-#`: 43) | 0.714 |
| POTS | 32 | >90% | 29.6 ± 8.3 | Calgary-type (`POTS-#`: 32) | 0.268 |
| ME | 32 | 81.2% | 49.9 ± 10.9 | Montreal-type (`ME-#-T0`: 26, `EM-#`: 6) | 0.797 |
| ME+POTS | 30 | >90% | 39.3 ± 12.9 | Montreal-type (`#-T0`: 12, `EM-#`: 10) + Calgary-type (`POTS-#`: 8) | 2.396 |

- **Complete vs partial prefix confounding:** All 32 POTS samples carry `POTS-#`,
  whereas all 43 HC and 32 ME samples carry Montreal-type prefixes (`ME vs POTS`
  and `POTS vs HC` cannot be tested within a single prefix group). Companion GEO
  `GSE352406` lists 137 participants in its summary vs 121 in its design (20
  ME+POTS, 26 ME — differing by exactly the 10 ME+POTS and 6 ME `EM-#` samples).
- **`ME+POTS vs ME` survives within Montreal-type samples:**
  - Across all Montreal-type samples (22 ME+POTS vs 32 ME): 6 learners (LR, RF,
    ET, KNN, GNB, GB) achieve 5-fold CV AUCs of 0.812–0.896 (best ET = 0.896,
    95% CI 0.786–0.978); `mir-181a-5p` alone gives AUC = 0.844 (0.729–0.938).
  - Within the age-balanced `-T0` sub-cohort (12 `#-T0` ME+POTS vs 26 `ME-#-T0`
    ME; age MWU p = 0.144): 6 learners give 0.737–0.901 (best LR = 0.901, 95% CI
    0.779–0.988) vs Age+Sex LR = 0.580. `mir-181a-5p` alone keeps AUC = 0.827
    (0.685–0.943; age-adjusted log2FC = +1.389, OLS p = 0.0023) and `mir-5010-3p`
    keeps +1.793 (p = 1.38e-4), though distinct ID formats leave plate/sub-study
    differences open without run metadata.
  - Within Montreal `EM-#` (10 ME+POTS vs 6 ME): an age gap (MWU p = 0.0065)
    accounts for all 4 miRNAs (age-adjusted OLS p = 0.073–0.791).
- **Within-diagnosis prefix and sub-cohort separation:**
  - Inside `ME+POTS` (n = 30): 5-fold CV separates Calgary-type (`POTS-#`, n = 8)
    vs Montreal-type (n = 22) at RF AUC = 0.852 (95% CI 0.680–0.972), LR AUC =
    0.818 (0.615–0.968), and 3-prefix macro-OvR RF AUC = 0.875. `mir-181a-5p`
    medians span 117-fold: `POTS-#` 0.122, `#-T0` 2.289 (19x), `EM-#` 14.194
    (117x; Calgary- vs Montreal-type MWU p = 1.19e-4, Kruskal-Wallis p = 1.52e-4).
  - Inside `ME` (n = 32): 5-fold CV RF separates the `EM-#` (n = 6) vs `ME-#-T0`
    (n = 26) Montreal sub-cohorts at AUC = 0.846.
  - Inside `HC` (n = 43): `mir-181a-5p` is 2.68-fold higher in males than females
    (1.545 vs 0.576, MWU p = 0.0073).

## 2. Prefix + Age Adjustment and Calgary-Type Check (`ME+POTS vs POTS`, N = 62)

| miRNA (`ME+POTS vs POTS`, N = 62) | Unadj log2FC / Ratio (MWU p) | `Prefix + Age` OLS log2FC (p) | `Prefix` Term log2FC (p) | Calgary-Type (8 vs 32) Ratio / AUC [95% CI] (MWU / Age-adj p) |
|---|---:|---:|---:|---:|
| `mir-181a-5p` | +3.19 / 8.94x (3.71e-6) | +0.56 (p = 0.526) | -4.31 (p = 4.57e-6) | 0.45x / 0.473 [0.18–0.76] (p = 0.829 / 0.536) |
| `mir-452-3p` | -1.58 / 0.37x (3.20e-4) | -1.11 (p = 0.118) | +0.19 (p = 0.778) | 0.31x / 0.160 [0.04–0.29] (p = 0.002 / 0.023) |
| `mir-5010-3p` | +2.84 / 4.75x (3.03e-4) | +1.71 (p = 0.151) | -1.53 (p = 0.181) | 2.41x / 0.641 [0.45–0.81] (p = 0.235 / 0.187) |
| `mir-3940-3p` | -2.02 / 0.34x (7.33e-5) | -1.10 (p = 0.389) | +0.01 (p = 0.993) | 0.54x / 0.242 [0.08–0.43] (p = 0.025 / 0.610) |

*Note:* Only `mir-181a-5p` shows no difference within Calgary-type samples
(direction undetermined; compare its AUC = 0.827–0.844 in Montreal-type `ME+POTS
vs ME`). The other three keep over half their unadjusted log2 shifts with wide
uncertainty (only 8 Calgary-type `ME+POTS` samples) and remain unresolved.

## 3. Dual-Learner Baselines, Author LOO Checks, 100-Seed Sweep, and Paired Cut-Point Gain

Live inspection of the 12 deposited scripts confirms 4 dedicated age-and-sex-only
scripts, leave-one-out (`LOO`) and `.632+` checks, four split seeds (31, 16, 42,
3), and test-set Youden thresholding (`roc_curve(y_test, ...)`) plus test-set
recalibration (`np.mean(y_test)`). For pooled `ME+POTS vs ME` (N = 62), 10x5 CV
Random Forest achieves 4-miRNA AUC = 0.874 vs 0.645 for Age+Sex (paired diff
+0.229, 95% CI +0.085 to +0.378) and 0.740 for Site-Prefix+Age+Sex (paired diff
+0.134, 95% CI -0.003 to +0.275).

| Comparison (N) | Author Seed AUC (100-Seed Pct; Mean [P05–P95]) | Re-Impl. RF LOO (miRNA / Age+Sex) | Paired Cut-Point Gain: Same Split / 100-Split Mean | 100x5 Nested LogReg OOF: Age+Sex vs 4-miRNA (diff, p) |
|---|---:|---:|---:|---:|
| `ME_POTS_vs_ME` (62) | s=31: 0.967 (94.0th; 0.850 [0.667–0.978]) | 0.885 / 0.630 | +0.0 pp / +9.7 pp (83.9% vs 74.2%) | 0.685 vs 0.678 (-0.007, p = 0.937) |
| `ME_POTS_vs_POTS` (62) | s=16: 0.944 (75.0th; 0.902 [0.789–0.989]) | 0.878 / 0.632 | +10.5 pp / +5.8 pp (88.4% vs 82.5%) | 0.684 vs 0.898 (+0.214, p = 0.012) |
| `ME_vs_POTS` (64) | s=42: 0.990 (42.0th; 0.989 [0.960–1.000]) | 0.995 / 0.846 | +15.0 pp / +5.1 pp (97.5% vs 92.3%) | 0.932 vs 0.996 (+0.064, p = 0.002) |
| `POTS_vs_HC` (75) | s=3: 0.985 (85.0th; 0.957 [0.885–1.000]) | 0.964 / 0.889 | +0.0 pp / +6.2 pp (92.4% vs 86.2%) | 0.947 vs 0.957 (+0.010, p = 0.733) |

*Note:* The cut-point choice affects thresholded accuracy only and does not change
any AUC. With full inner-grid re-tuning inside every seed (`--full-grid-sweep`),
seed 31 remains at the 94th percentile (mean ~0.842; same-split paired cut-point
gain ~5.3 pp).

## 4. Identifier-Column Mismatch in `POTS_vs_HC*.csv` (No Effect on Results)

All 32 of 32 numeric `(age, sex, 4-miRNA)` POTS rows in `POTS_vs_HC*.csv` match
`ME_POTS_vs_POTS` and `ME_vs_POTS` identically, but 26 of 32 (81.2%) `Patients`
identifiers differ (25 exact +1-row shifts, with 1 ID unique to `POTS_vs_HC` and
1 unique to the other files). Because every deposited Python script discards the
identifier column, no published AUC or model metric is affected; the mismatch
matters only when merging files by identifier.
