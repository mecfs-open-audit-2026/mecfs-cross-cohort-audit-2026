# Wu et al. (2025, *Frontiers in Neuroscience*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC11955708` XML (`DOI 10.3389/fnins.2025.1535088`) and the files in the repository named in the article's data statement. Raw 3D voxel-level MRI files are not publicly deposited. Because `Five_thickness.csv` and `Twelve_thickness.csv` carry no subject key, our script (matching the authors' `thickness_comparison.R`) pairs thickness tables with the demographics table by row order. Zero raw subject IDs, zero single-year age counts under five, zero per-group test-half confusion-matrix counts, fractions, or percentages, and zero individual minimum or maximum endpoints are printed.

## 1. Demographics, Inclusion Criteria & Author Disclosures

Group summaries recomputed from the demographics table in the repository named in the article's data statement (N = 71: 37 CFS, 34 HC):
- **Age (yr):** CFS 35.35 ± 11.98 vs. HC 30.47 ± 11.46 (+4.88 yr, MWU p = 0.159, Student t p = 0.084). Table 1 prints both mean ages and their test (p = 0.159); the 4.88-year gap is the difference of the printed means.
- **BMI (kg/m²):** CFS 22.69 ± 2.52 vs. HC 21.73 ± 2.98 (+0.96, MWU p = 0.111, t p = 0.145).
- **SF-36:** CFS 54.40 ± 14.87 vs. HC 82.74 ± 10.79 (-28.34, MWU p = 1.94e-9).
- **PRI:** CFS 7.19 ± 5.01 vs. HC 1.76 ± 1.88 (+5.42, MWU p = 1.42e-7).
- **FS-14:** CFS 10.24 ± 2.52 vs. HC 4.50 ± 3.75 (+5.74, MWU p = 3.03e-8); 7 of 34 controls have `FS-14 > 7` (explicitly disclosed in Discussion).
- **Inclusion-age mismatch:** Methods states *"All subjects were right-handed and aged between 25 and 65"*, yet 20 of 71 participants (9 CFS, 11 HC) are aged < 25 (0 aged > 65).

Verbatim author disclosures credited from `PMC11955708` XML:
- Small sample size & cross-sectional limits (Discussion): *"The limitations of this study include that our sample size could potentially restrict the reliability of our results... several conclusions from this study may require a large, multi-center study... several conclusions from this cross-sectional study could be influenced by explanatory bias and observer effects."*
- Controls with fatigue (Discussion): *"seven subjects in the group were assessed as having moderate fatigue severities (score > 7) on the day they were recruited"*.
- Non-significant duration link (Discussion): *"although the anticorrelation was not statistically significant due to our small sample size"*.
- Multiple corrections on symptom regressions (Results/Discussion): *"However, only the SF-36 robustly remained the significance when considering multiple corrections."*
- Subcortical & psychiatric-score caveats (Discussion): *"our study focused on the brain surface and ignored subcortical regions... anxiety and depressive scores were not included in the analyses of this study"* (collecting `HAMD` and `PSQI` in `Trial_Study_Protocol_Translation_revised.pdf` Part 2 for parent trial `ChiCTR2000032577` does not contradict not including them in these analyses).

## 2. Script Sequential `aov()` vs. Adjusted OLS, `HC3`, Rank & Robust Tests

The article states *"And this difference was still obvious after eliminating confounding factors of age, gender, and BMI (p = 0.034)"* and never mentions `"ANOVA"`, `"sequential"`, or `"covariate"`. In `thickness_comparison.R` lines 90–91, `summary(aov(fatigue_thickness$mean ~ clinic_score$group + clinic_score$age + clinic_score$gender + clinic_score$BMI))` places `group` first under R's default Type-I sequential sums of squares, testing unadjusted `group` variance against full residual error (p = 0.0373 for `Five_mean`, matching `# p=0.037`; p = 0.0347 for `Twelve_mean`, which rounds to 0.035 and is close to — not established as the origin of — the article's printed p = 0.034).

After adjusting `Five_mean` for age, sex, and body mass index, the estimated difference is -0.035 mm (-0.079 to +0.009\*), an interval that includes both zero and the paper's unadjusted difference (-0.0456 mm). Method sensitivity across adjusted estimators (independent check\*; residuals show no clear non-normality\*, so both families are defensible):
- Adjusted OLS: p = 0.1194 (HC3 p = 0.1612).
- Adjusted rank-based and Huber robust tests: p = 0.030 to 0.046\*.
- Adjusted bisquare robust regression: p = 0.021\*; post hoc median regression: p = 0.159\*.
- 80% statistical power on adjusted `Five_mean`: requires 0.063 mm\*.

| Region | Raw diff (mm) | r with age | Unadj. MWU p | Type-I `aov` (`group` first) | Adjusted OLS p | `HC3` p | BH-FDR q (12 ROIs, OLS / HC3) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`Five_mean` (headline)** | -0.0456 | -0.326 | 0.0111 | 0.0373 | **0.1194** | **0.1612** | — |
| **`Twelve_mean`** | -0.0434 | -0.347 | 0.0127 | 0.0347 | **0.1061** | **0.1568** | — |
| `L_G_front_sup` | -0.0549 | -0.253 | 0.0753 | 0.0855 | 0.1279 | 0.1884 | 0.450 / 0.549 |
| `L_S_central`† | -0.0309 | +0.022 | 0.3139 | 0.1859 | 0.1876 | 0.1911 | 0.450 / 0.549 |
| `L_S_temporal_sup` | -0.0333 | -0.248 | 0.2474 | 0.1964 | 0.4329 | 0.4907 | 0.649 / 0.725 |
| `L_G_and_S_paracentral`† | -0.0892 | -0.186 | 0.0070 | 0.0182 | 0.0274 | 0.0522 | 0.329 / 0.549 |
| `L_G_precentral`† | -0.0298 | -0.194 | 0.0963 | 0.5042 | 0.7316 | 0.7547 | 0.754 / 0.791 |
| `L_G_postcentral` | -0.0373 | -0.248 | 0.1914 | 0.2634 | 0.4319 | 0.4801 | 0.649 / 0.725 |
| `R_G_front_sup` | -0.0527 | -0.265 | 0.0647 | 0.0937 | 0.1791 | 0.2288 | 0.450 / 0.549 |
| `R_S_intrapariet_and_P_trans`† | -0.0313 | -0.384 | 0.2767 | 0.2267 | 0.5866 | 0.6041 | 0.704 / 0.725 |
| `R_G_pariet_inf_Supramar` | -0.0187 | -0.286 | 0.6660 | 0.4909 | 0.7542 | 0.7910 | 0.754 / 0.791 |
| `R_G_orbital` | -0.0663 | -0.120 | 0.0630 | 0.0560 | 0.0826 | 0.1115 | 0.450 / 0.549 |
| `R_S_temporal_sup`† | -0.0466 | -0.443 | 0.0292 | 0.0369 | 0.2388 | 0.2872 | 0.478 / 0.574 |
| `R_G_and_S_paracentral` | -0.0293 | -0.224 | 0.2818 | 0.4252 | 0.5703 | 0.5938 | 0.704 / 0.725 |

*†Included in `Five_thickness.csv`.*
- **Global-thickness proxy sensitivity (`Five_mean ~ group + Other7_mean + age + sex + BMI`):** beta = -0.0070 mm, p_OLS = 0.5967, p_HC3 = 0.6219.

## 3. Code Audit of `mvpa_processes.py`, Test-Half Classification & Protocol PDF

1. **Pre-split scaling leakage (lines 20–21):** `gmv_prepare = StandardScaler().fit_transform(gmv_prepare)` precedes `train_test_split(..., test_size=0.5)` (line 23).
2. **No hyperparameter tuning (line 28):** `LinearSVC(tol=0.0001, C=1.0, ...)` hardcodes `C = 1.0`, contradicting Methods.
3. **Test-set-only cross-validation & permutation (lines 33 & 36):** `cross_val_score(svc, x_test, y_test, cv=2)` and `permutation_test_score(svc, x_test, y_test, cv=2, n_permutations=5000)` discard `x_train` (n = 35) and run 2-fold CV inside `x_test` (n = 36, 18 per fold).
4. **Test-half balanced accuracy:** The article already states that 70% (p = 0.023) is the balanced accuracy on the test half (matching line 36). To protect small cells, no per-group confusion-matrix counts, fractions, or percentages are reproduced here.
5. **Omitted non-cortical top weights:** `Supplementary-Materials.pdf` Table 1 places Destrieux's non-cortical `Unknown` medial wall at rank #1 in the left hemisphere (0.162) and rank #2 in the right hemisphere (0.101), omitted from Figure 3.
6. **Protocol dates & scales:** `Trial_Study_Protocol_Translation_revised.pdf` Part 1 (*"Study Protocol of the Article"*) is dated Feb 14, 2023 (after Oct 2022 recruitment ended; cover Nov 14, 2023), while Part 2 (Dec 28, 2019) records `HAMD` and `PSQI` collection in the parent trial (which does not contradict Discussion stating they were not included in these analyses).

## 4. Within-CFS Correlations, Out-of-Fold CV R², Stepwise AIC Null Audit & `MDE80`

- **Within-CFS (n = 37) `Five_mean` bivariate & age-adjusted correlations:**
  - vs. `SF-36`: Pearson r = +0.005 (p = 0.9777), Spearman rho = +0.032 (p = 0.8530), age-adjusted p = 0.4869.
  - vs. `FS-14`: r = -0.251 (p = 0.1338), rho = -0.211 (p = 0.2104), age-adjusted p = 0.2159.
  - vs. `PRI`: r = -0.091 (p = 0.5911), rho = -0.109 (p = 0.5189), age-adjusted p = 0.3465.
  - vs. `disease_month`: article prints *"Spearman R = -0.28, p = 0.08"*; our recomputation on the deposited table gives Pearson r = -0.133 (p = 0.4340), Spearman rho = -0.260 (p = 0.1203), age-adjusted p = 0.8851 (cause of the slight difference not established).

| Subset & Model | Outcome | In-sample adj R² | Model p | LOOCV R² | 5-fold CV R² | Beta signs (+ / -) |
|---|---|---:|---:|---:|---:|:---:|
| All (N = 71), 5-ROI (pruned) | `SF-36` | +0.219 | 0.0007 | +0.120 | +0.078 | 3 / 2 |
| All (N = 71), 5-ROI (pruned) | `FS-14` | +0.122 | 0.0187 | +0.010 | -0.023 | 2 / 3 |
| All (N = 71), 5-ROI (pruned) | `PRI` | +0.114 | 0.0235 | +0.030 | +0.016 | 2 / 3 |
| All (N = 71), 12-ROI (unpruned) | `SF-36` | +0.154 | 0.0346 | -0.116 | -0.215 | 7 / 5 |
| All (N = 71), 12-ROI (unpruned) | `FS-14` | +0.046 | 0.2551 | -0.269 | -0.359 | 7 / 5 |
| All (N = 71), 12-ROI (unpruned) | `PRI` | +0.032 | 0.3094 | -0.205 | -0.314 | 7 / 5 |
| CFS (n = 37), 5-ROI (pruned) | `SF-36` (article: *"p = 0.010, Fig. 5"*; script comment: `p < 0.001`) | +0.272 | 0.0098 | +0.044 | -0.045 | 3 / 2 |
| CFS (n = 37), 12-ROI (unpruned) | `SF-36` | +0.126 | 0.2189 | -0.432 | -0.558 | 7 / 5 |

- **CFS (n = 37) 5-ROI `SF-36` individual betas:** `L_G_and_S_paracentral` = +43.16 (p = 0.036), `L_G_precentral` = -58.82 (p = 0.016), `L_S_central` = +43.40 (p = 0.125), `R_S_intrapariet_and_P_trans` = -40.94 (p = 0.103), `R_S_temporal_sup` = +31.33 (p = 0.279).
- **Joint 5-ROI F-test controlling for `group + age + sex + BMI` (N = 71):** `SF-36` F = 3.992, p = 0.0034 (`group + age` only: F = 4.020, p = 0.0031); `FS-14` F = 1.626, p = 0.1667; `PRI` F = 1.391, p = 0.2401 (note authors already state *"However, only the SF-36 robustly remained the significance when considering multiple corrections"*).
- **Stepwise AIC null permutation (B = 1,000 random shuffles of `SF-36` from 12 ROIs; procedure from posted script):**
  - N = 71: p < 0.05 in 54.9%, p < 0.01 in 20.2%, median null adj R² = 0.071; empirical p for `SF-36 >= 0.219` is 0.0260, for `FS-14 >= 0.122` is 0.2030, for `PRI >= 0.114` is 0.2430.
  - CFS (n = 37): p < 0.05 in 58.5%, p < 0.01 in 22.1%, median null adj R² = 0.156; empirical p for CFS `SF-36 >= 0.272` is 0.1720.
- **Exact statistical power (80% power, two-sided alpha = 0.05, `nct.sf + finite_neg_tail`):** case–control (37 vs 34, df = 69) nominal `MDE80` d = 0.675 SD (0.063 mm\* on adjusted `Five_mean`), Bonferroni-12 d = 0.908 SD; within-CFS correlation (n = 37, df = 35) nominal `MDE80` |r| = 0.438.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
