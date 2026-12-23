# Baik et al. (2025, *Translational Psychiatry*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from Springer Nature `41398_2025_3590_MOESM3_ESM.xlsx` (`607 × 51` dried blood spot proteomics matrix + `Supplement table2`) (`PMC12514250`). Zero raw participant or sample IDs, zero individual min–max ranges, and zero `< 5` demographic sub-counts are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12514250`) discloses or claims | Independent verification on `MOESM3_ESM.xlsx` | Assessment |
|---|---|---|---|
| Open data & sensitivity check | Released complete `607 × 51` matrix, tested dropping `FN1` for education, and noted small predominantly female sample & education/demographic confounding in Limitations | Confirmed verbatim; MINI-7 psychiatric phenotyping unaffected | Transparent deposit enables exact re-verification |
| Three-group ANOVA & pairwise `Psych vs Gen` | Reports 17 ANOVA proteins (`FDR < 0.05`) and highlights psychiatric-vs-general PASC markers | Exact `log2` ANOVA `F` match (`r = 1.000000`, `max \|diff\| = 0.00088`, 17 FDR hits); pairwise `Psych (16) vs Gen (18)` yields **0 / 607** FDR `< 0.05` across all 4 tests (`min FDR = 0.219–0.296`) | All 17 ANOVA hits reflect PASC vs Recovered, not Psychiatric vs General |
| Panel 2 (`FLNA + VTA1`) classifier | Reports AUC `0.831` (`95% CI 0.6–1`; `0.823` in Discussion) | Honest nested 5-fold CV top-2 drops to **0.489–0.492** linear (`0.547` RF); 500 random-label leaked permutations reach median leaked 5-fold CV **0.830** (`p = 0.493`) | Consistent with selection leakage across 607 proteins |
| Multi-protein `Psych vs Gen` & hematocrit axis | Unadjusted multi-protein models | Unadjusted nested CV (`0.669` all-607, `0.722` DEP-filt) tracks a DBS `Plt_z` up (`p = 0.029`, `FLNA` vs platelets `r = +0.892`) / `RBC_z` down (`p = 0.020`) shift (`Plt - RBC` AUC `0.729`); in-fold adjustment drops both to **0.543–0.544** | Residual multi-protein signal reflects DBS platelet/RBC composition |
| `PASC vs Recovered` fibrinogen gap | Reports coagulation/cytoskeletal PASC biomarkers (`SNCA`, `FGB`, `FGG`, `FGA`, tubulins) | `FGA`/`FGB`/`FGG` are **12.9×–18.3×** higher by median (`10.1×–15.6×` mean, `FDR <= 2.1e-7`) while whole-blood `HBA2`/`HBB`/`HBD`/`CA1` stay `0.96×–1.08×`; removing 17 ANOVA proteins drops top-4 nested CV `0.928 -> 0.562` (`Psych vs Rec`) | Matches a fibrin-clotting or extraction-solubility gap (cause not recorded) |
| 3-class Decision Tree & Figure 4 `PKM` threshold | Reports 82% (`9/11`) accuracy on one `40/11` split with `SNCA = 838.4`, `PKM = 6.3556`, `SORD = 58.4462` | Across 500 stratified `40/11` splits, honest DT averages **50.7%** (median `54.5%`, `1.8%` reach `81.8%`; `38.8%` / `0.0%` excl. 17 ANOVA); printed `PKM = 6.3556` sits far below the raw lower quartile (`56.13`) and lowest tenth while sitting just above the `log2` upper quartile (`6.26`) | Single split is unstable; `PKM = 6.3556` is off-scale on raw units |

## 2. Pairwise Differential Testing & `MDE80` Power (`607` Proteins)

Exact two-sample `MDE80`: Psychiatric (16) vs General (18) = **0.993 SD** (`alpha = 0.05`) and **1.868 SD** (`Bonf-607`); Psychiatric (16) vs Recovered (17) = **1.007 SD** (`alpha = 0.05`) and **1.902 SD** (`Bonf-607`).

| Pairwise contrast | Test | Nominal `p < 0.05` | BH-FDR `< 0.05` | Min BH-FDR |
|---|---|---:|---:|---:|
| `Psychiatric (16) vs General (18)` | Student `t` (`log2`) | 63 | **0** | 0.2964 |
| `Psychiatric (16) vs General (18)` | Welch `t` (`log2`) | 62 | **0** | 0.2905 |
| `Psychiatric (16) vs General (18)` | Student `t` (raw) | 66 | **0** | 0.2191 |
| `Psychiatric (16) vs General (18)` | Mann-Whitney U | 67 | **0** | 0.2694 |
| `Psychiatric (16) vs General (18)` | Published `Supplement table2` BH | 63 | **0** | 0.2964 |
| `Psychiatric (16) vs Recovered (17)` | Student `t` (`log2`) | 62 | 14 | `< 0.0001` |
| `General (18) vs Recovered (17)` | Student `t` (`log2`) | 75 | 21 | `< 0.0001` |

## 3. Fibrinogen / Clotting Proteins vs. Whole-Blood Hemoglobins

| Protein | Median `Psych / Rec` | Median `Gen / Rec` | Mean `Psych / Rec` | Mean `Gen / Rec` | Published ANOVA `FDR` |
|---|---:|---:|---:|---:|---:|
| `FGB` (Fibrinogen beta) | **15.35×** | **14.62×** | 12.25× | 10.10× | `1.78e-07` |
| `FGG` (Fibrinogen gamma) | **18.30×** | **17.78×** | 15.62× | 13.00× | `1.78e-07` |
| `FGA` (Fibrinogen alpha) | **12.95×** | **12.88×** | 11.99× | 10.17× | `2.08e-07` |
| `F2` (Prothrombin) | 1.40× | 1.30× | 1.44× | 1.32× | `5.51e-06` |
| `SNCA` (Alpha-synuclein) | 1.79× | 1.93× | 1.82× | 1.81× | `1.76e-05` |
| `TUBB4B` | 2.03× | 2.08× | 1.97× | 1.88× | `7.49e-05` |
| `SERPINF2` | 1.33× | 1.19× | 1.28× | 1.18× | `2.36e-04` |
| `TUBA4A` | 1.92× | 1.78× | 1.94× | 1.71× | `2.81e-04` |
| `HBA2` (Whole-blood RBC) | **1.05×** | 1.21× | 1.06× | 1.20× | NS |
| `HBB` (Whole-blood RBC) | **1.08×** | 1.24× | 1.08× | 1.24× | `3.46e-02` |
| `HBD` (Whole-blood RBC) | **0.96×** | 1.07× | 1.00× | 1.09× | NS |
| `CA1` (Whole-blood RBC) | **1.02×** | 1.08× | 0.98× | 1.06× | NS |

Across all 51 DBS samples, `SNCA` correlates strongly with fibrinogen (`FGA`/`FGB`/`FGG`: `r = +0.7927`, `p = 4.14e-12`) and not with canonical RBC markers (`r = +0.1548`, `p = 0.278`), while `FLNA` correlates tightly with canonical DBS platelet markers (`r = +0.8915`, `p = 1.78e-18`).

## 4. Machine-Learning Leakage, Blood-Composition Residualization & Decision-Tree Audits

| Evaluation (`Psychiatric 16 vs General 18` unless noted) | Classifier | Leaked apparent | Leaked 5-fold CV | Honest nested 5-fold CV (10 repeats) |
|---|---|---:|---:|---:|
| Panel 2 (`FLNA + VTA1`) / Top-2 nested | `LogReg` | 0.851 | 0.807 | **0.490 ± 0.043** |
| Panel 2 (`FLNA + VTA1`) / Top-2 nested | `LogReg (unreg)` | 0.868 | 0.810 | **0.492 ± 0.050** |
| Panel 2 (`FLNA + VTA1`) / Top-2 nested | `LDA` | 0.840 | 0.791 | **0.490 ± 0.046** |
| Panel 2 (`FLNA + VTA1`) / Top-2 nested | `LinearSVM` | 0.837 | 0.798 | **0.489 ± 0.052** |
| Panel 2 (`FLNA + VTA1`) / Top-2 nested | `Random Forest` | 0.990 | 0.819 | **0.547 ± 0.075** |
| 500 random-label leaked permutations (top-2 of 607) | `LogReg` | median 0.868 | **median 0.830** (`IQR 0.799–0.858`) | `p = 0.493` vs published `0.831` |
| Unadjusted multi-protein nested CV | `LogReg` | — | — | `DEP-filt`: 0.722 ± 0.072; `all-607`: 0.669 ± 0.062 |
| **In-fold `Plt_z + RBC_z` residualized nested CV** | `LogReg` | — | — | `top-2`: **0.426 ± 0.053**; `DEP-filt`: **0.544 ± 0.082**; `all-607`: **0.543 ± 0.113** |
| `Psych (16) vs Rec (17)` top-4 nested CV | `LogReg` | — | — | All 607: **0.928 ± 0.003** -> Excl. 17 ANOVA: **0.562 ± 0.075** (`Δ = -0.365`) |
| `All PASC (34) vs Rec (17)` top-4 nested CV | `LogReg` | — | — | All 607: **0.911 ± 0.007** -> Excl. 17 ANOVA: **0.582 ± 0.049** (`Δ = -0.330`) |

### 4.1 Three-Class Decision Tree Across 500 Stratified `40 / 11` Splits & Figure 4 Thresholds

| Decision-tree configuration (`500` splits, `test = 11`) | Mean accuracy | Median (`IQR`) | Splits reaching `>= 9/11` (`81.8%`) |
|---|---:|---:|---:|
| Honest `DT` (all 607, `max_depth = 3`) | **50.7%** | 54.5% (`45.5%–54.5%`) | **1.8%** |
| Honest `DT` (all 607, unrestricted) | 51.0% | 54.5% (`45.5%–54.5%`) | 1.8% |
| Fixed pre-selected `SNCA + PKM + SORD` (`max_depth = 3`) | 70.6% | 72.7% (`63.6%–81.8%`) | 30.8% |
| Honest `DT` (excluding 17 ANOVA proteins, `max_depth = 3`) | **38.8%** | 36.4% (`27.3%–45.5%`) | **0.0%** |

Figure 4 printed split thresholds vs. raw and `log2` sample quartiles (`N = 51`; medians and interquartile ranges only; zero individual min–max bounds, `0/N` cells, or single-sample quantiles):

| Protein | Printed threshold | Raw median (`IQR`) | Position vs raw quartiles | `log2` median (`IQR`) | Position vs `log2` quartiles |
|---|---:|---|---|---|----|
| `SNCA` | `838.4` | 1,011.53 (`614.46–1,178.39`) | Inside raw IQR | 9.98 (`9.26–10.20`) | Far above `log2` IQR |
| **`PKM`** | **`6.3556`** | **63.94** (`56.13–76.62`) | **Far below raw Q25 & lowest tenth** | **6.00** (`5.81–6.26`) | **Just above `log2` Q75 (on `log2` scale)** |
| `SORD` | `58.4462` | 56.25 (`51.99–63.52`) | Inside raw IQR | 5.81 (`5.70–5.99`) | Far above `log2` IQR |
