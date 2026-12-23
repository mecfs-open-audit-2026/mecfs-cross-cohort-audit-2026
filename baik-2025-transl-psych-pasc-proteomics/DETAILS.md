# Baik et al. (2025, *Translational Psychiatry*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every primary figure below is recomputed live by `reproduce.py` from Springer Nature `41398_2025_3590_MOESM3_ESM.xlsx` (`607 × 51` dried blood spot proteomics matrix + `Supplement table2`) (`PMC12514250`). Zero raw participant or sample IDs, zero individual min–max ranges, and zero `< 5` demographic sub-counts are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12514250`) discloses or claims | Independent verification on `MOESM3_ESM.xlsx` | Assessment |
|---|---|---|---|
| Open data & sensitivity check | Released complete `607 × 51` matrix, tested dropping `FN1` for education, and noted small predominantly female sample & education/demographic confounding in Limitations | Confirmed verbatim; MINI-7 psychiatric phenotyping unaffected | Transparent deposit enables exact re-verification |
| Three-group ANOVA & pairwise `Psych vs Gen` | Reports 17 ANOVA proteins (`FDR < 0.05`); defines pairwise hits by *"Student's t-test (P value ≤ 0.05, ratio ≥ 1.3 or ≤ 0.8)"* (no pairwise FDR claimed) | Exact `log2` ANOVA `F` match (`r = 1.000000`, `max \|diff\| = 0.00088`, 17 FDR hits); pairwise `Psych (16) vs Gen (18)` yields **0 / 607** FDR `< 0.05` across all 4 tests (`min FDR = 0.219–0.296`), though 63 nominal hits exceed shuffled mean `29`* (`p = 0.022`*) | Pairwise contrast has 0 FDR hits (a threshold not claimed by the paper); nominal count exceeds chance |
| Panel 2 (`FLNA + VTA1`) classifier | States only *"based on the logistic regression method"* (no CV scheme described); reports AUC `0.831` (`95% CI 0.6–1`; `0.823` in Discussion) | Under the **paper's exact selection rule** (returns `FLNA + VTA1` verbatim*): nested AUC **0.65*** (random splits) to **0.70*** (5-fold; `0.53–0.84`*, `p ~ 0.03`* vs shuffled; shuffles reach `0.831` in `8%–12%`*; outside selection gives `0.84`*; power only `11%–22%`* for `0.8–1.2 SD`). Under the simpler **top 2 of 607 by `p`** rule (which does not pick `FLNA`/`VTA1`, ranked 6th & 14th*): nested 5-fold CV `0.489–0.492` linear (`0.547` RF), 500 outside-selected perms median `0.830` (`p = 0.493`) | Not supported as a validated classifier; low power means a real two-protein effect cannot be excluded |
| Second panel (`Psych vs Rec`) & blood-composition axis | Reports a 4-protein `Psych vs Rec` panel and unadjusted `Psych vs Gen` models | 4-protein `Psych vs Rec` panel reaches nested AUC **0.78*** (`p <= 0.006`* vs shuffled). On `Psych vs Gen`, `Plt_z` (`p = 0.029`, `FLNA` vs platelets `r = +0.892`) and `RBC_z` (`p = 0.020`) alone score `0.729` AUC; adjusting for marker lists lowers paper's 2-protein nested AUC `0.68 -> 0.51`* (random scores `0.69`*) and `all-607`/`DEP-filt` to `0.543–0.544`, though adjusting may remove real signal because `FLNA` correlates with platelets (`r = 0.89`) | Remaining `Psych vs Gen` signal tracks blood-cell marker proteins |
| `PASC vs Recovered` fibrinogen gap | Reports coagulation/cytoskeletal PASC biomarkers (`SNCA`, `FGB`, `FGG`, `FGA`, tubulins) | Fibrinogen chains (`FGA`/`FGB`/`FGG`) are **13×–18×** lower in recovered spots (`FDR <= 2.1e-7`) while haemoglobins (`HBA2`/`HBB`/`HBD`/`CA1`) are similar (`0.96×–1.08×`); cause unknown. Removing 17 ANOVA proteins drops top-4 nested CV `0.928 -> 0.562` (`Psych vs Rec`) and `0.911 -> 0.582` (`All PASC vs Rec`), though `0.56–0.58` is biased low because removed on the same people | Large unexplained fibrinogen drop in recovered spots despite similar haemoglobins |
| 3-class Decision Tree & Figure 4 `PKM` threshold | Reports 82% (`9/11`) accuracy on one `40/11` split with `SNCA = 838.4`, `PKM = 6.3556`, `SORD = 58.4462` (legend: *"protein standardized intensity value of 838.4"*) | 5-fold validation reaches **53%*** vs `34%`* shuffled overall (`p = 0.007`*), but `Psych vs Gen` alone **53%*** vs `51%`* (`p = 0.40`*); across 500 `40/11` splits mean **50.7%** (`1.8%` reach `81.8%`). `SNCA` and `SORD` match the deposited scale, while `10× PKM` sits near the deposited median (`63.94`) — likely a misplaced decimal | Tree separates recovered controls from the rest; `PKM` cutoff likely misplaced decimal |

## 2. Pairwise Differential Testing & `MDE80` Power (`607` Proteins)

Exact two-sample `MDE80`: Psychiatric (16) vs General (18) = **0.993 SD** (`alpha = 0.05`) and **1.868 SD** (`Bonf-607`); Psychiatric (16) vs Recovered (17) = **1.007 SD** (`alpha = 0.05`) and **1.902 SD** (`Bonf-607`). At 16 vs 18, nested two-protein CV detects two true proteins of `0.8 SD` in `11%–13%`* of runs (`1.2 SD`: `16%–22%`*).

| Pairwise contrast | Test | Nominal `p < 0.05` | BH-FDR `< 0.05` | Min BH-FDR |
|---|---|---:|---:|---:|
| `Psychiatric (16) vs General (18)` | Student `t` (`log2`) | 63 *(vs mean 29* shuffled, `p = 0.022`*)* | **0** | 0.2964 |
| `Psychiatric (16) vs General (18)` | Welch `t` (`log2`) | 62 | **0** | 0.2905 |
| `Psychiatric (16) vs General (18)` | Student `t` (raw) | 66 | **0** | 0.2191 |
| `Psychiatric (16) vs General (18)` | Mann-Whitney U | 67 | **0** | 0.2694 |
| `Psychiatric (16) vs General (18)` | Published `Supplement table2` BH | 63 | **0** | 0.2964 |
| `Psychiatric (16) vs Recovered (17)` | Student `t` (`log2`) | 62 | 14 | `< 0.0001` |
| `General (18) vs Recovered (17)` | Student `t` (`log2`) | 75 | 21 | `< 0.0001` |

## 3. Fibrinogen / Clotting Proteins vs. Whole-Blood Haemoglobins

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

## 4. Nested Cross-Validation, Blood-Composition Residualization & Decision-Tree Audits

Note: No cross-validation scheme is stated in the article text (*"based on the logistic regression method"*). Below we distinguish the **paper's exact selection rule** (nominal `p`, ratio limits as flagged, exclusive to one contrast, excluding keratin/immunoglobulin — returns `FLNA + VTA1` verbatim* on all 34 samples) from `reproduce.py`'s simpler **top 2 of 607 by `p`** rule (where `FLNA` and `VTA1` rank 6th and 14th*).

| Evaluation (`Psychiatric 16 vs General 18` unless noted) | Classifier | Full-sample selected (apparent) | Full-sample selected (5-fold / splits) | Nested CV (selection inside training folds) |
|---|---|---:|---:|---:|
| **Paper's exact rule** (`FLNA + VTA1` on full data)* | `LogReg` | — | `0.84`* (random splits) | **0.65*** (random splits) to **0.70*** (5-fold; `0.53–0.84`*, `p ~ 0.03`*; shuffles reach `0.831` in `8%–12%`*) |
| **Paper's exact rule** adjusted for blood-cell marker lists* | `LogReg` | — | — | `0.68 -> 0.51`* (random marker sets of same size leave `0.69`*) |
| **Paper's exact rule** (`Psych 16 vs Rec 17`, 4-protein panel)* | `LogReg` | — | — | **0.78*** (`p <= 0.006`* vs shuffled) |
| **Top 2 of 607 by `p`** (`reproduce.py`; does not pick `FLNA`/`VTA1`) | `LogReg` | 0.851 | 0.807 | **0.490 ± 0.043** |
| **Top 2 of 607 by `p`** (`reproduce.py`) | `LogReg (unreg)` | 0.868 | 0.810 | **0.492 ± 0.050** |
| **Top 2 of 607 by `p`** (`reproduce.py`) | `LDA` / `LinearSVM` | 0.840 / 0.837 | 0.791 / 0.798 | **0.490 ± 0.046** / **0.489 ± 0.052** |
| **Top 2 of 607 by `p`** (`reproduce.py`) | `Random Forest` | 0.990 | 0.819 | **0.547 ± 0.075** |
| 500 random-label perms (**top 2 of 607 by `p`**, outside selection) | `LogReg` | median 0.868 | **median 0.830** (`IQR 0.799–0.858`) | `p = 0.493` vs published `0.831` |
| Unadjusted multi-protein nested 5-fold CV | `LogReg` | — | — | `DEP-filt`: 0.722 ± 0.072; `all-607`: 0.669 ± 0.062 |
| In-fold `Plt_z + RBC_z` residualized nested 5-fold CV | `LogReg` | — | — | `top-2`: **0.426 ± 0.053**; `DEP-filt`: **0.544 ± 0.082**; `all-607`: **0.543 ± 0.113** |
| `Psych (16) vs Rec (17)` top-4 nested CV | `LogReg` | — | — | All 607: **0.928 ± 0.003** -> Excl. 17 ANOVA: **0.562 ± 0.075** *(biased low; 17 removed on same people)* |
| `All PASC (34) vs Rec (17)` top-4 nested CV | `LogReg` | — | — | All 607: **0.911 ± 0.007** -> Excl. 17 ANOVA: **0.582 ± 0.049** *(biased low; 17 removed on same people)* |

### 4.1 Three-Class Decision Tree & Figure 4 Thresholds

In 5-fold cross-validation*, the three-class tree reaches **53%*** accuracy against `34%`* with shuffled labels (`p = 0.007`*), while psychiatric versus general Long COVID alone reaches **53%*** against `51%`* (`p = 0.40`*) — separating recovered controls from the rest. Across 500 stratified `40/11` splits (`reproduce.py`):

| Decision-tree configuration (`500` splits, `test = 11`) | Mean accuracy | Median (`IQR`) | Splits reaching `>= 9/11` (`81.8%`) |
|---|---:|---:|---:|
| Cross-validated `DT` (all 607, `max_depth = 3`) | **50.7%** | 54.5% (`45.5%–54.5%`) | **1.8%** |
| Cross-validated `DT` (all 607, unrestricted) | 51.0% | 54.5% (`45.5%–54.5%`) | 1.8% |
| Fixed pre-selected `SNCA + PKM + SORD` (`max_depth = 3`) | 70.6% | 72.7% (`63.6%–81.8%`) | 30.8% |
| Cross-validated `DT` (excluding 17 ANOVA proteins, `max_depth = 3`) | **38.8%** | 36.4% (`27.3%–45.5%`) | **0.0%** *(biased low; 17 removed on same people)* |

Figure 4 printed split thresholds vs. deposited and `log2` sample quartiles (`N = 51`; legend says *"based on the protein standardized intensity value of 838.4"*, so the exact scale is not told from the text; medians and interquartile ranges only):

| Protein | Printed threshold | Deposited median (`IQR`) | Position vs deposited quartiles | `log2` median (`IQR`) | Position vs `log2` quartiles |
|---|---:|---|---|---|----|
| `SNCA` | `838.4` | 1,011.53 (`614.46–1,178.39`) | Matches deposited scale (inside IQR) | 9.98 (`9.26–10.20`) | Far above `log2` IQR |
| **`PKM`** | **`6.3556`** | **63.94** (`56.13–76.62`) | **~10× below median (10× = 63.56 near median; likely misplaced decimal)** | **6.00** (`5.81–6.26`) | **Just above `log2` Q75** |
| `SORD` | `58.4462` | 56.25 (`51.99–63.52`) | Matches deposited scale (inside IQR) | 5.81 (`5.70–5.99`) | Far above `log2` IQR |

*Figures marked with an asterisk come from a separate independent re-derivation on the public files outside reproduce.py; all other figures are computed directly by reproduce.py.*
