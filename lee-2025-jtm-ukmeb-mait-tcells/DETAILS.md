# Lee, Lacerda, Kingdon, Nacul, Cliff et al. / UKMEB (2025, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` from `PMC12801500` JATS XML (`DOI 10.1186/s12967-025-07507-x`) and the supplementary workbook linked in the article's Data Availability statement. Zero raw donor or visit identifiers, zero small (`< 5`) demographic or four-visit cells, zero per-feature sample counts differing from cohort totals (`43` / `53`) by fewer than five, and zero individual anti-CMV ranges are printed.

## 1. Donor-Level Re-Analysis Across `137` Cytometry Features (`70` Main, `67` Supplementary)

Cohort totals: `N = 96` (`43` mild/moderate ME-MM, `53` severely affected ME-SA; zero healthy controls in the longitudinal dataset). Adjusting for age-bin midpoints and sex via normal-scores rank ordinary least squares (OLS) with Benjamini–Hochberg FDR at 5%:

- **Main family (`70` features):** `42` nominal Mann–Whitney U (`p < 0.05`); **`21 / 70`** survive Age+Sex rank BH-FDR 5% (`26 / 70` unadjusted MWU BH-FDR 5%; `15 / 70` Age+Sex linear OLS BH-FDR 5%).
- **All extracted features (`137` total):** **`27 / 137`** survive Age+Sex rank BH-FDR 5% (`29 / 137` MWU BH-FDR 5%; `21 / 137` linear OLS BH-FDR 5%).

Top surviving main-figure features (Age+Sex-adjusted normal-scores rank regression, `q_main < 0.05` and `q_all < 0.05`):

| Figure | Cytometry marker | Rank-biserial `r` (`SA` vs `MM`) | MWU `p` | Age+Sex rank `p` | `q` (Main `70`) | `q` (All `137`) |
|---|---|---:|---:|---:|---:|---:|
| `Fig 6c` | MAIT `TNF+ %` (PMA/ionomycin) | `+0.473` | `7.38e-5` | `2.07e-4` | **`0.0055`** | **`0.0073`** |
| `Fig 5d` | MAIT `PD-1+` MFI | `-0.421` | `4.41e-4` | `2.45e-4` | **`0.0055`** | **`0.0073`** |
| `Fig 3e` | `Prf+` DN MAIT `%` | `-0.448` | `1.74e-4` | `2.59e-4` | **`0.0055`** | **`0.0073`** |
| `Fig 1c` | `CD4+` MAIT `%` (`FUNCin_gm`) | `-0.443` | `2.04e-4` | `3.12e-4` | **`0.0055`** | **`0.0073`** |
| `Fig 7c` | MAIT `T-bet` MFI | `+0.425` | `4.17e-4` | `5.87e-4` | **`0.0082`** | **`0.0101`** |
| `Fig 5d` | NK (`CD56+`) `PD-1+` MFI | `-0.416` | `5.07e-4` | `8.72e-4` | **`0.0102`** | **`0.0133`** |
| `Fig 6a` | MAIT `CD69+ %` (PMA/ionomycin) | `+0.414` | `5.20e-4` | `1.21e-3` | **`0.0121`** | **`0.0165`** |
| `Fig 5c` | MAIT `CD38+CD69+ %` (ex vivo) | `+0.418` | `9.95e-4` | `2.91e-3` | **`0.0154`** | **`0.0234`** |
| `Fig 6d` | MAIT `IFN-γ+ %` (PMA/ionomycin) | `+0.358` | `2.65e-3` | `3.08e-3` | **`0.0154`** | **`0.0234`** |
| `Fig 6e` | MAIT `IFN-γ-TNF- %` | `-0.383` | `1.33e-3` | `2.94e-3` | **`0.0154`** | **`0.0234`** |
| `Fig 3e` | Total `Prf+` MAIT `%` | `-0.379` | `1.48e-3` | `2.45e-3` | **`0.0154`** | **`0.0234`** |
| `Fig 1b` | `CD8+` MAIT `%` (`FUNCin_gm`) | `+0.362` | `2.40e-3` | `2.90e-3` | **`0.0154`** | **`0.0234`** |
| `Fig 7b` | MAIT `T-bet+ %` | `+0.351` | `3.21e-3` | `7.09e-3` | **`0.0276`** | **`0.0374`** |
| `Fig 5c` | `CD8+ CD38+CD69+ %` | `+0.355` | `4.93e-3` | `6.38e-3` | **`0.0276`** | **`0.0364`** |

Nominal main-figure claims failing 5% BH-FDR across all 137 tests (`16` unadjusted MWU to `21` main-family / `23` all-137 Age+Sex rank):
- `CD8+ EM CD57-CD28-` (`Fig 2b`, `p_mwu = 0.013` -> `q_main_rk = 0.0505`, `q_all_rk = 0.072`), `CD8+ TEMRA CD57-CD28-` (`Fig 2b`, `q_all_rk = 0.204`), `CD4+ EM CD57-CD28-` (`q_all_rk = 0.123`).
- `CD8+ GrzB MFI` (`Fig 3b`, `q_all_rk = 0.124`), `CD8+ Prf MFI` (`Fig 3b`, `q_all_rk = 0.072`), `NK GrzB MFI` (`Fig 3a`, `q_all_rk = 0.175`), `MAIT PMA GrzB+` (`Fig 3c`, `q_all_rk = 0.138`).
- `HLA-DR+CD38+` on `CD4+` & `CD8+` (`Fig 5e`, `q_all_rk = 0.083`, `0.076`), ex vivo `CD69+` on `CD4+/CD8+/MAIT` (`Fig 5b`, `q_all_rk = 0.107, 0.072, 0.128`), `CD8+ IL-17+` (`Fig 6b`, `q_all_rk = 0.076`), `CD8+ IFN-γ+` (`Fig 6d`, `q_all_rk = 0.151`), `MAIT IFN-γ+TNF+` (`Fig 6e`, `q_all_rk = 0.182`).

## 2. Table 1 Sex Bug, Unadjusted BMI & Visit-Count Confounding

- **Table 1 Sex `P = 0.235`:** For Male/Female `8 / 35` (ME-MM) vs `12 / 41` (ME-SA), Pearson's uncorrected Chi-square statistic is **`0.2346`** (`p = 0.6282`; Yates `p = 0.8168`; Fisher exact `p = 0.8012`). Table 1 printed the Chi-square statistic (`0.235`) in the `P` column.
- **Unadjusted BMI gap & missing file:** Table 1 reports a `5.1–6.2 kg/m²` BMI gap (`p = 0.001`: Male `28.2` vs `22.0`, Female `25.2` vs `20.1 kg/m²`), yet BMI is completely absent from the deposited workbook. The Data Availability statement cites `"Additional File 14"`, while only 12 supplementary files are linked in the XML.
- **Unequal visit depth & home phlebotomy:** Severely affected donors were visited at home and contributed more repeated visits (`52.8%` had 5 visits in ME-SA vs `14.0%` in ME-MM, Fisher `p = 8.86e-5`; mean `3.83` vs `3.07` visits, Mann–Whitney `p = 0.0101`).

## 3. Longitudinal Pseudoreplication (`Fig 4` & `Fig 5a`) and Caption Contradiction

| Sheet & subset | Pair | Pooled visits (`Donors`) | Design effect | Pooled `p` | Donor-mean `p` | Within-donor LMM `p` |
|---|---|---:|---:|---:|---:|---:|
| `Fig 5a` (`All`) | `CD69+ MAIT vs NK` | `298` (`87`) | `2.02×` | `1.26e-44` | **`7.74e-13`** | `2.61e-94` |
| `Fig 5a` (`All`) | `CD69+ MAIT vs CD4+` | `298` (`87`) | `2.30×` | `5.84e-21` | **`8.17e-8`** | `2.72e-9` |
| `Fig 5a` (`All`) | `CD69+ MAIT vs CD8+` | `298` (`87`) | `2.22×` | `5.64e-37` | **`1.95e-12`** | `7.61e-59` |
| `Fig 4a` (`All`) | `CD57+CD28- CD8 vs GrzB+ CD8` | `335` (`96`) | `3.32×` | `7.13e-156` | **`4.88e-48`** | `1.56e-144` |
| `Fig 4a` (`All`) | `CD57+CD28- CD8 vs Prf+ CD8` | `335` (`96`) | `3.21×` | `1.76e-47` | **`3.21e-17`** | `1.51e-20` |
| `Fig 4d` (`All`) | `DN MAIT vs Prf+ MAIT` | `335` (`96`) | `2.26×` | `8.51e-14` | `1.17e-4` | `4.72e-123` |
| `Fig 4d` (`ME-MM`) | `DN MAIT vs Prf+ MAIT` | `132` (`43`) | `1.56×` | `6.64e-15` | `1.09e-3` | `5.31e-120` |
| **`Fig 4d` (`ME-SA`)** | **`DN MAIT vs Prf+ MAIT`** | `203` (`53`) | **`2.83×`** | `7.79e-4` | **`0.0862` (NS)** | `6.02e-29` |

`Fig 4` caption contradicts itself: sentence 1 cites *"the total sample set (n = 335) or by two clinical groups separately (n = 132 for ME-MM, n = 203 for ME-SA)"*, while sentence 4 states *"Each dot or triangle represents the average value across all the samples collected at different time points for individual study participants."*

## 4. Figure 8 Spreadsheet Mismatches & Strictly Nested 5-Fold Cross-Validation

- **`Fig 8b` column-paste error:** Column D (`CD8+ T cell ex vivo CD69+`) matches `Fig 5b` `CD4+ CD69+` identically for **`87 / 87`** donors (`0 / 87` match `CD8+ CD69+`).
- **`Fig 8f` ratio mismatch:** `Fig 8f` column C (`Ratio ACTIVATION / SENESCENCE in CD8+ T cells`) disagrees with `Fig 8b` column L for all **`87 / 87`** complete donors (`Fig 8f` CD8-only `AUC = 0.6995` vs `Fig 8b` `0.7141`; apparent product `AUC = 0.7843` vs recalculated `Fig 8b × Fig 8d` `0.7854`).
- **Strictly nested 5-fold cross-validation (`20` repeats, zero leakage, `N = 96`, in-fold median imputation, scaling, feature selection, and inner-fold `C` tuning):**
  - Full 70-feature main pool (L2 logistic): **`AUC = 0.7448 ± 0.0287`**.
  - In-fold Top-8 + L2 logistic: **`AUC = 0.7055 ± 0.0255`**.
  - In-fold Top-15 + L2 logistic: **`AUC = 0.7142 ± 0.0267`**.
  - Age + Sex alone: **`AUC = 0.4711 ± 0.0299`**.

## 5. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC12801500`:
- Multiplicity (*Methods*): *"Multiple testing corrections were not applied due to the interdependent nature of the variables quantified."*
- Controls, validation, medications, COVID-19 & stimulation (*Discussion*): *"a limitation of the study was that no healthy controls were included in the follow-up study... future larger scale studies should include training, test and independent validation cohorts for biomarker verification... it is possible that over-the-counter medications such as ibuprofen could affect immune responses... Another potential limitation was the slight sex ratio imbalance between the two clinical groups, due to the impact of the Covid-19 pandemic on participant recruitment and follow-up... In this study we used phorbol ester and calcium ionophores to test the maximal responsiveness of cells... more physiologically relevant stimuli such as viral antigens should be included."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):
- `ME-MM (43) vs ME-SA (53)`: `MDE80 d = 0.581 SD` (`0.895 SD` Bonferroni-70 main; `0.936 SD` Bonferroni-137 all).
- Donor-level correlation `|r|`: `N = 96` -> `0.283` (`ME-SA n = 53` -> `0.377`; `ME-MM n = 43` -> `0.416`).
