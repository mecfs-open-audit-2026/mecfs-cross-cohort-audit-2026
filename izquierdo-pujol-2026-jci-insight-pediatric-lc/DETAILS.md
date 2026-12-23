# Izquierdo-Pujol et al. (2026, *JCI Insight*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from *JCI Insight* `jci.insight.201111.sdval.xlsx` (30 sheets) and `PMC13134710` JATS XML (`DOI: 10.1172/jci.insight.201111`). Zero raw participant IDs, zero individual min–max ranges, zero `"0 of N"` personal attributes, zero `< 5` demographic cells or complements, and zero side-by-side totals with delta `< 5` are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC13134710`) discloses or claims | Independent verification on public files | Assessment |
|---|---|---|---|
| Abstract vs. Table 1 control group | Abstract describes 18 controls *"at 3 months after acute infection"*; Discussion notes 72.2% vs 16.2% vaccination gap and uninfected controls | `10 / 18` (`55.6%`) controls never infected (`Fisher p = 4.91e-10`); `13 / 18` (`72.2%`) vs `16 / 99` (`16.2%`) vaccinated (`OR = 0.074, p = 4.29e-6`); infection-to-draw `41.4` vs `23.5 wk`; last exposure `11.6` vs `20.3 wk` (`p = 0.0011`) | Abstract contradicts Table 1; major exposure & vaccination confounding |
| Exposure-count regression adjustment | Adjusts for `"SARS-CoV-2 antigen exposure"` coded as `1` vs `2` exposures | Exposure-count proportions are virtually identical across groups (`Fisher p = 1.0000`) | Conflates mRNA vaccination with natural infection |
| Antibodies (`Figure 5A–I`, `Supp.Fig.4C–E`) | Lower anti-RBD IgG alongside unchanged anti-S2 IgG interpreted as impaired humoral immunity | `RBD IgG` `p = 8.28e-4`, `S2 IgG` `p = 0.751`; fewer than 5 controls had detectable `N IgG`; `< 17 wk` check (`p = 4.79e-4`) matches on recency of last exposure, still comparing vaccinated uninfected controls | Consistent with prefusion mRNA spike vaccination vs mild pediatric infection + endemic-CoV S2 cross-reactivity |
| `Supp.Fig.8` infected-only controls (`n = 5`) | Stratified check for 3 markers | B-cell `Cluster 15` goes to **`p = 1.0000`** (`d = +0.14`); fair credit: `CCR6 MFI CD56bright NK` (`p = 0.0175`, `AUC = 0.809`) and `Cluster 19` (`p = 0.00054`, `d = -2.01`) stay nominally altered | `Cluster 15` driven by uninfected controls; `NK CCR6` & `Cluster 19` remain open at `n = 5` |
| Random Forest (`79.3%` accuracy) | Tuned for class imbalance; 9 features chosen from full-dataset importance, refitted and scored by OOB error | Class-imbalance tuning implies high control specificity (`~90%+`) and `~85%` balanced accuracy (not majority-class collapse), **but** full-dataset post-selection OOB leaks labels, AUC/BalAcc/Sens/Spec omitted, and `8 / 9` features lack individual rows in `sdval.xlsx` | Post-selection leakage, missing metrics/features, and vaccination confounding |

## 2. Timing & Antibody Comparisons (`Supp.Fig.4` & `Figure 5A–I`, Medians & IQRs Only)

| Sheet / biomarker | Long COVID median (`IQR`) | Controls median (`IQR`) | Two-sided Mann-Whitney `p` |
|---|---|---|---:|
| `Supp.Fig.4A` Weeks from last exposure | 20.3 (`13.9–34.6`) | **11.6 (`8.5–16.1`)** | **`1.14e-03`** |
| `Figure 5A–I` `RBD IgG` | 0.994 (`0.699–1.719`) | 2.257 (`1.892–2.490`) | **`8.28e-04`** |
| `Figure 5A–I` `RBD IgA` | 1.420 (`0.975–1.814`) | 1.801 (`1.399–2.082`) | `3.72e-02` |
| `Figure 5A–I` `S2 IgG` | 2.204 (`1.894–2.539`) | 2.105 (`1.865–2.508`) | `0.7506` |
| `Figure 5A–I` `S2 IgA` | 1.159 (`0.865–1.504`) | 1.098 (`0.939–1.586`) | `0.8035` |
| `Supp.Fig.4C` (`< 17 wk`) `RBD IgG` | 0.720 | 2.268 | `4.79e-04` |
| `Supp.Fig.4E` (`< 17 wk`) Neutralization | 2.605 | 3.235 | `6.04e-03` |

In `Figure 5A–I`, fewer than 5 controls had detectable anti-nucleocapsid (`N IgG > 0.1`), consistent with the majority of controls having no prior SARS-CoV-2 infection.

## 3. `Supp.Fig.8`: Long COVID vs. Infected-Only (`n = 5`) and Uninfected (`n = 10`) Controls

| `Supp.Fig.8` biomarker | LC median | Infected Ctrl (`n = 5`) median | Uninfected Ctrl (`n = 10`) median | LC vs All Ctrl (`MW p`) | **LC vs Infected ONLY** (`MW p`, `Bonf ×3`, `d`) | Inf vs Uninf Ctrl (`MW p`) |
|---|---:|---:|---:|---:|---|---:|
| **B-cell `Cluster 15`** | 2.574% | 2.432% | 1.159% | `0.0225` | **`1.0000`** (`Bonf 1.000`, `d = +0.14`) | `0.0280` |
| **`CCR6 MFI CD56bright NK`** | -0.077 | -0.290 | -0.415 | `1.39e-06` | **`0.0175`** (`Bonf 0.0526`, `d = +0.93`) | `0.0400` |
| **B-cell `Cluster 19`** | 1.676% | 3.025% | 1.917% | `0.0107` | **`0.00054`** (`Bonf 0.0016`, `d = -2.01`) | `0.0127` |

Single-feature `CCR6 MFI CD56bright NK` ROC-AUC drops from **0.934** against uninfected controls to **0.809** against the 5 infected controls.

## 4. Leakage-Free Repeated Stratified 5-Fold CV (`10` Repeats) on Deposited `Fig. 1–4` Panels

Because `Figures 1F`, `2F`, `3F`, and `4D` deposit group fold-change heatmaps rather than individual-level rows, 8 of the 9 random-forest features are absent at the participant level from `sdval.xlsx`. Repeated stratified 5-fold CV (10 repeats) on complete-case deposited panels (still unadjusted for vaccination/infection confounding):

| Deposited individual-level panel (`sdval.xlsx`) | Balanced Random Forest (`BalAcc` / `ROC-AUC` / `PR-AUC`) | Balanced Logistic Regression (`BalAcc` / `ROC-AUC` / `PR-AUC`) |
|---|---|---|
| `Fig. 1` Myeloid (`10` features) | `0.639` / `0.793` / `0.951` | `0.655` / `0.758` / `0.949` |
| `Fig. 1 + 2` Myeloid + NK (`16` features) | `0.616` / `0.757` / `0.946` | `0.678` / `0.773` / `0.952` |
| `Fig. 3` T-cells (`27` features) | `0.594` / `0.748` / `0.951` | `0.625` / `0.691` / `0.936` |
| `Fig. 4` B-cells (`14` features) | `0.662` / `0.811` / `0.959` | `0.745` / `0.802` / `0.952` |

## 5. Exact Two-Sample `MDE80` Statistical Power Bounds (`80%` Power, Cohen's `d`)

- Full cohort `LC (99) vs Controls (18)`: **0.72 SD** (`alpha = 0.05`) / **1.06 SD** (`Bonf-35`).
- `Supp.Fig.8` `LC (85) vs Infected Controls (5)`: **1.30 SD** (`alpha = 0.05`) / **1.91 SD** (`Bonf-35`).
- `Supp. Table 10` `Infected Controls (8) vs Uninfected Controls (10)`: **1.42 SD** (`alpha = 0.05`) / **2.28 SD** (`Bonf-35`).
