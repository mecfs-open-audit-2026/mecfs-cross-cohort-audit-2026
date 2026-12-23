# Izquierdo-Pujol et al. (2026, *JCI Insight*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every workbook figure and Abstract check below is recomputed live by `reproduce.py` from *JCI Insight* `jci.insight.201111.sdval.xlsx` (30 sheets) and `PMC13134710` JATS XML (`DOI: 10.1172/jci.insight.201111`). Because Table 1 is embedded as an image inside the open-access XML, Table 1 aggregate counts were transcribed by hand from that image. To protect privacy in a pediatric cohort, no raw participant IDs, individual min–max ranges, `< 5` cells or counts yielding `< 5` by subtraction, small odd-subgroup medians, or cross-sheet row alignments are performed or printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC13134710`) discloses or claims | Independent verification on public files | Assessment |
|---|---|---|---|
| Abstract vs. Methods & Table 1 control group | Abstract describes 18 controls *"at 3 months after acute infection"*; Methods describe controls *"who had previously been diagnosed or not with SARS-CoV-2 infection"*; Discussion names *"the relatively small size and imbalanced control group"* as a key limitation and notes vaccination and timing differences | Hand-transcribed Table 1 counts confirm more than half of controls were never infected (`Fisher p = 4.91e-10`), `72.2%` vs `16.2%` received a full vaccine regimen prior to sampling (`OR = 0.074, p = 4.29e-6`), infection-to-draw median was `41.4` vs `23.5 wk`, and last exposure was `11.6` vs `20.3 wk` (`p = 0.0011`) | Abstract conflicts with Table 1; major exposure, vaccination, and timing confounding (partly disclosed in Discussion) |
| Regression covariate adjustment | Methods state *"linear regression models adjusted for SARS-CoV-2 antigen exposure, sex, and age as covariates"* | Grouping full vaccine regimen and natural infection into a shared exposure-count covariate cannot separate vaccination from prior infection | Vaccination and infection remain entangled in adjusted models |
| Antibodies (`Figure 5A–I`, `Supp.Fig.4C–E`) | Lower anti-RBD IgG alongside unchanged anti-S2 IgG interpreted as impaired humoral immunity | `RBD IgG` `p = 8.28e-4`, `RBD IgA` `p = 0.037`, `S2 IgG` `p = 0.751`, `S2 IgA` `p = 0.804`; `< 17 wk` check (`p = 4.79e-4`) matches on recency of last exposure only | Consistent with full vaccine regimen in controls vs mild pediatric infection + seasonal-CoV S2 cross-reactivity |
| `Supp.Fig.8` infected-control subgroup | Results report comparing infected vs uninfected controls (*"showed significant differences only in B cell clusters 15 and 19"*) | Against the few infected controls in `Supp.Fig.8`, B-cell `Cluster 15` goes to **`p = 1.0000`** (`d = +0.14`); fair credit: `CCR6 MFI CD56bright NK` (`p = 0.0175`, `AUC = 0.809`) and `Cluster 19` (`p = 0.00054`, `d = -2.01`) stay nominally altered | `Cluster 15` is not seen against the infected-control subgroup; `NK CCR6` & `Cluster 19` remain open |
| Random Forest (`79.3%` accuracy) | Tuned for class imbalance; Methods state models were *"refitted using only the selected markers … compared based on their out-of-bag estimate of error rate"* | Class-imbalance tuning implies high control specificity (not majority-class collapse), **but** features were chosen on all data before the out-of-bag estimate (which can flatter it), AUC/BalAcc/Sens/Spec were omitted, and `8 / 9` features lack individual rows in `sdval.xlsx` | Pre-OOB feature selection on full data, missing metrics/features, and vaccination confounding |

## 2. Timing & Antibody Comparisons (`Supp.Fig.4` & `Figure 5A–I`, Larger-Group Medians & IQRs)

Workbook IQRs below use standard linear interpolation on `sdval.xlsx` and differ in the first decimal from the two timing IQRs printed in the article text.

| Sheet / biomarker | Long COVID median (`IQR`) | Controls median (`IQR`) | Two-sided Mann-Whitney `p` |
|---|---|---|---:|
| `Supp.Fig.4A` Weeks from last exposure | 20.3 (`13.9–34.6`) | **11.6 (`8.5–16.1`)** | **`1.14e-03`** |
| `Figure 5A–I` `RBD IgG` | 0.994 (`0.699–1.719`) | 2.257 (`1.892–2.490`) | **`8.28e-04`** |
| `Figure 5A–I` `RBD IgA` | 1.420 (`0.975–1.814`) | 1.801 (`1.399–2.082`) | `3.72e-02` |
| `Figure 5A–I` `S2 IgG` | 2.204 (`1.894–2.539`) | 2.105 (`1.865–2.508`) | `0.7506` |
| `Figure 5A–I` `S2 IgA` | 1.159 (`0.865–1.504`) | 1.098 (`0.939–1.586`) | `0.8035` |
| `Supp.Fig.4C` (`< 17 wk`) `RBD IgG` | 0.720 | 2.268 | `4.79e-04` |
| `Supp.Fig.4E` (`< 17 wk`) Neutralization | 2.605 | 3.235 | `6.04e-03` |

## 3. `Supp.Fig.8`: Long COVID vs. Infected-Control and Uninfected-Control Subgroups

To avoid exposing individual-child values or derivable small counts in this pediatric cohort, subgroup sizes and small odd-subgroup medians are omitted; test statistics are computed directly on the deposited `Supp.Fig.8` columns.

| `Supp.Fig.8` biomarker | Long COVID `IQR` | LC vs All Ctrl (`MW p`) | **LC vs Infected ONLY** (`MW p`, `Bonf ×3`, `d`) | LC vs Uninfected (`MW p`) | Inf vs Uninf Ctrl (`MW p`) |
|---|---:|---:|---|---:|---:|
| **B-cell `Cluster 15`** | 1.528%–3.830% | `0.0225` | **`1.0000`** (`Bonf 1.000`, `d = +0.14`) | `0.0041` | `0.0280` |
| **`CCR6 MFI CD56bright NK`** | -0.197 to +0.007 | `1.39e-06` | **`0.0175`** (`Bonf 0.0526`, `d = +0.93`) | `7.87e-06` | `0.0400` |
| **B-cell `Cluster 19`** | 1.228%–2.272% | `0.0107` | **`0.00054`** (`Bonf 0.0016`, `d = -2.01`) | `0.2781` | `0.0127` |

Single-feature `CCR6 MFI CD56bright NK` ROC-AUC drops from **0.934** against the uninfected-control subgroup to **0.809** against the infected-control subgroup.

## 4. Random-Forest Feature Availability in `sdval.xlsx`

Because `Figures 1F`, `2F`, `3F`, and `4D` deposit group summary fold-change heatmaps rather than individual-level rows, 8 of the 9 random-forest features are absent at the participant level from `sdval.xlsx`, preventing direct out-of-fold refitting of the published 9-feature model. Because separate workbook sheets carry no participant IDs, no cross-sheet row alignment is performed.

## 5. Statistical Power (`MDE80`, 80% Power, Two-Sided Cohen's `d`)

- Full cohort `LC (99) vs Controls (18)`: **0.72 SD** (`alpha = 0.05`) / **1.06 SD** (`Bonf-35`).
- Stratified control subgroups (`Supp.Fig.8` infected-control comparison and `Supp. Table 10` infected-versus-uninfected control comparison) are very small and only have 80% power for very large effects, so null results in those stratified checks do not exclude moderate differences.
