# Detailed Verification Notes: Moustardas et al. (*Nature Communications*, 2026)

This document records the complete numerical tables recomputed live by
[reproduce.py](reproduce.py) from the Springer Nature Source Data container
`41467_2026_74858_MOESM4_ESM.zip` (372 KB) for Moustardas et al., *Nature
Communications* (Jul 8, 2026; `PMC13346420`, DOI `10.1038/s41467-026-74858-4`,
N = 132: 100 POS vs 32 controls; 6 minors < 18 yr across both groups). Zero
participant IDs or small-cell (< 5) minor splits are printed. Research use
only; not clinical advice.

---

## 1. Clinical Endpoints (`All_clinical_measurements.csv`, 34 Measures)

Bilateral Right/Left columns were averaged per participant to obtain 34 unique
participant-level clinical parameters. Ordinary least squares used HC3 standard
errors whenever Levene's test gave `p <= 0.05` (matching the paper's stated
Methods). BH-FDR is computed across all 34 clinical endpoints: 3 pass
age-adjusted BH-FDR < 0.05 (`Mature DCs`, `Nerve Density`, `Ocular Alignment
(Near)`), and 2 pass Mann-Whitney BH-FDR < 0.05 (`Mature DCs`, `Nerve
Density`).

### Top 12 Clinical Endpoints by Age-Adjusted p-Value

| Clinical parameter | Cohen's d | Age r | Age-adj p | BH-FDR (34, age-adj) | Mann-Whitney p | BH-FDR (34, MWU) |
|---|---:|---:|---:|---:|---:|---:|
| `Mature DCs` | +0.800 | -0.094 | 1.47e-08 | <0.0001 | 2.70e-06 | 0.0001 |
| `Nerve Density` | -0.833 | -0.031 | 1.19e-04 | 0.0020 | 5.76e-04 | 0.0098 |
| `Ocular Alignment (Near)` | +0.439 | -0.001 | 6.96e-04 | 0.0079 | 0.0194 | 0.1327 |
| `Constricted Pupil Size` | +0.471 | -0.585 | 9.54e-03 | 0.0797 | 0.0148 | 0.1327 |
| `Time to Minimum Pupil Size` | +0.597 | -0.259 | 0.0130 | 0.0797 | 0.0375 | 0.1431 |
| `Fusional Reserve (Near)` | -0.504 | -0.029 | 0.0141 | 0.0797 | 0.0322 | 0.1431 |
| `Pupil 50% Dilation Velocity` | +0.466 | -0.477 | 0.0168 | 0.0814 | 0.0426 | 0.1431 |
| `Single Eye Acuity - Far - NC` | +0.414 | +0.291 | 0.0225 | 0.0955 | 0.0555 | 0.1573 |
| `Pupil Size` | +0.467 | -0.638 | 0.0259 | 0.0978 | 0.0459 | 0.1431 |
| `Binocular Acuity - Far - NC` | +0.345 | +0.218 | 0.0641 | 0.1841 | 0.1294 | 0.2932 |
| `Esthesiometry` | -0.375 | -0.052 | 0.0677 | 0.1841 | 0.0824 | 0.2155 |
| `Binocular Acuity - Near - NC` | +0.275 | +0.461 | 0.0693 | 0.1841 | 0.1961 | 0.3509 |

### Ceiling-Effect Variance-Ratio & Exact Permutation Audit (`10,000` Permutations)

| Parameter | Variance ratio (POS / CO) | CO at ceiling | POS at ceiling | Student t p | Welch t p | Levene p | MWU p | Exact 10k perm p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Esthesiometry` | 22.86x | 87.1% | 73.7% | 0.0708 | 2.58e-03 | 0.0708 | 0.0824 | 0.0760 |
| `Binocular Acuity - Near - BC` | 15.19x | 96.9% | 83.0% | 0.0834 | 5.18e-03 | 0.0834 | 0.0463 | 0.0859 |
| `Mature DCs` | 8.26x | — | — | 0.0002 | 1.87e-08 | 0.0060 | 2.70e-06 | 0.0006 |
| `Nerve Density` | 0.55x | — | — | 0.0001 | 1.52e-03 | 0.1270 | 5.76e-04 | 0.0003 |

---

## 2. Tear Proteomics Global Load Shift and Schirmer Confounding (`177` of `768` Olink Assays)

- **Directionality:** `158 of 177` (89.3%) deposited `p < 0.05` tear proteins
  are higher in POS vs `19` (10.7%) lower.
- **Sample-level median NPX:** POS mean `-0.0029` vs CO mean `-0.3131`
  (`+0.3102` NPX shift; Welch `p = 0.0140`, Mann-Whitney `p = 0.0031`).
- **Correlation with tear wetness & age:** Sample median NPX correlates
  inversely with Schirmer wetness (`Spearman rho = -0.325, p = 1.62e-4`) and
  not with age (`rho = -0.018, p = 0.836`).
- **Proteins passing BH-FDR < 0.05 (out of 768 Olink assays, padding the 591
  omitted non-significant assays with `p = 1.0`):** Age-adjusted `0`,
  Age + Schirmer `0`, Age + leave-one-out median NPX global load `0`,
  unadjusted Mann-Whitney `1` (`ITGB6`, `p = 3.18e-5`, `FDR768 = 0.024`).

| Protein | Role in paper | Raw log2FC | Age-adj p (FDR768) | Age + GlobalLoad beta | Age + GlobalLoad p (FDR768) |
|---|---|---:|---:|---:|---:|
| `ITGB6` | Top 5 FDR | +0.639 | 1.41e-04 (0.070) | +0.310 | 0.0056 (1.000) |
| `NFASC` | Top 5 FDR | +0.210 | 1.82e-04 (0.070) | +0.153 | 0.0095 (1.000) |
| `CKMT1A_CKMT1B` | Top 5 FDR | +0.719 | 5.49e-04 (0.105) | +0.290 | 0.0250 (1.000) |
| `CCN2` | Top 5 FDR + Model 10 | +0.241 | 3.15e-03 (0.150) | +0.177 | 0.0275 (1.000) |
| `TPSAB1` | Top 5 FDR | +1.473 | 4.00e-03 (0.150) | +1.031 | 0.0381 (1.000) |
| `FCRL2` | Model 10 (non-FDR) | +0.537 | 6.10e-03 (0.150) | +0.324 | 0.0756 (1.000) |
| `TRIM5` | Model 10 (non-FDR) | +0.362 | 0.0159 (0.193) | +0.114 | 0.3331 (1.000) |
| `BMP4` | Model 10 (non-FDR) | -0.381 | 0.0844 (0.415) | -0.460 | 0.0354 (1.000) |
| `VCAN` | Model 10 (non-FDR) | -0.271 | 0.0961 (0.453) | -0.394 | 0.0146 (1.000) |
| `PLA2G10` | Model 10 (non-FDR) | -0.246 | 0.1033 (0.474) | -0.405 | 0.0111 (1.000) |
| `LAIR1` | Highlighted | +0.741 | 2.31e-03 (0.150) | +0.170 | 0.1223 (1.000) |
| `HSP90B1` | Highlighted | -0.758 | 9.65e-03 (0.163) | -0.770 | 0.0124 (1.000) |
| `JUN` | Pupil link | +0.303 | 0.0548 (0.327) | +0.007 | 0.9491 (1.000) |
| `ANGPTL2` | DC link | +0.295 | 0.0746 (0.392) | +0.139 | 0.4111 (1.000) |
| `SKAP2` | DC link | +0.505 | 0.1017 (0.473) | -0.028 | 0.9053 (1.000) |
| `DAPP1` | DC link | +0.246 | 0.1883 (0.817) | -0.121 | 0.3645 (1.000) |
| `CD4` | T-cell link | +0.358 | 5.67e-03 (0.150) | +0.099 | 0.2463 (1.000) |

### Figure 3d Protein–Clinical Correlations (Pooled vs Within-POS vs Partial [Group + Age + Global Load])

| Pair | Pooled Pearson r (p) | Within-POS r (p) | Partial r (Group + Age + Load, p) |
|---|---:|---:|---:|
| `JUN` vs `Pupil Size` | +0.404 (2.32e-06) | +0.273 (6.91e-03) | +0.203 (0.0217) |
| `JUN` vs `Constricted Pupil Size` | +0.386 (7.00e-06) | +0.278 (5.77e-03) | +0.202 (0.0224) |
| `ANGPTL2` vs `Immature DCs` | +0.374 (1.24e-05) | +0.428 (9.76e-06) | +0.374 (1.29e-05) |
| `DAPP1` vs `Immature DCs` | +0.339 (8.64e-05) | +0.322 (1.17e-03) | +0.320 (2.19e-04) |
| `SKAP2` vs `Mature DCs` | +0.342 (7.46e-05) | +0.324 (1.09e-03) | +0.318 (2.41e-04) |

---

## 3. Diagnostic Model Leakage Audit (`20 x 5` Repeated Stratified CV, `N = 132`)

| Model evaluation | Feature pool | Mean ROC-AUC (SD) | Mean PR-AUC | Interpretation |
|---|---:|---:|---:|---|
| Published 5-clinical formula (apparent, Table S3) | 5 | 0.8534 (—) | 0.9488 | In-sample on full-dataset selected features |
| Published 10-param formula (apparent, Table S3) | 10 | 0.9509 (—) | 0.9834 | In-sample on full-dataset selected features |
| Fixed 5-clinical post-selection 5-fold CV | 5 | 0.8213 (0.0097) | 0.9339 | Reproduces post-selection CV (paper: 0.77) |
| Fixed 10-param post-selection 5-fold CV | 10 | 0.8928 (0.0156) | 0.9611 | Reproduces post-selection CV (paper: 0.91) |
| Single feature: `Mature DCs` alone (5-fold CV) | 1 | 0.7512 (0.0080) | 0.9065 | Matches or beats multi-feature nested CV |
| Leakage-free nested CV: all 34 clinical (L1) | 34 | 0.7475 (0.0266) | 0.8907 | Out-of-fold clinical accuracy |
| Leakage-free nested CV: all 34 clinical (L2) | 34 | 0.7753 (0.0144) | 0.9085 | Out-of-fold clinical accuracy (ridge) |
| Nested CV: 34 clinical + 177 pre-screened proteins (L1) | 211 | 0.7416 (0.0233) | 0.8871 | Upper bound (proteins pre-screened p < 0.05); zero gain |
| Nested CV: 177 pre-screened proteins only (L1) | 177 | 0.6927 (0.0318) | 0.8664 | Optimistic upper bound on pre-screened pool |
| Nested CV: 34 clinical + simulated 768 Olink pool (L1) | 802 | 0.6201 (0.0483) | 0.8270 | Adding 591 simulated null assays drops L1 AUC |
