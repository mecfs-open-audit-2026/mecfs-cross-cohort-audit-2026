# Detailed Verification Notes: Moustardas et al. (*Nature Communications*, 2026)

This document records the complete numerical tables recomputed live by
[reproduce.py](reproduce.py) from the Springer Nature Source Data container
`41467_2026_74858_MOESM4_ESM.zip` (372 KB) for Moustardas et al., *Nature
Communications* (Jul 8, 2026; `PMC13346420`, DOI `10.1038/s41467-026-74858-4`,
N = 132: 100 POS vs 32 controls). The paper also cites a Figshare deposit
(`10.6084/m9.figshare.30245398`) described as clinical and proteomic data. Zero
participant IDs, minor counts, or small-cell (< 5) control percentages are
printed or stored. Research use only; not clinical advice.

---

## 1. Clinical Endpoints (`All_clinical_measurements.csv`, 34 Measures)

Bilateral Right/Left columns were averaged per participant to obtain 34 unique
participant-level clinical parameters. Ordinary least squares used HC3 standard
errors whenever median-centered Levene's test gave p <= 0.05. BH-FDR across all
34 clinical endpoints: 3 pass age-adjusted BH-FDR < 0.05 (`Mature DCs`, `Nerve
Density`, `Ocular Alignment (Near)`), and 2 pass Mann-Whitney BH-FDR < 0.05
(`Mature DCs`, `Nerve Density`).

For the four highlighted pupil measures (`Constricted Pupil Size`, `Time to
Minimum Pupil Size`, `Pupil 50% Dilation Velocity`, `Pupil Size`), Figure 2's
legend explicitly states that its p-values are unadjusted. All four pass BH-FDR
within the seven pupil measures alone (0.0391 to 0.0453), and a joint
permutation test for four or more nominal hits gives p = 0.0045; across all 34
clinical endpoints they narrowly miss 5% BH-FDR (0.0797 to 0.0978 age-adjusted;
0.054 to 0.080 using the paper's p-values), where power for effects of this
size is low.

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

### Ceiling-Effect Variance-Ratio & 10,000-Label Permutation Audit

Because most controls score at the instrument limit on `Esthesiometry` and
`Binocular Acuity - Near - BC` (producing 15x to 23x variance ratios), these
two results depend on the test chosen: median-centered Levene and equal-variance
difference permutations sit at p = 0.071–0.086, whereas mean-centered Levene
(matching the paper's 0.0016 and 0.0006), unequal-variance Welch permutations
(p = 0.012 and 0.029; 0.009 and 0.027 in independent checks), and 34-test
BH-FDR using the paper's p-values (0.019 and 0.032) are below 0.05.

| Parameter | Variance ratio (POS / CO) | Control limit note | Student t p | Welch t p | Levene med / mean p | MWU p | Perm10k diff / Welch p |
|---|---:|---|---:|---:|---:|---:|---:|
| `Esthesiometry` | 22.86x | Most controls at limit | 0.0708 | 2.58e-03 | 0.0708 / 0.0016 | 0.0824 | 0.0760 / 0.0118 |
| `Binocular Acuity - Near - BC` | 15.19x | Most controls at limit | 0.0834 | 5.18e-03 | 0.0834 / 0.0006 | 0.0463 | 0.0859 / 0.0288 |
| `Mature DCs` | 8.26x | — | 0.0002 | 1.87e-08 | 0.0060 / 0.0005 | 2.70e-06 | 0.0006 / 0.0001 |
| `Nerve Density` | 0.55x | — | 0.0001 | 1.52e-03 | 0.1270 / 0.0937 | 5.76e-04 | 0.0003 / 0.0014 |

---

## 2. Tear Proteomics Shared Shift (`177` Deposited of `768` Olink Assays)

- **Directionality:** 158 of 177 (89.3%) deposited p < 0.05 tear proteins are
  higher in POS vs 19 (10.7%) lower.
- **Median of the 177 deposited proteins (not total tear protein or a full-panel
  median):** POS mean -0.0029 vs CO mean -0.3131 (+0.3102 NPX shift; Welch
  p = 0.0140, Mann-Whitney p = 0.0031).
- **Relation to Schirmer wetness and age:** The median of the 177 deposited
  proteins correlates inversely with Schirmer wetness (Spearman rho = -0.325,
  p = 1.62e-4) and not with age (rho = -0.018, p = 0.836). Schirmer wetness
  itself did not differ clearly between groups (age-adjusted p = 0.2030).
- **Effect-size shrinkage (primary diagnostic):** Adjusting each protein for
  the leave-one-out median of the 177 deposited proteins shrinks the median
  absolute group difference by 78.9% (versus ~0% for random covariates matched
  in group correlation), whereas adjusting for Schirmer wetness removes only
  12.2%–14.8%. Because the covariate is the median of 177 proteins deposited
  specifically for differing between groups, these files cannot distinguish a
  technical elution/concentration shift from a biological shared shift.
- **Why the 0/768 FDR count is not informative by itself:** Padding the 591
  omitted non-significant assays with p = 1.0 yields 0 of 768 passing BH-FDR
  < 0.05 under Age-adjusted alone (0), Age + Schirmer (0), and Age + Median-177
  (0), and 1 under unadjusted Mann-Whitney (`ITGB6`, p = 3.18e-5, FDR768 =
  0.024). Because age adjustment alone already leaves 0 of 768 and a random
  covariate with the same group correlation also leaves 0 in 79% of runs, the
  informative finding is the ~78%–79% effect-size shrinkage rather than the
  zero threshold count.
- **Source Data vs Supplementary Table 2:** The five reported proteins could
  not be regenerated from the deposited Source Data, whose control-group means
  differ from Supplementary Table 2; the reason cannot be determined from the
  files.
- **Western-blot validation:** Samples were chosen using the 10-feature model's
  threshold; the blots were normalized to total protein and all three tested
  proteins were nominally higher in cases (p = 0.04–0.05, 7 cases vs 6
  controls).

| Protein | Role in paper | Raw log2FC | Age-adj p (FDR768) | Age + Median177 beta | Age + Median177 p (FDR768) |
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

### Figure 3d Protein–Clinical Correlations (Pooled vs Within-POS vs Partial [Group + Age + Median177])

| Pair | Pooled Pearson r (p) | Within-POS r (p) | Partial r (Group + Age + Median177, p) |
|---|---:|---:|---:|
| `JUN` vs `Pupil Size` | +0.404 (2.32e-06) | +0.273 (6.91e-03) | +0.203 (0.0217) |
| `JUN` vs `Constricted Pupil Size` | +0.386 (7.00e-06) | +0.278 (5.77e-03) | +0.202 (0.0224) |
| `ANGPTL2` vs `Immature DCs` | +0.374 (1.24e-05) | +0.428 (9.76e-06) | +0.374 (1.29e-05) |
| `DAPP1` vs `Immature DCs` | +0.339 (8.64e-05) | +0.322 (1.17e-03) | +0.320 (2.19e-04) |
| `SKAP2` vs `Mature DCs` | +0.342 (7.46e-05) | +0.324 (1.09e-03) | +0.318 (2.41e-04) |

---

## 3. Diagnostic Model Selection-Leakage Audit (`20 x 5` Repeated Stratified CV, `N = 132`)

The paper's 0.91 headline is a cross-validated ROC-AUC (called "accuracy" in
the abstract; Results, Fig. 3f, Table S3). Rebuilding the selection procedure
inside folds across 200 fold assignments shows the score is inflated by about
0.14–0.15, giving at most about 0.74–0.75 with selection inside folds (0.738
and 0.748 across two derivations, matching our script's L1 nested CV on 34
clinical plus 177 pre-screened proteins at 0.7416, SD 0.0233, against 0.88–0.90
when features are selected on everyone first). Even this may be optimistic
because the 177 deposited proteins were pre-selected on everyone. Proteins add
nothing shown over clinical measures chosen the same way (difference -0.001,
-0.075 to 0.072), and comparing the inside-fold multi-omic AUC against `Mature
DCs` alone (0.7512) gives difference -0.01 (95% CI -0.10 to +0.07). A
clinical-only model with selection inside folds gives about 0.75–0.78 (0.7753
in our L2 ridge nested CV; 0.749–0.776 across inside-fold stepwise derivations).

The final row adds 591 independent Gaussian null variables to approximate the
un-deposited Olink pool (`0.6201`); simulation cannot restore the actual
measured proteins, and the size of any further drop depends strongly on the
model and correlation structure (e.g., correlated null proteins with stepwise
selection give `0.711`).

| Model evaluation | Feature pool | Mean ROC-AUC (SD) | Mean PR-AUC | Interpretation |
|---|---:|---:|---:|---|
| Published 5-clinical formula (apparent, Table S3) | 5 | 0.8534 (—) | 0.9488 | In-sample on full-dataset selected features |
| Published 10-param formula (apparent, Table S3) | 10 | 0.9509 (—) | 0.9834 | In-sample on full-dataset selected features |
| Fixed 5-clinical post-selection 5-fold CV | 5 | 0.8213 (0.0097) | 0.9339 | Post-selection CV (paper clinical-only: 0.77) |
| Fixed 10-param post-selection 5-fold CV | 10 | 0.8928 (0.0156) | 0.9611 | Reproduces post-selection CV (paper: 0.91) |
| Single feature: `Mature DCs` alone (5-fold CV) | 1 | 0.7512 (0.0080) | 0.9065 | No clear gain over this feature (-0.01 [-0.10, +0.07]) |
| Inside-fold nested CV: all 34 clinical (L1) | 34 | 0.7475 (0.0266) | 0.8907 | Out-of-fold clinical model (L1) |
| Inside-fold nested CV: all 34 clinical (L2) | 34 | 0.7753 (0.0144) | 0.9085 | Clinical-only inside-fold CV (~0.75–0.78 across derivations) |
| Inside-fold nested CV: 34 clinical + 177 pre-screened proteins (L1) | 211 | 0.7416 (0.0233) | 0.8871 | At most ~0.74–0.75 inside folds (177 proteins pre-selected; diff vs clinical -0.001) |
| Inside-fold nested CV: 177 pre-screened proteins only (L1) | 177 | 0.6927 (0.0318) | 0.8664 | Pre-screened proteins alone |
| Sensitivity simulation: 34 clinical + 591 independent null features (L1) | 802 | 0.6201 (0.0483) | 0.8270 | Simulation- and model-dependent (correlated null gives ~0.711) |
