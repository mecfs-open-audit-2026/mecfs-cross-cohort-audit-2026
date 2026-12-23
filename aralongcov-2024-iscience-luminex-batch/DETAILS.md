# Detailed Verification Tables: Oliván-Blázquez et al. (2024)

Full technical output backing [README.md](README.md), recomputed strictly from
[`Zenodo 8211331`](https://zenodo.org/records/8211331) (`ARALONGCOV_22_english.csv`).
A later deposit appears to contain direct identifiers and was not used. Zero individual
rows, participant IDs, per-set error sub-counts allowing `< 5` subtraction, or clinical
sub-counts below 5 are shown. Research use only; not clinical advice.

## 1. Unsupervised Two-Set Quantised Cytokine Partition (`Zenodo 8211331`, n = 169 of 170)

Connecting any two rows that share an exact non-zero 4-decimal readout on any of the 11
deposited bead-assay cytokines (nine analysed by the paper — `TNF-alpha`, `IL-6`, `IL-8`,
`IL-10`, `IFN-gamma`, `IL-4`, `IL-2`, `IL-28B`, `CXCL10` — plus two excluded by the paper
for low signal-to-noise: `IFN-alpha`, `IFN-beta`) partitions all 169 non-missing samples
into two disjoint components without using diagnosis labels or hardcoded calibration
values:

- **Set 1 (n = 82):** 74 Long COVID (`PCC`), 8 recovered controls (`IL-10` median step
  ~0.1240 pg/mL across 26 unique non-zero levels).
- **Set 2 (n = 87):** 11 Long COVID (`PCC`), 76 recovered controls (`IL-10` median step
  ~0.0927 pg/mL across 18 unique non-zero levels).
- **Leave-one-cytokine-out invariance:** Dropping any single cytokine gives the exact
  same 82 / 87 partition across all 11 cytokines.
- **Chance-overlap benchmarks (out of 591 distinct non-zero values across 11 cytokines):**
  Because connected components share 0 values by definition, chance splits provide the
  benchmark: 500 random splits of sizes 82 and 87 share a median of 180.0 distinct values
  (splitting by diagnosis shares 98), and independently shuffling each cytokine column
  across the 169 samples joins all 169 samples into a single connected component in 50 of
  50 draws.
- **Exact two-sided Fisher test (Set × Group):** sample odds ratio 63.9 (exact conditional
  95% CI 22.4 to 190.2), p = 2.53e-26.
- **Step-size ratios (Set 1 vs Set 2):** ratios range from 1.01× (`TNF-alpha`) to 1.40×
  (`IL-8`) across the 11 cytokines, ruling out a single dilution or unit factor. For
  `IL-10`, the step-size ratio is 1.34× while the median ratio is 4.69× (3.486 vs 0.743
  pg/mL), so calibration slope alone does not account for the level shift.
- **Shown vs unrecorded:** Neither paper nor file records plates, runs, kit lots, or
  dates. Because Methods state samples were assayed in duplicate on 96-well plates, each
  set of 82 or 87 samples would span more than one plate; separate runs, kit lots, curve
  fits, or exports are all compatible, and recruitment in waves during 2022 would be an
  ordinary reason for the group imbalance.

## 2. Full 16-Marker Within-Set and Set-Adjusted Regression Table (`rank(Y) ~ PCC + Set`)

| Marker | Assay status | Unadj MWU p | Set 1 Med (P vs R, p) | Set 2 Med (P vs R, p) | Set-Adj PCC p | Set p | Shared Non-Zero Values |
|---|---|---:|---|---|---:|---:|---:|
| `IL-10` (headline) | Bead (analysed) | 9.03e-17 | 3.486 vs 3.610 (0.724) | 0.929 vs 0.743 (0.558) | 0.9648 | 6.27e-24 | 0 / 44 |
| `IFN-alpha` | Bead (excluded by paper) | 9.83e-14 | 2.399 vs 2.508 (0.238) | 0.828 vs 1.035 (0.052) | 0.0249 (lower) | 7.46e-29 | 0 / 37 |
| `IL-4` | Bead (analysed) | 6.96e-11 | 1.941 vs 2.049 (0.987) | 0.749 vs 0.842 (0.655) | 0.5556 | 3.05e-13 | 0 / 31 |
| `IFN-gamma` | Bead (analysed) | 3.15e-06 | 2.914 vs 2.914 (0.831) | 1.642 vs 1.642 (0.351) | 0.5926 | 1.27e-06 | 0 / 33 |
| `IFN-beta` | Bead (excluded by paper) | 1.19e-05 | 5.669 vs 5.315 (0.962) | 4.072 vs 4.072 (0.726) | 0.6954 | 1.31e-05 | 0 / 23 |
| `TNF-alpha` | Bead (analysed) | 7.24e-02 | 1.355 vs 1.290 (0.736) | 1.020 vs 1.148 (0.246) | 0.2378 | 2.78e-03 | 0 / 60 |
| `IL-8` | Bead (analysed) | 8.92e-01 | 3.733 vs 13.943 (0.002) | 2.294 vs 3.044 (0.059) | 0.0006 (lower) | 2.03e-05 | 0 / 119 |
| `IL-2` | Bead (analysed) | 1.37e-01 | 1.199 vs 1.499 (0.070) | 0.757 vs 0.909 (0.687) | 0.1032 | 9.47e-04 | 0 / 26 |
| `IL-6` | Bead (analysed) | 1.46e-01 | 0.487 vs 0.487 (0.775) | 0.430 vs 0.430 (0.923) | 0.7384 | 4.52e-01 | 0 / 34 |
| `IL-28B` | Bead (analysed) | 9.71e-01 | 2.044 vs 2.044 (0.276) | 3.015 vs 3.015 (0.838) | 0.3844 | 2.76e-01 | 0 / 22 |
| `CXCL10` | Bead (analysed) | 9.69e-01 | 10.352 vs 9.421 (0.477) | 9.838 vs 10.570 (0.583) | 0.9686 | 9.86e-01 | 0 / 162 |
| `αGAD` | Hospital immuno | 1.34e-07 | 5.960 vs 5.965 (0.415) | 5.700 vs 5.315 (0.060) | 0.0280 | 6.26e-02 | 12 / 131 |
| `K+` | Hospital biochem | 1.36e-04 | 4.200 vs 4.400 (0.271) | 4.300 vs 4.400 (0.066) | 0.0313 (lower) | 6.89e-01 | 12 / 14 |
| `CD56-CD16bright` | Flow cytometry | 1.35e-05 | 1.420 vs 2.980 (0.022) | 1.900 vs 2.190 (0.454) | 0.0197 (lower) | 4.17e-01 | 13 / 127 |
| `Antithrombin III` | Hospital coag | 2.39e-04 | 104.0 vs 96.5 (0.143) | 106.0 vs 96.0 (0.093) | 0.0273 | 8.63e-01 | 30 / 52 |
| `IGFBP3` | Hospital immuno | 2.86e-04 | 6.600 vs 6.200 (0.449) | 5.500 vs 5.700 (0.808) | 0.6083 | 1.40e-02 | 25 / 49 |

Key secondary summaries from Section 2:

- **Six of nine analysed cytokines** (`TNF-alpha`, `IL-6`, `IL-8`, `IL-2`, `IL-28B`,
  `CXCL10`) already have unadjusted Mann-Whitney p > 0.05 in `Zenodo 8211331` (not seen
  in the deposit rather than confounded).
- **`IL-10` Hodges-Lehmann shift (2,000 stratified bootstrap draws):** crude difference
  2.43 pg/mL (95% CI 2.18 to 2.68) vs pooled within-set difference 0.00 pg/mL (95% CI
  -0.24 to +0.27; -0.19 to +0.25 in independent re-derivation*). A shift near the crude
  difference in the file (2.4 pg/mL) is excluded, whereas small differences up to about
  0.25 pg/mL (80% power around
  0.25–0.5 pg/mL pooled, ~1.0 pg/mL in Set 1*) and wide within-set intervals on `TNF-α`,
  `IFN-γ`, `IFN-β`, and `CXCL10` are not.
- **`IL-8` within sets:** lower in patients in both sets (pooled within-set AUC 0.26,
  95% CI 0.16 to 0.35; stratified van Elteren p = 0.0006, 11-test Bonferroni p = 0.0065;
  independent re-derivation* p = 0.002, ~0.02 after 11-test correction).
- **Non-bead variables shifting across sets given group:** among 131 non-bead numeric
  variables tested by rank regression given diagnosis, 9 have set p < 0.05 (~6.6
  expected) with `Anti-dsDNA` passing 5% BH-FDR (p = 1.24e-4, q = 0.016); an independent
  screen* across 118 non-bead variables found 12 at p < 0.05 given group with three
  autoantibodies (`anti-dsDNA`, `pANCA`, `IgM anticardiolipin`) surviving correction.

## 3. Classifier Cross-Validation Across 9 Model Families (10×5-Fold Repeated Stratified CV)

All nine models (`LogReg_L2_scaled`, `LogReg_weakReg_scaled`, `LogReg_unscaled`,
`RF_200`, `SVM_RBF`, `SVM_Linear`, `LDA`, `GaussianNB`, `MLP_16`) use in-fold median
imputation and scaling. Whole-sample accuracies and model ranges are reported without
per-set error sub-counts (which would permit deriving counts below 5 by subtraction).

| Feature set (`Zenodo 8211331`) | n | Accuracy range (9 models) | AUC range (9 models) | LogReg L2 (Acc / AUC) | LogReg weak (Acc / AUC) | RF-200 (Acc / AUC) |
|---|---:|---|---|---|---|---|
| Set membership alone | 169 | 88.8% (95% CI 83.1%–92.7%) | — | — | — | Close to Table 4 MLR (88.2%) |
| 4 published markers | 170 | 79.1%–87.6% | 0.874–0.913 | 87.2% / 0.913 | 87.6% / 0.913 | 81.8% / 0.874 |
| 4 published markers complete cases | 152 | 79.0%–87.6% | 0.875–0.920 | 87.4% / 0.918 | 87.6% / 0.920 | 81.6% / 0.875 |
| `IL-10` alone | 170 | 81.5%–84.1% | 0.859–0.876 | 82.9% / 0.869 | 83.1% / 0.869 | 81.5% / 0.859 |
| 3 non-bead markers (no `IL-10`) | 170 | 54.4%–72.6% | 0.686–0.793 | 69.4% / 0.773 | 72.6% / 0.791 | 67.6% / 0.763 |
| 4 markers + fold-safe within-set `IL-10` | 170 | 54.8%–70.6% | 0.681–0.789 | 66.3% / 0.761 | 70.6% / 0.787 | 70.1% / 0.789 |

Additional cross-validation and null checks:

- **3 non-bead markers (`LogReg_L2_scaled`):** 5-fold CV AUC = 0.761 vs 200-permutation
  null mean 0.494 (empirical p = 0.0050); 10×5-fold CV pooled within-set AUC = 0.714
  (0.69 in independent re-derivation*).
- **In-fold re-selection of top 3 non-bead markers (out of 130 non-bead numeric columns):**
  10×5-fold CV overall AUC = 0.665, within-set AUC = 0.590 (independent re-derivation*:
  0.64 overall, 0.57 within sets).
- **Pre-CV top-4 selection on shuffled labels (100 permutations across 141 numeric
  candidates, 5-fold CV):** mean accuracy = 60.0%, 95th percentile = 65.3% (independent
  re-derivation* on 128 markers: 60% mean, 65% 95th percentile). Pre-CV marker screening
  accounts for moderate optimism, not ~88%.
- **Within-set standardization caveat:** standardizing `IL-10` within each set removes
  set-level calibration differences, and also removes any real group difference that
  coincides with set membership.
- **Clinical reference ranges:** as the paper itself states, almost all values for the
  non-bead markers sit inside standard hospital reference ranges (small-cell threshold
  counts and cutoff Fisher p-values are intentionally omitted).

## 4. Printed-Table Discrepancies in Companion Paper (`PMC10645778`, *Sci Rep* 2023)

Checked purely from the printed tables and text of Vélez-Santamaría et al., *Scientific
Reports* (2023), [DOI 10.1038/s41598-023-47218-1](https://doi.org/10.1038/s41598-023-47218-1)
(`PMC10645778`, n = 85 per group; no additional dataset downloaded):

- **Table 4 printed p-values beside large t-statistics:** Table 4 prints `p = 0.066`
  beside `t = 13.89` (fatigue) and `p = 0.031` beside `t = 19.60` (CFS criteria). At
  df = 168 (n = 85 vs 85), two-sided Student p-values for those t-statistics are
  1.1e-29 and 2.9e-45, suggesting a column mix-up rather than null differences.
- **Stepwise regression ANOVA F-statistic:** the text prints a negative `F(1, 166) =
  -345.081` alongside `R² = 0.6752`. An F-statistic cannot be negative; algebraically
  from printed `R² = 0.6752` and `df2 = 166`, `F = +345.08`.
- **Table 2 vs Results prose swap:** chi-square tests on the printed Table 2 counts give
  p = 5.2e-10 (`< 0.001`) for employment status and p = 0.0017 (`0.002`) for COVID-19
  sick leave, matching Table 2 while Results prose swaps the two p-values. None of these
  printed table discrepancies affects the companion paper's underlying symptom-burden gap.
