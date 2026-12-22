# Xiong et al. (2025, BioMapAI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` from `ohlab/BioMapAI` commit `dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b` and JCI Insight's 2023 corrected Germain et al. supplement (`jci.insight.157621.sdd1.xlsx`).

## 1. Exact `k = 6` RAND-36 Nearest-Neighbor Recovery in Released Follow-Up Scores

Applying a single unweighted `k = 6` Euclidean nearest-neighbor average across the eight RAND-36 scores (dividing the two role-limitation scales by 4 and 3, matching the repository's plotting notebook) over the 270 rows whose standing score lies on the empirical entry lattice (`j = 2520s / (103 - 63s)` within `1e-8` of an integer; 53 unique levels; 245 of 249 entry, 25 of 162 visit 2, 0 of 95 visits 3–4) recovers the released follow-up scores to floating-point precision (maximum absolute error 2.220e-16 across all matched cells; tolerance `1e-12`). The open-access main text mentions imputation only for features of external datasets, never for clinical outcomes (the supplement was not audited here).

| Subset | Visits | Standing exact | Cognitive exact | Both exact |
|---|---:|---:|---:|---:|
| Entry (visit 1) | 249 | 3 | 3 | 3 |
| Visit 2 | 162 | 127 | 92 | 92 |
| Visits 3–4 (also verified masking all v3–4 jointly) | 95 | 86 | 75 | 75 |
| All follow-ups | 257 | 213 | 167 | 167 |
| All follow-ups (no distance ties) | 256 | 212 | 166 | 166 |
| ME/CFS follow-ups | 189 | 154 | 147 | 147 |
| Control follow-ups | 68 | 59 | 20 | 20 |
| All follow-ups, excluding same person from pool | 257 | 155 | 107 | 107 |
| All follow-ups, entry rows only as pool | 257 | 90 | 84 | 84 |
| All follow-ups, `k = 5` or `k = 7` | 257 | 0 | 0 | 0 |

- `score_pred.csv` targets agree identically with `score.csv` (`max abs diff = 0.000e+00`), overlapping 200 of 242 follow-up rows with `immune|NLT.Orthostatic Intolerance` predictions (202 of 481 overall) and 165 of 253 follow-up rows with `quest|DANA.Cognitive Efficiency` predictions (167 of 495 overall).
- Deliberately mispairing predictions within follow-up visit and diagnosis yields 42 standing and 4 joint matches across 20,554 pairs.
- Every off-grid follow-up standing score (232 of 232) lies within 2.220e-16 of an equally weighted mean of 6 of the 53 observed lattice levels (0 of 232 after shifting targets by +1e-8). Off-grid entry rows are 4 of 4 within 7.401e-17 of a mean of 6.

## 2. Released Cross-Validated Predictions (`score_pred.csv`)

Across all 6 BioMapAI models and all 12 symptom scores in `codes/AI/output/cross_validation/score_pred.csv`, predictions behave like one common case-vs-control axis rather than twelve distinct symptom scores:

| BioMapAI model (`score_pred.csv`) | Rows (patients) | Patient pairwise \|r\| pred (PC1) vs true | Median r all / patients | Scores beating group-mean MSE | Patient skill < 0 (median) | Entry diagnosis AUC: 1-visit vs multi-visit |
|---|---:|---:|---:|---:|---:|---:|
| `omics` (combined) | 376 (240) | 0.93 (86.6%) vs 0.20 | 0.55 / 0.13 | 0 / 12 | 12 / 12 (-0.53) | 0.85 vs 0.94 |
| `immune` | 481 (323) | 0.93 (84.9%) vs 0.19 | 0.45 / 0.05 | 0 / 12 | 12 / 12 (-0.62) | 0.61 vs 0.90 |
| `metabolome` | 407 (265) | 0.94 (88.3%) vs 0.20 | 0.40 / 0.15 | 0 / 12 | 12 / 12 (-0.90) | 0.70 vs 0.85 |
| `specie` | 474 (316) | 0.94 (87.2%) vs 0.19 | 0.39 / 0.02 | 0 / 12 | 12 / 12 (-0.83) | 0.76 vs 0.80 |
| `kegg` | 474 (316) | 0.95 (86.6%) vs 0.19 | 0.34 / 0.03 | 0 / 12 | 12 / 12 (-0.90) | 0.71 vs 0.78 |
| `quest` | 495 (336) | 0.95 (89.5%) vs 0.20 | 0.27 / 0.06 | 0 / 12 | 12 / 12 (-1.12) | 0.60 vs 0.76 |

Within-patient prediction skill (`1 - MSE / Var_patients`) is negative on all 12 scores in all 6 models (median -0.53 to -1.12), and zero of 12 predicted scores beat simply predicting the diagnostic group mean. Entry-row diagnosis AUC is markedly lower for single-visit participants than for multi-visit participants (`immune` 0.61 vs 0.90, `metabolome` 0.70 vs 0.85, `quest` 0.60 vs 0.76), consistent with visit-level cross-validation folds placing a person's other visits into training.

## 3. Shifted Compound Labels in Archived External Cornell Workbook

Comparing `data/indenpendent_cohorts/jci.insight.2022.xlsx` in `ohlab/BioMapAI@dd6ac30` against JCI Insight's 2023 corrected Germain et al. supplement (`jci.insight.157621.sdd1.xlsx`) across the same 404 donor-visits:

- **`Original Dataset` sheet:** 1,156 of 1,156 compound profiles match identically in label and values.
- **`ScaledImpDataZeroDrug&Tobacco` sheet (used by BioMapAI's validation code):** Only 564 rows match in both label and values, 591 profiles carry shifted compound labels (including 1 orphaned bottom row with blank `COMP ID`), and 2 archived profiles have no exact current match (1,157 archived vs 1,156 corrected rows).
- **Impact on BioMapAI metabolome features:** Of 730 accepted `COMP_ID` features (573 measured in Cornell), 306 of 573 (53.4%) measured input features change when switching to the corrected 2023 workbook.
