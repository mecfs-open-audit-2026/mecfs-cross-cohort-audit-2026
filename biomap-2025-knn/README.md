# Xiong et al. (2025): BioMapAI Longitudinal Symptom Models and External Validation

Paper: Xiong et al., *Nature Medicine* (2025), [DOI
10.1038/s41591-025-03788-3](https://doi.org/10.1038/s41591-025-03788-3)
(`PMC12416096`).
Public data:
[`ohlab/BioMapAI`](https://github.com/ohlab/BioMapAI/tree/dd6ac30f3cb08b4d85eace7be0b28a37febb7c1b)
(`score.csv`, `metadata.csv`, `score_pred.csv`, `jci.insight.2022.xlsx`) and JCI
Insight's 2023 corrected Germain et al. supplement (`jci.insight.157621.sdd1.xlsx`,
[DOI 10.1172/jci.insight.157621](https://doi.org/10.1172/jci.insight.157621)).

**Verdict:** **Not supported** (symptom-score prediction; classifier accuracy not tested here) — 213 of 257 follow-up standing-test scores equal the mean of the 6 participants with the closest baseline survey answers, 12 predicted scores mostly reflect diagnosis (with a weak overall-severity signal in 3 of 6 models), and the external sheet shifts 591 labels.

Cross-sectional immune and microbiome shifts were not audited here.

## Summary

BioMapAI trained multi-omics machine-learning models to predict 12 separate ME/CFS
symptom scores across repeat clinic visits and reported external metabolomics
validation in a Cornell cohort. Inspecting the authors' own public GitHub files
reveals three data-pipeline issues. First, most follow-up standing scores (213 of
257) and cognitive scores (167 of 257) in the training table were filled in by
averaging the 6 participants with the most similar RAND-36 health-survey responses
(matching to 16 decimal places), although the main paper mentions imputation only
for external features. Second, across all 6 models, the 12 predicted symptom scores
behave mostly like one single patient-versus-control score (median correlation 0.93
among patients, with a weak overall-severity signal among patients in 3 of 6 models)
and none of the 12 beats simply guessing the group average. Third, the
archived Cornell spreadsheet used for external validation carries 591 row-shifted
metabolite labels relative to JCI Insight's 2023 corrected file, altering over half
(306 of 573) of the model's measured inputs.

## Main findings

Using an unweighted average of the 6 nearest neighbors on the eight RAND-36 scales
recovers 213 of 257 follow-up standing scores and 167 of 257 joint
cognitive-and-standing scores in `score.csv` to floating-point precision (maximum
error 2.2e-16), whereas k = 5 and k = 7 recover zero. Every off-grid follow-up
standing value (232 of 232) equals an exact unweighted mean of 6 observed entry
values.

| BioMapAI audit check | Published data file | Direct verification finding |
|---|---|---|
| Follow-up outcome imputation (k = 6 RAND-36) | `codes/AI/input/score.csv` | Recovers 213 of 257 standing and 167 of 257 joint scores to 2.2e-16 (k = 5 or 7: 0 of 257) |
| Symptom specificity across 12 predicted scores | `score_pred.csv` (all 6 models) | Predicted scores correlate at \|r\| = 0.93–0.95 among patients (real clinical scores: 0.19–0.20) |
| Within-patient prediction accuracy | `score_pred.csv` (all 6 models) | 0 of 12 scores beat group-mean error; within-patient skill is negative on 12 of 12 (-0.53 to -1.12) |
| Single-visit vs multi-visit entry diagnosis area under the curve (AUC) | `score_pred.csv` | `immune` 0.61 vs 0.90; `metabolome` 0.70 vs 0.85; `quest` 0.60 vs 0.76 |
| Archived Cornell external metabolomics sheet | `jci.insight.2022.xlsx` vs 2023 fix | 591 shifted compound labels on processed sheet, changing 306 of 573 measured model inputs |

In `score_pred.csv`, separating patients from controls at the entry visit is
substantially weaker for people who had only one visit than for people who returned
for multiple visits (`immune` area under the curve, AUC, 0.61 vs 0.90), which fits cross-validation splits
divided by clinic visit rather than by person. In the external Cornell workbook, the
`Original Dataset` tab matches JCI Insight's 2023 corrected file on all 1,156
compounds, but the processed tab read by BioMapAI (`ScaledImpDataZeroDrug&Tobacco`)
has 591 shifted compound names.

## What holds up and limits

The authors made their input tables, cross-validation predictions, and external
spreadsheets public on GitHub, which makes these pipeline checks directly
verifiable. This audit does not establish intent, identify which preprocessing
script created the k = 6 follow-up values, or evaluate the underlying biological
cohorts once cleaned. An unmatched follow-up row is not proof that it was directly
measured, the online supplement was not searched for imputation notes beyond the
main text, and differences between single-visit and returning patients could reflect
clinical differences alongside visit-level splitting.

## Questions for the authors

1. Were missing follow-up NASA Lean Test (standing) and DANA (cognitive) outcomes in
   `score.csv` imputed by k = 6 nearest-neighbor averaging on RAND-36 scores, and
   what are model metrics on directly measured visits alone?
2. Were cross-validation folds split by visit rather than by participant, and under
   participant-grouped splits do any of the 12 predicted symptom scores beat the
   group average or separate distinct symptoms within patients?
3. How do external metabolomics accuracy and top feature rankings change when the
   archived Cornell workbook is replaced with JCI Insight's 2023 corrected file
   (`jci.insight.157621.sdd1.xlsx`)?

## Reproduce

Runtime is about 10–13 seconds (downloads GitHub CSVs and both Cornell Excel
workbooks live). Full subset recovery counts, per-model prediction-skill metrics,
and Cornell workbook comparisons are in [DETAILS.md](DETAILS.md).

```bash
python biomap-2025-knn/reproduce.py
# Optional flags: --cache-dir /path/to/cache  --skip-arithmetic  --skip-cornell-labels
```
