# Cai, Kouznetsova & Tsigelny (2025) — PASC Metabolite-Descriptor ML Audit (`PMC12734907`)

Cai, Kouznetsova & Tsigelny, *Metabolites* (Dec 17, 2025),
[`PMC12734907`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12734907/). Author code
and data:
[`github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection`](https://github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection)
(chemical structure descriptors only; no human participants). Research use only;
not medical advice.

**Verdict:** **Confounded** — the literature-curated metabolite classifier is not a patient diagnostic test; the controls differ from the selected molecules in weight and chemical class, and weight alone reaches 0.96 against 0.98 on the training set (test controls were not deposited).

## Summary

Cai et al. trained a neural network on chemical descriptors of literature-curated
metabolites, reporting a classification score (area under the curve, AUC) of 0.983 on the training set
and 0.8991 on an independent testing set for Long COVID (`PASC`) molecules, and
comparing call rates against ME/CFS, POTS (where the paper notes weak separation),
Lyme disease, IBS, and fibromyalgia. Auditing the GitHub tables and scripts shows
this is not a patient diagnostic test and rests on a 6-fold mismatch in molecule
weight: the 123 Long COVID molecules are mostly small compounds (median 174.2 Da),
whereas the 121 random controls from the Human Metabolome Database (HMDB 5.0) are
mostly heavy phosphorus-containing and other large lipids (median 1,032.0 Da).
Molecular weight alone reaches a cross-validated AUC of 0.96 on the training set,
close to the paper's 0.98 on the same set; the paper's 0.8991 is on a separate
testing set whose controls are not deposited. Matching on weight alone does not
remove the separation because chemical class differs sharply too, while half the
testing molecules also appear in training and the script leaks feature selection
and tuning across cross-validation.

## Main findings

Inside `training_PASC.csv` (244 rows: 123 selected Long COVID molecules and 121
random HMDB controls), 75.6% of selected molecules weigh under 300 Da (median
174.2 Da), while 89.3% of controls weigh over 500 Da (median 1,032.0 Da,
p = 2.57e-35). On this training set, molecular weight alone reaches raw AUC =
0.9593 (95% CI 0.935 to 0.978) and 5x5 cross-validated logistic AUC = 0.9589,
close to 0.980 for the 27 model features on identical folds and the paper's
training MLP score of 0.983 (CI 0.954 to 1.000). Testing-set controls are not
deposited, so weight cannot be scored against the paper's 0.8991 testing AUC.

Weight is a large, avoidable difference, though matching on weight alone leaves
separation because chemical class differs too. Above 500 Da, 70.4% (76 of 108) of
controls contain phosphorus versus 3.3% (1 of 30) of selected molecules, and 20.4%
have a triglyceride composition. Pooling distinct controls across all six training
files gives 165 unique molecules, with only 5 below 300 Da (where 75.6% of
selected PASC molecules lie). Matching 1-to-1 within 10% weight (25 pairs;
weight-only AUC = 0.549) still leaves AUC = 0.890 (0.769 to 0.984) for the 27
features and 0.877 (0.762 to 0.967) with in-fold selection.

Across the six disease lists, median molecular weight ranks almost in the same
order as published MLP rates (Spearman rho = -0.943, exact permutation p = 0.017).
The order is not monotone (PASC is heavier than POTS at 252.9 vs 178.7 Da yet
scores 94.7% vs 87.7%), 36.4% (680 of 1,869) of testable descriptors reach the
same correlation magnitude, and a weight-only rule does not match published
ME/CFS (100.0% vs 69.3%), Lyme (76.9% vs 57.5%), IBS (61.6% vs 44.4%), or PASC
(86.1% vs 94.7%) rates.

Across all 4,179 descriptors — and across the 27 model inputs — `training_PASC.csv`
has 1 exact duplicate row (2 identical selected rows, 0 among controls), whereas
38 rows share an 8-descriptor elemental composition (isomers). Half of the testing
PASC list (18 of 36) matches training rows across all 4,179 descriptors, so the
test measures recall of known molecules as well as generalization (the paper calls
the patient datasets independent, where shared metabolites represent replication).
In fibromyalgia, 14 rows have identical 27-feature inputs (0 on all 4,179). In
`model_performance.py`, 27 features are hardcoded outside cross-validation and
`GridSearchCV` is fit on all rows before `cross_val_score`.

| Dataset (`GitHub CSVs`) | Unique (4,179) / rows | Median `MW` (Da) | Published MLP "PASC" rate | Overlap in `training_PASC` (4,179 / 27 feats) |
|---|---:|---:|---:|---:|
| `training_PASC: selected` | 122 / 123 | 174.2 | — | (reference; 1 exact dup) |
| `training_PASC: random` | 121 / 121 | 1,032.0 | — | 0 |
| `descriptors_FM` | 35 / 35 | 118.1 | 100.0% | 0 / 14 |
| `descriptors_POTS` | 94 / 98 | 178.7 | 87.7% | 0 / 9 |
| `descriptors_PASC` | 36 / 36 | 252.9 | 94.7% | 18 / 18 (50.0%) |
| `descriptors_ME_CFS` | 31 / 32 | 265.9 | 69.3% (LR 84.1%) | 0 / 0 |
| `descriptors_lyme_disease` | 24 / 26 | 342.5 | 57.5% | 0 / 0 |
| `descriptors_IBS` | 99 / 99 | 518.7 | 44.4% | 0 / 1 |

## What holds up and limits

The authors openly released their data and scripts, described random HMDB 5.0
control sampling (overlaps removed), and tested control resampling (SD = 0.0109);
however, resampling the same lipid-heavy pool cannot reveal a pool-wide weight or
class shift. Minor reporting discrepancies appear between the paper and deposit
(28 vs 27 descriptors, 123 vs 121 controls, and test AUC listed as 0.8991 in the
abstract, 87.7% in the discussion, and 0.887 in `Training Results.xlsx`). With
only 5 distinct pooled controls below 300 Da and no deposited testing controls,
evaluating small-molecule separation requires new weight- and class-matched
controls — and classifying literature compound lists cannot diagnose patients.

## Questions for the authors

1. What out-of-sample AUC remains when negative controls are matched to the PASC
   list on molecular weight and chemical class rather than drawn randomly from
   HMDB 5.0?
2. After excluding the 18 of 36 testing metabolites present in training and
   nesting feature selection and tuning inside outer folds, what testing-set AUC
   remains (and can testing controls be shared)?
3. Because comparator lists span small-molecule panels (FM 118 Da) to lipid-heavy
   panels (IBS 519 Da), how can a size- and class-sensitive classifier separate
   diseases rather than assay platforms?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~16 s live GitHub fetch). Full breakdowns and
sensitivity checks are in [DETAILS.md](DETAILS.md).

```bash
python cai-2025-pasc-metabolite-ml/reproduce.py
```
