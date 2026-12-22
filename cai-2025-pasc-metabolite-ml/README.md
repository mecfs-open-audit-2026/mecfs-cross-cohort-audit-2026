# Cai, Kouznetsova & Tsigelny (2025) — PASC Metabolite-Descriptor ML Audit (`PMC12734907`)

Cai, Kouznetsova & Tsigelny. *Metabolites* (Dec 17, 2025),
[`PMC12734907`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12734907/). Author code and
data:
[`github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection`](https://github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection)
(chemical structure descriptors only; no human participant records).

## Summary

Cai et al. trained a 27-feature neural network on chemical descriptors of
literature-curated metabolites, reporting a classification score (AUC) of 0.8991 for
recognizing Long COVID (`PASC`) molecules and claiming it differentiates Long COVID
from ME/CFS, POTS, Lyme disease, and IBS (while failing on fibromyalgia). Auditing the
authors' public GitHub tables and code shows this is not a patient diagnostic test and
is driven mainly by a 6-fold mismatch in molecule size (molecular weight): the 123
Long COVID molecules are mostly small compounds (median 174.2 Da), whereas the 121
"random" negative controls drawn from the Human Metabolome Database (HMDB) are mostly
heavy lipids (median 1,032.0 Da). A single-variable rule using molecular weight alone
achieves AUC = 0.959 — higher than the published 27-feature neural network — and each
comparator disease's published match rate tracks the median molecule weight of its
literature list, compounded by 50% exact test-to-train molecule duplicates and
cross-validation leakage.

## Main findings

Inside `training_PASC.csv` (244 rows: 123 Long COVID, 121 random HMDB controls),
75.6% of the Long COVID molecules weigh under 300 Da (median 174.2 Da), whereas 89.3%
of the random controls weigh over 500 Da (median 1,032.0 Da, Mann–Whitney
p = 2.57e-35), dominated by heavy triglycerides and complex lipids. Because of this
6-fold size split, molecular weight (`MW`) alone separates the two groups with raw
AUC = 0.9593 (and 5x5 cross-validated logistic AUC = 0.9589), outperforming the
published 27-feature neural network (AUC = 0.8991).

The same molecule-size bias explains the claimed separation across comparator
conditions. Across all six disease lists (`FM`, `PASC`, `POTS`, `ME/CFS`, `Lyme`,
`IBS`), median molecular weight tracks the published neural-network "PASC match rate"
almost monotonically (Spearman rho = -0.943, p = 0.0048), falling from 100.0% for
small-molecule fibromyalgia lists (median 118.1 Da) down to 44.4% for lipid-heavy IBS
lists (median 518.7 Da).

Exact 8-descriptor molecule hashing also reveals heavy duplication and script leakage.
`training_PASC.csv` contains 38 internal duplicate rows (206 unique molecules across
244 rows), 18 of 36 molecules (50.0%) in `descriptors_PASC.csv` are exact duplicates
of Long COVID training rows, and 16 of 34 molecules (47.1%) in `descriptors_FM.csv`
duplicate training rows. In `model_performance.py`, 27 pre-selected features are
hardcoded outside cross-validation and `GridSearchCV` is fit on the full dataset
before calling `cross_val_score` on the same data; `Training Results.xlsx` also
contains an Excel date-conversion bug (`"1-1"` stored as `2025-01-01 00:00:00`).

| Dataset (`GitHub CSVs`) | Unique / rows | Median `MW` (Da) | Published MLP "PASC" rate | Exact dups in `training_PASC` |
|---|---:|---:|---:|---:|
| `training_PASC: selected` | 111 / 123 | 174.2 | — | (reference) |
| `training_PASC: random` | 95 / 121 | 1,032.0 | — | 0 |
| `descriptors_FM` | 34 / 35 | 118.1 | 100.0% | 16 / 34 (47.1%) |
| `descriptors_POTS` | 92 / 98 | 178.7 | 87.7% | 12 / 92 (13.0%) |
| `descriptors_PASC` | 36 / 36 | 252.9 | 94.7% | 18 / 36 (50.0%) |
| `descriptors_ME_CFS` | 31 / 32 | 265.9 | 69.3% (LR 84.1%) | 0 / 31 (0.0%) |
| `descriptors_lyme_disease` | 24 / 26 | 342.5 | 57.5% | 1 / 24 (4.2%) |
| `descriptors_IBS` | 98 / 99 | 518.7 | 44.4% | 1 / 98 (1.0%) |

## What holds up and limits

The authors openly released both their descriptor CSVs and training scripts, allowing
direct end-to-end verification. This audit tests only those deposited files and does
not evaluate whether molecular-weight-matched, deduplicated, assay-matched metabolite
lists would retain any above-chance distinction. Even if such a chemical-list
classifier beat chance, classifying lists of molecular structures cannot diagnose
individual patients without validation on patient-level metabolomic measurements.

## Questions for the authors

1. What out-of-sample AUC remains when negative-control metabolites are matched on
   molecular weight and assay class to the ~174 Da Long COVID list rather than drawn
   from ~1,032 Da HMDB lipids?
2. After removing the 38 internal training duplicates and the 50% exact molecule
   overlaps with `descriptors_PASC.csv` (and 47% with `descriptors_FM.csv`), and
   nesting feature selection and `GridSearchCV` inside outer folds, what accuracy
   remains?
3. Because the comparator lists span small-molecule panels (fibromyalgia 118 Da) to
   lipid-heavy panels (IBS 519 Da), how can a size-sensitive classifier distinguish
   diseases rather than metabolomics assay platforms?

## Reproduce

Run [`reproduce.py`](reproduce.py) (~6 s live fetch from GitHub). Full size-band
breakdowns (`% < 300 Da`, `% > 500 Da`) and script-leakage details are in
[DETAILS.md](DETAILS.md).

```bash
python cai-2025-pasc-metabolite-ml/reproduce.py
# Optional: --cache-dir /path/to/cache
```
