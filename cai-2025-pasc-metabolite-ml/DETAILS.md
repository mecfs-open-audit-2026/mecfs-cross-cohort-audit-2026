# Detailed Verification Notes — Cai, Kouznetsova & Tsigelny (2025, `PMC12734907`)

Technical supplement to [README.md](README.md). All figures below reproduce live in
~6 s via [`reproduce.py`](reproduce.py) directly from the authors' GitHub repository
(`training_PASC.csv`, `descriptors_{PASC,FM,POTS,ME_CFS,IBS,lyme_disease}.csv`,
`Training Results.xlsx`, and `model_performance.py`). Contains chemical structure
descriptors only (no human participant records).

## 1. Molecular-Weight Distribution and Exact Duplication Across Files

- **Training-set molecular-weight gulf (`training_PASC.csv`, 244 rows = 123 selected +
  121 random):** Median `MW` is 174.2 Da for selected Long COVID metabolites vs
  1,032.0 Da for random HMDB controls (Mann–Whitney p = 2.57e-35). Single-feature `MW`
  achieves raw AUC = 0.9593 and 5x5 cross-validated logistic regression AUC = 0.9589
  (higher than the published 27-feature MLP AUC = 0.8991).
- **Comparator-disease molecular-weight correlation:** Across the six disease lists
  (`FM`, `PASC`, `POTS`, `ME/CFS`, `Lyme`, `IBS`), median `MW` correlates with the
  published MLP "PASC" call rate at Spearman rho = -0.943 (p = 0.0048).
- **Exact 8-descriptor molecule hashing:** 38 internal duplicate rows inside
  `training_PASC.csv` (206 unique molecules across 244 rows), 18 of 36 (50.0%) exact
  overlaps between `descriptors_PASC.csv` and `training_PASC` selected rows, and 16 of
  34 (47.1%) exact overlaps between `descriptors_FM.csv` and `training_PASC` selected
  rows.

| Disease / dataset (`GitHub CSVs`) | Unique / rows | Median `MW` (Da) | `% < 300 Da` | `% > 500 Da` | Published MLP "PASC" rate | Exact dups in `training_PASC` |
|---|---:|---:|---:|---:|---:|---:|
| `training_PASC: selected` | 111 / 123 | 174.2 | 75.6% | 24.4% | — | (reference) |
| `training_PASC: random` | 95 / 121 | 1,032.0 | 4.1% | 89.3% | — | 0 |
| `descriptors_FM` | 34 / 35 | 118.1 | 100.0% | 0.0% | 100.0% | 16 / 34 (47.1%) |
| `descriptors_POTS` | 92 / 98 | 178.7 | 77.6% | 6.1% | 87.7% | 12 / 92 (13.0%) |
| `descriptors_PASC` | 36 / 36 | 252.9 | 52.8% | 27.8% | 94.7% | 18 / 36 (50.0%) |
| `descriptors_ME_CFS` | 31 / 32 | 265.9 | 56.2% | 0.0% | 69.3% (LR 84.1%) | 0 / 31 (0.0%) |
| `descriptors_lyme_disease` | 24 / 26 | 342.5 | 19.2% | 30.8% | 57.5% | 1 / 24 (4.2%) |
| `descriptors_IBS` | 98 / 99 | 518.7 | 23.2% | 52.5% | 44.4% | 1 / 98 (1.0%) |

## 2. Script Leakage and Workbook Date Corruption

- **`model_performance.py`:** Hardcodes 27 pre-selected features outside
  cross-validation and fits `GridSearchCV` on the entire `(X, Y)` dataset before
  calling `cross_val_score(best_model, X, Y)` on those same rows.
- **`Training Results.xlsx`:** Contains an Excel auto-date corruption (`"1-1"`
  converted to `2025-01-01 00:00:00`) in the Random Forest `FM CI` cell.
