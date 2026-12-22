# Detailed Verification Notes — Cai, Kouznetsova & Tsigelny (2025, `PMC12734907`)

Technical supplement to [README.md](README.md). All figures below reproduce live
in ~16 s via [`reproduce.py`](reproduce.py) directly from the authors' GitHub
repository (all six `training_*.csv` files, all six `descriptors_*.csv` files,
`Training Results.xlsx`, and `model_performance.py`). Contains chemical structure
descriptors only (no human participant records). Research use only; not medical
advice.

## 1. Training-Set Molecular Weight, Apples-to-Apples CV, and Chemical Class

- **Training-set molecular-weight contrast (`training_PASC.csv`, 244 rows = 123
  selected + 121 random):** Median `MW` is 174.2 Da (75.6% < 300 Da, 24.4% > 500
  Da) for selected PASC metabolites vs 1,032.0 Da (4.1% < 300 Da, 89.3% > 500 Da)
  for random HMDB 5.0 controls (Mann–Whitney p = 2.57e-35).
- **Training-set CV comparison:** Single-feature `MW` achieves raw AUC = 0.9593
  (95% bootstrap CI 0.935–0.978) and 5x5 CV logistic AUC = 0.9589, compared with
  0.9797 for the 27 features on identical folds and the paper's published MLP
  training-set AUC = 0.983 (CI 0.954–1.000 in `Training Results.xlsx`). The
  paper's 0.8991 (0.887 in workbook, 87.7% in discussion) is for a separate
  testing set whose negative controls are not deposited.
- **Chemical class above 500 Da:** 76 of 108 (70.4%) random controls above 500 Da
  contain phosphorus (`nP > 0`) vs 1 of 30 (3.3%) selected metabolites; 22 of 108
  (20.4%) heavy controls match a triglyceride elemental composition (`nO = 6`,
  `nN = nP = nS = 0`).
- **Weight-matched control check:** Pooling controls from all six deposited
  training files and deduplicating on the 27 model features yields 165 distinct
  controls, of which only 5 weigh under 300 Da. One-to-one matching within 10%
  `MW` gives 25 pairs: `MW`-only AUC = 0.549 (95% CI 0.382–0.706), 27-feature
  5-fold CV logistic AUC = 0.890 (0.769–0.984), and in-fold top-27 feature
  selection AUC = 0.877 (0.762–0.967).

## 2. Comparator Lists: Weight Ordering, Weight-Only Rule, and Duplication vs Isomers

- **Six-list correlation and non-monotonicity:** Across the six comparator lists,
  median `MW` correlates with published MLP "PASC" call rates at Spearman
  rho = -0.943 with exact permutation p = 0.0167 (over all 720 permutations). The
  rank order is not monotone (`PASC` median 252.9 Da > `POTS` 178.7 Da, yet
  published rate 94.7% > 87.7%). Across 1,869 descriptors with varying list
  medians, 680 (36.4%) achieve `|rho| >= 0.943`.
- **Internal duplicates vs isomers (`training_PASC.csv`):** Exactly 1 duplicate
  row on all 4,179 descriptors (2 identical rows in selected, 0 in random) and 1
  on the 27 model inputs; 38 rows share the 8 elemental-composition descriptors
  (`MW`, `AMW`, `Sv`, `Se`, `Sp`, `Si`, `Mv`, `Me`) with another row (isomers).

| Disease / dataset (`GitHub CSVs`) | Unique (4,179) / rows | Median `MW` (Da) | `% < 300` / `% > 500` | Pub MLP rate | `MW`-only rule | Overlap `training_PASC` (4,179 / 27 / 8-isomer) |
|---|---:|---:|---:|---:|---:|---:|
| `training_PASC: selected` | 122 / 123 | 174.2 | 75.6% / 24.4% | — | — | (reference; 1 exact dup) |
| `training_PASC: random` | 121 / 121 | 1,032.0 | 4.1% / 89.3% | — | — | 0 / 0 / 0 |
| `descriptors_FM` | 35 / 35 | 118.1 | 100.0% / 0.0% | 100.0% | 100.0% | 0 / 14 / 18 |
| `descriptors_POTS` | 94 / 98 | 178.7 | 77.6% / 6.1% | 87.7% | 95.9% | 0 / 9 / 14 |
| `descriptors_PASC` | 36 / 36 | 252.9 | 52.8% / 27.8% | 94.7% | 86.1% | 18 / 18 / 18 |
| `descriptors_ME_CFS` | 31 / 32 | 265.9 | 56.2% / 0.0% | 69.3% (LR 84.1%) | 100.0% | 0 / 0 / 0 |
| `descriptors_lyme_disease` | 24 / 26 | 342.5 | 19.2% / 30.8% | 57.5% | 76.9% | 0 / 0 / 1 |
| `descriptors_IBS` | 99 / 99 | 518.7 | 23.2% / 52.5% | 44.4% | 61.6% | 0 / 1 / 1 |

## 3. Pipeline Leakage, Disclosures, and Minor Reporting Slips

- **Author disclosures:** The manuscript states that negative controls were drawn
  randomly from HMDB 5.0 (equal number, overlaps removed) and evaluates control
  resampling sensitivity (reported SD = 0.0109), and calls `POTS` separation weak.
- **`model_performance.py`:** Hardcodes 27 pre-selected features outside
  cross-validation (paper states 28; controls 121 vs 123) and fits `GridSearchCV`
  on the full `(X, Y)` before calling `cross_val_score(best_model, X, Y)` on those
  same rows.
- **Minor display slip (no effect on results):** `Training Results.xlsx` stores
  the Random Forest `FM CI` cell (`"1-1"`) as date `2025-01-01 00:00:00`.
