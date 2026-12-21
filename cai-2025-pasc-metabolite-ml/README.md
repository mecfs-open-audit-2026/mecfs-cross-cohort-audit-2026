# Cai, Kouznetsova & Tsigelny (2025) — PASC vs. ME/CFS Metabolite-Descriptor ML Audit (`PMC12734907`)

- **Publication:** Cai, Kouznetsova & Tsigelny, *Metabolites* (Dec 17, 2025), [`PMC12734907`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12734907/).
- **Author Code & Data Repository:** [`github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection`](https://github.com/Ethanc143/Metabolomics-Based-Machine-Learning-Diagnostics-of-Post-Acute-Sequelae-of-SARS-CoV-2-Infection).
- **Public Upstream Data (Auto-Downloaded Live, `~6 s`):** `training_PASC.csv`, `descriptors_{PASC,FM,POTS,ME_CFS,IBS,lyme_disease}.csv`, `Training Results.xlsx`, and `model_performance.py` directly from GitHub. Contains chemical structure descriptors only (no human participant records).

---

## Plain-English Summary

Cai et al. (*Metabolites*, Dec 2025) presented a 27-feature neural network (`MLP`) trained on chemical descriptors of literature-curated metabolites, reporting `AUC-ROC = 0.8991` for recognizing Long COVID (`PASC`) metabolites and claiming it differentiates PASC from ME/CFS, POTS, Lyme disease, and IBS (while failing to differentiate fibromyalgia). Auditing the authors' public GitHub CSVs and code shows the classifier is **not a patient diagnostic test and is overwhelmingly driven by a 6× molecular-weight database artifact**: the `123` PASC-selected metabolites have a median molecular weight of **`174.2 Da`** (`75.6% < 300 Da`), whereas the `121` "random" negative-control molecules drawn from HMDB have a median molecular weight of **`1,032.0 Da`** (`89.3% > 500 Da`, dominated by heavy triglycerides and complex lipids). A **single-variable rule using molecular weight (`MW`) alone achieves `AUC = 0.9593` (`p = 2.57e-35`; 5×5 CV `AUC = 0.9589`)—higher than the published 27-feature neural network**. Moreover, each comparator disease's published "PASC match rate" tracks its literature list's median molecular weight (`FM 118 Da → 100%`, `POTS 179 Da → 87.7%`, `ME/CFS 266 Da → 69.3%`, `Lyme 343 Da → 57.5%`, `IBS 519 Da → 44.4%`), stacked on **`50.0%` (`18 / 36`) exact molecule duplicates between `descriptors_PASC.csv` and `training_PASC.csv`**, `47.1%` (`16 / 34`) exact duplicates in `descriptors_FM.csv`, `38` internal duplicate rows inside `training_PASC.csv`, cross-validation leakage in `model_performance.py`, and an Excel date-corruption bug (`"1-1"` → `2025-01-01 00:00:00`) in `Training Results.xlsx`.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - `training_PASC.csv` (`244` rows = `123` selected + `121` random) exhibits a `6×` molecular-weight gulf (`median MW = 174.2 Da` vs `1,032.0 Da`, `MWU p = 2.57e-35`). Single-feature `MW` achieves raw `AUC = 0.9593` and `5×5` CV LogReg `AUC = 0.9589`.
  - Exact 8-descriptor molecule hashing confirms `38` duplicated rows inside `training_PASC.csv` (`206` unique / `244` total), `18 / 36` (`50.0%`) exact overlaps between `descriptors_PASC.csv` and `training_PASC` selected rows, and `16 / 34` (`47.1%`) exact overlaps between `descriptors_FM.csv` and `training_PASC` selected rows.
  - Across the six disease lists (`FM`, `PASC`, `POTS`, `ME/CFS`, `Lyme`, `IBS`), median molecular weight tracks the published MLP PASC-call rate monotonically (`Spearman rho = -0.943, p = 0.0048`; `FM 118.1 Da → 100%` down to `IBS 518.7 Da → 44.4%`).
  - `model_performance.py` hardcodes `27` pre-selected features outside cross-validation and fits `GridSearchCV` on all `(X, Y)` before running `cross_val_score(best_model, X, Y)` on the same data; `Training Results.xlsx` contains an Excel date corruption (`2025-01-01 00:00:00`) in the Random Forest `FM CI` cell.
- **Remains open (not established by this check):**
  - This audit tests the deposited descriptor tables and scripts rather than evaluating whether molecular-weight-matched (e.g., polar-only or lipid-only, deduplicated, assay-platform-matched) chemical descriptors retain any above-chance distinction between PASC and other post-infectious syndromes.
  - Even if a deduplicated, MW-matched metabolite-list classifier beat chance, classifying lists of chemical structures cannot diagnose individual patients without validation on patient-level metabolomic profiles.

## Specific Questions for Authors / Reviewers

1. **Molecular-weight matching of negative controls:** What is the out-of-sample AUC when negative-control metabolites are sampled from the same analytical assay universe (matched on molecular weight and chemical class to `174 Da` polar/targeted metabolites rather than `1,032 Da` HMDB lipids)?
2. **Deduplication & train/test separation:** After removing the `38` internal duplicate rows in `training_PASC.csv` and the `18 / 36` (`50.0%`) exact duplicate molecules shared with `descriptors_PASC.csv` (and `16 / 34` shared with `descriptors_FM.csv`), and nesting feature selection and `GridSearchCV` strictly inside outer folds, what performance remains?
3. **Differential diagnosis vs. assay-platform bias:** Because `descriptors_FM.csv` (`median 118 Da`, `100% < 300 Da`) and `descriptors_IBS.csv` (`median 519 Da`, `52.5% > 500 Da`) reflect small-molecule vs. lipid-heavy literature panels, how can a classifier sensitive to `MW` (`AUC = 0.959`) distinguish diseases rather than metabolomics assay platforms?

---

## Exact Numbers & Reproduction

| Disease / Dataset (`GitHub CSVs`) | Unique / Rows | Median `MW` (`Da`) | `% < 300 Da` | `% > 500 Da` | Published MLP "PASC" Rate | Exact Dups in `training_PASC` |
|---|---:|---:|---:|---:|---:|---:|
| **`training_PASC: selected`** | `111 / 123` | **`174.2`** | `75.6%` | `24.4%` | — | *(reference)* |
| **`training_PASC: random`** | `95 / 121` | **`1,032.0`** | `4.1%` | **`89.3%`** | — | `0` |
| `descriptors_FM` | `34 / 35` | **`118.1`** | **`100.0%`** | `0.0%` | **`100.0%`** | **`16 / 34` (`47.1%`)** |
| `descriptors_POTS` | `92 / 98` | `178.7` | `77.6%` | `6.1%` | `87.7%` | `12 / 92` (`13.0%`) |
| `descriptors_PASC` | `36 / 36` | `252.9` | `52.8%` | `27.8%` | `94.7%` | **`18 / 36` (`50.0%`)** |
| `descriptors_ME_CFS` | `31 / 32` | `265.9` | `56.2%` | `0.0%` | `69.3%` *(LR `84.1%`)* | `0 / 31` (`0.0%`) |
| `descriptors_lyme_disease` | `24 / 26` | `342.5` | `19.2%` | `30.8%` | `57.5%` | `1 / 24` (`4.2%`) |
| `descriptors_IBS` | `98 / 99` | **`518.7`** | `23.2%` | **`52.5%`** | **`44.4%`** | `1 / 98` (`1.0%`) |

### Run

```bash
python cai-2025-pasc-metabolite-ml/reproduce.py
# Optional: --cache-dir /path/to/cache
```
