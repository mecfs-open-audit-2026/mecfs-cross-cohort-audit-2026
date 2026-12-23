# Felix-Gonzalez et al. (2026, *BMC Med Inform Decis Mak*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from `Zenodo 20272363` (`fibromyalgia-rTMS-trajectories` v1.0.2; `DOI 10.1186/s12911-026-03740-6`, `PMC13726113`). Treatment-response comparisons below were computed by `reproduce.py` and were not separately re-derived outside this script. Persistence rates are reported strictly as whole-number percentages without confidence intervals, persistence p-values are rounded to one significant figure, only one restored-cohort estimate (frozen model) is reported, paired cluster p-values are reported coarsely (`p < 0.05`), and zero raw patient IDs, clinic codes, record numbers, persistence numerator–denominator pairs, `< 5` counts, `< 5` complements, or `< 5` side-by-side total deltas are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13726113`) claim or disclosure | Independent verification on `Zenodo 20272363` | Assessment |
|---|---|---|---|
| Preprocessing order & static-fatigue filter | Methods states preprocessing occurred prior to cohort stratification and excluded zero-variance fatigue; Table 6 prints percentages only (about `15%` vs `30%`) and text calls them *"comparable across cohorts"* | `01_Data_Curation_Fin.ipynb` stratifies cohorts in Phase 2 before age/clinical filtering, and restricts `std(fatigue) == 0` solely to `Group A` (`30` patients / `94` rows removed; Cohort B retains about `21%` with constant fatigue across sessions) | Printed Cohort A vs B `CP3` persistence difference is smaller when the filter is not applied; paper did not argue from the gap |
| Table 4 longitudinal tabulation | Prints `CP1` FIQ `46.61 -> 41.19` (`-11.6%`), `CP2` `69.87 -> 50.14` (`-28.2%`, *"CP2 showed the greatest reduction in FIQ (-28.2%)"*), and `CP3` `75.93 -> 55.45` (`-27.0%`) | `12/12` `"Baseline"` values match Cell 9 cross-sectional `T2` means (`4/4` `CP1` `"Final"` match cross-sectional `T3`); paired `T1 -> T3` in `reproduce.py` gives `CP1` `-27.83%` (A) and `-30.39%` (B); Kruskal–Wallis across `CP1–CP3` `p = 0.170–0.373` | Table 4 `"Baseline"` cells are mid-treatment `T2` means rather than `T1` (paired response not separately re-derived outside script) |
| Cluster discreteness & reproducibility | Text prints bootstrap Jaccard mean `0.776 ± 0.14` (`CP1` `0.707`, `CP3` `0.826`), deterministic `ARI = 0.76`, and K-medoids `ARI = 0.19`, explicitly *"reflecting the continuous nature of fibromyalgia symptom severity rather than the existence of sharply separated clinical categories"* | `k = 2` Silhouette (`0.2743`) > `k = 3` (`0.2291`); computed from deposit: unscaled A-vs-B `CP1` `r = 0.9999` and within-A `CP1 vs CP3` `r = 0.9992`, z-scored `CP1` A-vs-B `r = -0.0661` (`-0.3978` internal); unimodal 5D Gaussian mean Jaccard `0.767 ± 0.077` vs real `0.779`; `validation_metrics.csv` lists `0.92/0.88/0.95`; Cell 0 reorders `cluster_centers_` without `labels_` | Aligns with the authors' own continuous-spectrum interpretation; table/file values differ |
| Observational open-label design | Explicitly discloses lack of sham/control arm and observational selection bias; describes Zenodo archive as the *"minimal dataset necessary to replicate the findings, fully anonymized"* | Paired `T1 -> T3` FIQ, fatigue, WPI, and sleep scores in `reproduce.py` improve across all baseline strata in both cohorts (all Wilcoxon `p < 0.05` for FIQ) | Open-label registry improvement holds in `reproduce.py`; causal rTMS attribution cannot be established |

## 2. Severe-Cluster (`CP3`) Persistence Sensitivity (`T1 -> T3`)

Table 6 in the article prints percentages only (about `15%` and `30%`) and no significance test; the authors describe transition patterns as comparable across cohorts. To prevent reconstructing or subtracting underlying numerator–denominator counts across filters, persistence rates below are reported strictly as whole-number percentages without confidence intervals, derived Fisher p-values are rounded to one significant figure, and only one restored-cohort specification (frozen model) is reported.

| Cohort & curation specification | Persistence `%` (whole-number, derived) | Derived Fisher `p` (1 sig. fig.; not in paper) |
|---|---:|---|
| Cohort A processed (published asymmetric filter) | `15%` | Reference (derived `p ≈ 0.05` vs Cohort B) |
| Cohort B processed (published; keeps static fatigue) | `30%` | Derived `p ≈ 0.05` vs processed Cohort A |
| **Cohort A restored (+30 patients, frozen model)** | **`26%`** | **`p ≈ 0.04`** vs processed A; **`p ≈ 0.7`** vs Cohort B |
| Cohort B with symmetric static-fatigue filter | `< 5` remaining (exact rate suppressed) | Exact count, rate, and `p`-value suppressed to prevent small-cell back-calculation |

## 3. Published Table 4 vs. Paired `T1 -> T3` Trajectories in `reproduce.py` (`FIQ Total Score`)

| Baseline cluster (`CP_T1`) | Published Table 4 (`"Baseline" -> "Final"`, `%`) | Cell 9 `T2` cross-sectional mean | Paired Cohort A processed (`T1 -> T3`, `%`, Wilcoxon `p`) | Paired Cohort A restored (`+30` total, `T1 -> T3`, `%`) | Paired Cohort B (`T1 -> T3`, `%`, Wilcoxon `p`) |
|---|---|---:|---|---|---|
| `CP1` (Low) | `46.61 -> 41.19` (`-11.63%`) | `46.61` | `57.71 -> 41.65` (**`-27.83%`**, `p < 0.05`) | `57.80 -> 42.26` (`-26.89%`) | `61.67 -> 42.93` (**`-30.39%`**, `p < 0.05`) |
| `CP2` (Moderate) | `69.87 -> 50.14` (`-28.24%`) | `69.87` | `72.82 -> 49.22` (`-32.41%`, `p < 0.05`) | `73.02 -> 50.83` (`-30.39%`) | `72.59 -> 57.26` (`-21.11%`, `p < 0.05`) |
| `CP3` (High) | `75.93 -> 55.45` (`-26.97%`) | `75.93` | `79.38 -> 56.39` (`-28.96%`, `p < 0.05`) | `80.22 -> 60.64` (`-24.41%`) | `76.47 -> 61.61` (`-19.43%`, `p < 0.05`) |

- Kruskal–Wallis across `CP1–CP3` on individual percentage FIQ change (computed by `reproduce.py`, not separately re-derived outside this script): Cohort A processed `H = 1.975, p = 0.3726`; Cohort A restored `H = 3.541, p = 0.1702`; Cohort B `H = 2.066, p = 0.3558`.
- All 12 of 12 published Table 4 `"Baseline"` cells (`FIQ`, `Fatigue_SSS`, `WPI_TOTAL`, `Sleep_SSS` across `CP1–CP3`) match Cell 9's cross-sectional `T2` cluster means to `0.00`, and all `4 of 4` `CP1` `"Final"` cells match cross-sectional `T3` cluster means to `0.00`.

## 4. Clustering Diagnostics, Centroid Correlations & Power (`MDE80`)

| Diagnostic | Observed value (`Zenodo 20272363`) | Context |
|---|---|---|
| Silhouette width (`k = 2..6`, standardized Cohort A `n = 268`) | `k=2: 0.2743`, `k=3: 0.2291`, `k=4: 0.2156`, `k=5: 0.2233`, `k=6: 0.2183` | Peaks at `k = 2`; weak separation (`< 0.25`) for `k >= 3` |
| Unscaled centroid `r` (computed from deposit; not in article text) | A vs B: `CP1: 0.9999`, `CP2: 0.9998`, `CP3: 1.0000`; opposite `CP1 vs CP3` within A: `0.9992` | Driven by `FIQ` (`57–80`) dwarfing `0–3` `SSS` scores |
| Z-scored centroid `r` (A scaler / internal B scaler) | `CP1: -0.0661` / `-0.3978`; `CP2: +0.9094` / `+0.9814`; `CP3: +0.7684` / `+0.9151` | Scale-free `CP1` correlation flips negative |
| Bootstrap Jaccard (100 resamples, real vs unimodal 5D Gaussian null) | Real Cohort A: `CP1 0.816`, `CP2 0.718`, `CP3 0.803` (`mean = 0.779`) vs 10 null draws **`0.767 ± 0.077`** (`0.659–0.878`) | `validation_metrics.csv` lists `0.92 / 0.88 / 0.95` (article text prints mean `0.776 ± 0.14`, `CP1 0.707 ± 0.18`, `CP3 0.826 ± 0.10`) |
| External algorithm & re-execution agreement | PAM K-medoids (Gower) `ARI = 0.3588` (article text prints `0.19`); K-means++ re-run `ARI = 1.0000` (article text prints `0.76`) | Cell 0 reordered `cluster_centers_` (`[0, 2, 1]`) without reordering `labels_` |
| Statistical power (`80%`, two-sided `alpha = 0.05`) | `CP3` persistence between published severe clusters detects only large gaps (`> 20` percentage points); within-stratum paired tests are powered for small-to-moderate within-patient changes | Exact sub-cluster denominators and sub-cluster power values omitted to prevent small-cell back-calculation |
