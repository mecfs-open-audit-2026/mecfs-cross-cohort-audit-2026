# Felix-Gonzalez et al. (2026, *BMC Med Inform Decis Mak*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from `Zenodo 20272363` (`fibromyalgia-rTMS-trajectories` v1.0.2; `DOI 10.1186/s12911-026-03740-6`, `PMC13726113`). Zero raw patient IDs, clinic codes, record numbers, persistence numerator–denominator pairs, `< 5` counts, `< 5` complements, or `< 5` side-by-side total deltas are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC13726113`) claim or disclosure | Independent verification on `Zenodo 20272363` | Assessment |
|---|---|---|---|
| Preprocessing order & static-fatigue filter | Methods states all preprocessing occurred prior to cohort stratification and excluded patients with zero variance in fatigue | `01_Data_Curation_Fin.ipynb` stratifies cohorts in Phase 2 before age/clinical filtering, and restricts `std(fatigue) == 0` solely to `Group A` (`30` patients / `94` rows removed; Cohort B retains `20.6%` with constant fatigue across sessions) | Asymmetric filter creates the Cohort A vs B `CP3` persistence gap |
| Table 4 longitudinal response | Reports `CP1` FIQ `46.61 -> 41.19` (`-11.6%`) vs `CP2` `69.87 -> 50.14` (`-28.2%`) and `CP3` `75.93 -> 55.45` (`-27.0%`) | `12/12` `"Baseline"` values match Cell 9 cross-sectional `T2` means (`4/4` `CP1` `"Final"` match cross-sectional `T3`); true paired `T1 -> T3` `CP1` improves `-27.83%` (A) and `-30.39%` (B); Kruskal–Wallis across `CP1–CP3` `p = 0.170–0.373` | Differential-response narrative is an artifact of `T2` substitution |
| Cluster discreteness & reproducibility | Reports centroid `r = 0.9999`, Jaccard `0.707–0.826`, deterministic ARI `0.76`; fairly discloses K-medoids `ARI = 0.196` reflecting a continuum | `k = 2` Silhouette (`0.2743`) > `k = 3` (`0.2291`); unscaled `CP1 vs CP3` `r = 0.9992`; z-scored `CP1` A-vs-B `r = -0.0661` (`-0.3978` internal); unimodal 5D Gaussian mean Jaccard `0.767 ± 0.077` vs real `0.779`; `validation_metrics.csv` lists `0.92/0.88/0.95`; Cell 0 reorders `cluster_centers_` without `labels_` | Data fit a continuous severity spectrum rather than discrete phenotypes |
| Observational open-label design | Explicitly discloses lack of sham/control arm and observational selection bias | True paired `T1 -> T3` FIQ, fatigue, WPI, and sleep scores improve significantly across all baseline strata in both cohorts (`p <= 3.1e-4` for FIQ) | Open-label registry improvement holds; causal rTMS attribution cannot be established |

## 2. Severe-Cluster (`CP3`) Persistence Sensitivity (`T1 -> T3`)

Each persistence estimate is reported once as a percentage with its 95% Wilson confidence interval (numerator–denominator pairs are omitted to prevent subtraction-based recovery of small cells across filters).

| Cohort & curation specification | Persistence `%` (`95%` Wilson CI) | Exact Fisher `p` (vs comparison) |
|---|---:|---|
| Cohort A cleaned (published asymmetric filter) | `14.7%` (`9.0%–23.2%`) | Reference (`p = 0.0477` vs Cohort B; chi-square `0.0290`) |
| Cohort B cleaned (published; keeps static fatigue) | `30.0%` (`19.1%–43.8%`) | `0.0477` vs depured Cohort A |
| **Cohort A restored (+30 patients, frozen model)** | **`26.3%`** (`19.1%–35.1%`) | **`0.0430`** vs depured A; **`0.7045`** vs Cohort B (chi-square `0.6264`) |
| **Cohort A restored (+30 patients, refitted K-means++)** | **`27.4%`** (`20.1%–36.3%`) | Confirms result does not depend on keeping frozen centroids |
| Cohort B with symmetric static-fatigue filter | `< 5` remaining (exact rate suppressed) | Exact count, rate, and `p`-value suppressed to prevent small-cell back-calculation |

## 3. Published Table 4 vs. True Paired `T1 -> T3` Trajectories (`FIQ Total Score`)

| Baseline cluster (`CP_T1`) | Published Table 4 (`"Baseline" -> "Final"`, `%`) | Cell 9 `T2` cross-sectional mean | True paired Cohort A cleaned (`T1 -> T3`, `%`, Wilcoxon `p`) | True paired Cohort A restored (`+30` total, `T1 -> T3`, `%`) | True paired Cohort B (`T1 -> T3`, `%`, Wilcoxon `p`) |
|---|---|---:|---|---|---|
| `CP1` (Low) | `46.61 -> 41.19` (`-11.63%`) | `46.61` | `57.71 -> 41.65` (**`-27.83%`**, `1.05e-9`) | `57.80 -> 42.26` (`-26.89%`) | `61.67 -> 42.93` (**`-30.39%`**, `3.05e-4`) |
| `CP2` (Moderate) | `69.87 -> 50.14` (`-28.24%`) | `69.87` | `72.82 -> 49.22` (`-32.41%`, `1.13e-16`) | `73.02 -> 50.83` (`-30.39%`) | `72.59 -> 57.26` (`-21.11%`, `6.79e-6`) |
| `CP3` (High) | `75.93 -> 55.45` (`-26.97%`) | `75.93` | `79.38 -> 56.39` (`-28.96%`, `3.27e-15`) | `80.22 -> 60.64` (`-24.41%`) | `76.47 -> 61.61` (`-19.43%`, `1.31e-7`) |

- Kruskal–Wallis across `CP1–CP3` on individual percentage FIQ change: Cohort A cleaned `H = 1.975, p = 0.3726`; Cohort A restored `H = 3.541, p = 0.1702`; Cohort B `H = 2.066, p = 0.3558`.
- All 12 of 12 published Table 4 `"Baseline"` cells (`FIQ`, `Fatigue_SSS`, `WPI_TOTAL`, `Sleep_SSS` across `CP1–CP3`) match Cell 9's cross-sectional `T2` cluster means to `0.00`, and all `4 of 4` `CP1` `"Final"` cells match cross-sectional `T3` cluster means to `0.00`.

## 4. Clustering Diagnostics, Centroid Correlations & Power (`MDE80`)

| Diagnostic | Observed value (`Zenodo 20272363`) | Context |
|---|---|---|
| Silhouette width (`k = 2..6`, standardized Cohort A `n = 268`) | `k=2: 0.2743`, `k=3: 0.2291`, `k=4: 0.2156`, `k=5: 0.2233`, `k=6: 0.2183` | Peaks at `k = 2`; weak separation (`< 0.25`) for `k >= 3` |
| Unscaled centroid `r` (Cohort A vs B; `CP1` vs `CP3` within A) | `CP1: 0.9999`, `CP2: 0.9998`, `CP3: 1.0000`; opposite `CP1 vs CP3: 0.9992` | Driven by `FIQ` (`57–80`) dwarfing `0–3` `SSS` scores |
| Z-scored centroid `r` (A scaler / internal B scaler) | `CP1: -0.0661` / `-0.3978`; `CP2: +0.9094` / `+0.9814`; `CP3: +0.7684` / `+0.9151` | Scale-free `CP1` correlation flips negative |
| Bootstrap Jaccard (100 resamples, real vs unimodal 5D Gaussian null) | Real Cohort A: `CP1 0.816`, `CP2 0.718`, `CP3 0.803` (`mean = 0.779`) vs 10 null draws **`0.767 ± 0.077`** (`0.659–0.878`) | `validation_metrics.csv` lists `0.92 / 0.88 / 0.95` (contradicting text `0.707 / 0.795 / 0.826`) |
| External algorithm & re-execution agreement | PAM K-medoids (Gower) `ARI = 0.3588` (published `SF1` `0.196`); K-means++ re-run `ARI = 1.0000` (published text `0.76`) | Cell 0 reordered `cluster_centers_` (`[0, 2, 1]`) without reordering `labels_` |
| Exact `MDE80` (`80%` power, two-sided `alpha = 0.05`) | `CP3` persistence between published severe clusters (from `30%`): `±23.8 pp`; paired `dz`: Cohort A `CP1` `0.342`, Cohort B `CP3` `0.404` (sub-cluster denominators omitted) | Only large persistence gaps were powered between cohorts |
