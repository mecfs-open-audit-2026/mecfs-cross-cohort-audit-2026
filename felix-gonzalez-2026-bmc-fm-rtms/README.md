# Felix-Gonzalez et al. (2026): rTMS Longitudinal Fibromyalgia Phenotyping Audit

Paper: Felix-Gonzalez, Gomez-Arguelles & Maestu-Unturbe, *BMC Medical Informatics and Decision Making* (Aug 5, 2026), [DOI 10.1186/s12911-026-03740-6](https://doi.org/10.1186/s12911-026-03740-6) (`PMC13726113`, PMID `42972570`).  
Public data & code: [`Zenodo 20272363`](https://doi.org/10.5281/zenodo.20272363) (`fibromyalgia-rTMS-trajectories` v1.0.2; raw 3,568-row and cleaned 2,349-row registry CSVs, both Jupyter notebooks, and validation tables) and *BMC* `MOESM1–2`.  
Research use only; not clinical advice.

**Verdict:** Not supported (phenotype persistence and differential-response claims; overall open-label symptom improvement holds) — the curation notebook deletes patients with unchanging fatigue only in Cohort A (30 patients), and restoring them lifts Cohort A severe-cluster persistence from 14.7% to 26.3% (p = 0.043), removing the gap versus Cohort B (30.0%, p = 0.705); all 12 of 12 Table 4 "Baseline" values are mid-treatment (`T2`) cross-sectional cluster means rather than true baseline means, and true paired tracking shows similar 19%–32% FIQ gains across all baseline strata (Kruskal–Wallis p = 0.17–0.37), while clustering diagnostics match a single continuous severity spectrum.

## Summary

Felix-Gonzalez et al. clustered registry patients receiving low-intensity rTMS for fibromyalgia into three symptom phenotypes (`CP1` low, `CP2` moderate, `CP3` severe), reporting that Cohort A had half Cohort B's severe-cluster persistence (14.7% versus 30.0%) and that `CP2` responded far better than `CP1` (-28.2% versus -11.6% FIQ). Re-running the public notebooks on the raw Zenodo registry file traces both claims to coding and tabulation errors. First, contrary to Methods, the zero-variance fatigue exclusion was applied only to Cohort A, deleting 30 Cohort A patients while leaving about a fifth of Cohort B patients (20.6%) with constant fatigue across sessions; restoring those 30 patients eliminates the persistence gap (26.3% versus 30.0%, p = 0.705). Second, every "Baseline" cell in Table 4 matches intermediate-visit (`T2`) cross-sectional cluster averages rather than baseline (`T1`) scores; under true paired baseline-to-final tracking, `CP1` improves by 27.8% in Cohort A and 30.4% in Cohort B, with no significant difference across phenotypes.

## Main findings

Re-executing `01_Data_Curation_Fin.ipynb` reproduces exact attrition from 3,568 raw rows to 2,349 cleaned rows (Cohort A 268 patients, Cohort B 97, Cohort C 916). Cohort splitting occurs before clinical filtering, and the zero-variance fatigue rule (`std(fatigue) == 0`) runs exclusively on `Group A`, removing 30 Cohort A patients (94 rows) while Cohort B keeps about a fifth of its patients (20.6%) who had unchanging fatigue across sessions. Restoring those 30 Cohort A patients raises Cohort A `CP3` persistence from 14.7% (95% CI 9.0%–23.2%) to 26.3% (95% CI 19.1%–35.1%; Fisher p = 0.043 versus cleaned Cohort A; refitted K-means++ 27.4%, 95% CI 20.1%–36.3%) and erases the difference against Cohort B (30.0%, 95% CI 19.1%–43.8%; Fisher p = 0.705). Conversely, applying the static-fatigue filter symmetrically to Cohort B leaves fewer than 5 patients remaining in `CP3` (exact count, percentage, and p-value suppressed to prevent small-cell back-calculation), removing the reported Cohort B excess.

| Audit check (`Zenodo 20272363`, Cohorts A & B) | Paper reported | Re-analysis on public files | Assessment |
|---|---|---|---|
| Cohort A vs B `CP3` persistence (`T1 -> T3`) | A `14.7%` vs B `30.0%` (`p = 0.048`) | Restoring 30 Cohort A patients: A **`26.3%`** (`95% CI 19.1%–35.1%`, `p = 0.043`; refit `27.4%`, `20.1%–36.3%`) vs B `30.0%` (`19.1%–43.8%`, **`p = 0.705`**) | Created by Cohort-A-only filter |
| Table 4 `"Baseline"` & `CP1` FIQ change | `CP1` `46.61 -> 41.19` (`-11.6%`); `CP2` `-28.2%` | `12/12` `"Baseline"` cells equal cross-sectional `T2`; paired `T1 -> T3` `CP1` improves **`-27.83%`** (A, `p = 1.05e-9`) and **`-30.39%`** (B, `p = 3.05e-4`) | Intermediate `T2` substituted for `T1` |
| Between-phenotype difference in `%` FIQ change | Claims `CP2` uniquely responsive | Kruskal–Wallis across `CP1–CP3`: A cleaned `p = 0.373`, A restored `p = 0.170`, B `p = 0.356` | No differential response across strata |
| Cluster separation & centroid `r = 0.9999` | `k = 3`, centroid `r = 0.9999`, Jaccard `0.707–0.826` | `k = 2` Silhouette (`0.274`) > `k = 3` (`0.229`); unscaled `CP1 vs CP3` `r = 0.9992`; z-scored `CP1` A-vs-B **`r = -0.066`** (`-0.398` internal) | Scale dominance; weak separation |
| Unimodal Gaussian null & file mismatches | Jaccard `~0.78`; `validation_metrics.csv` `0.88–0.95` | Unimodal 5D Gaussian mean Jaccard **`0.767 ± 0.077`** (real `0.779`); `validation_metrics.csv` contradicts text (`0.707–0.826`) | Consistent with a unimodal continuum |

All 12 of 12 published Table 4 "Baseline" values equal Cell 9's cross-sectional intermediate-visit (`T2`) cluster means (and all 4 `CP1` "Final" cells equal cross-sectional `T3` means), lowering `CP1` Baseline FIQ from Table 2's true `T1` mean (57.71) to 46.61. Under true paired `T1 -> T3` tracking by baseline cluster, `CP1` improves by -27.83% in Cohort A (p = 1.05e-9; -26.89% restored) and -30.39% in Cohort B (p = 3.05e-4, the largest gain in Cohort B), with no Kruskal–Wallis difference across `CP1–CP3` in any cohort (p = 0.170 to 0.373). In addition, a small number of trajectories may be merged in the processing notebook.

Clustering diagnostics likewise point to one continuous severity gradient rather than three discrete subtypes. Silhouette width peaks at k = 2 (0.2743) rather than k = 3 (0.2291). Because FIQ (57–80) dwarfs the 0–3 symptom subscales, unscaled centroid correlations stay near 1.0 even between opposite clusters (`CP1` versus `CP3` within Cohort A: r = 0.9992); z-scoring reverses `CP1` A-versus-B centroid correlation from +0.9999 to -0.0661 (-0.3978 under internal Cohort B standardization). Single-cluster unimodal 5D Gaussian draws matched to Cohort A's covariance give mean bootstrap Jaccard 0.767 ± 0.077 across 10 draws (range 0.659–0.878), matching the real Cohort A mean (0.779). In addition, `results/tables/validation_metrics.csv` prints Jaccard 0.92, 0.88, and 0.95 (conflicting with the paper's 0.707, 0.795, 0.826), Cell 0 reorders `cluster_centers_` without reordering `labels_` (order `[0, 2, 1]`), and deterministic K-means++ re-runs yield ARI 1.000 versus the text's 0.76.

## What holds up and limits

Large open-label paired FIQ improvements (-19% to -32%, all Wilcoxon p <= 3.1e-4) hold across every baseline severity stratum in both Cohorts A and B. The authors deserve clear credit for releasing raw and cleaned CSVs plus full notebooks openly, stating that an uncontrolled registry cannot establish causal rTMS efficacy, and transparently noting low K-medoids agreement (`ARI = 0.196` in `MOESM1`; 0.359 in our Gower PAM run) as evidence of a symptom continuum. At 80% power (`MDE80`, two-sided alpha = 0.05), comparing `CP3` persistence between the two published severe clusters from 30% detects only large gaps (±23.8 percentage points), and paired within-stratum `MDE80` values are Cohen's dz = 0.342 in Cohort A low-severity patients and 0.404 in Cohort B severe patients (sub-cluster denominators are omitted throughout to avoid small-cell back-calculation).

## Questions for the authors

1. Will the authors update the Methods text and Cohort A versus B persistence comparison given that `01_Data_Curation_Fin.ipynb` excludes static-fatigue patients only in Cohort A and symmetric handling removes the gap (26.3% versus 30.0%, p = 0.705)?
2. Will the authors revise Table 4 and the differential-response claim given that all 12 "Baseline" cells match cross-sectional `T2` means while true paired `T1 -> T3` tracking shows `CP1` improving by 27.8%–30.4% with no significant between-cluster difference?
3. How does `results/tables/validation_metrics.csv` (0.92, 0.88, 0.95) reconcile with the text (0.707, 0.795, 0.826), and do standardized centroid checks and unimodal null benchmarks alter the three-phenotype framing?

## Reproduce

Runs cold in about 11 seconds (~292 MiB peak RSS), downloading the 1.2 MB Zenodo archive live and recomputing all checks directly from the raw/cleaned CSVs and notebooks. Zero raw patient IDs, record numbers, persistence numerator–denominator pairs, `< 5` counts, `< 5` complements, or `< 5` count deltas are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python felix-gonzalez-2026-bmc-fm-rtms/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
