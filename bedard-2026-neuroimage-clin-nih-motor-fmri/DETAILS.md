# Bedard, Hallett, Nath & Walitt / NIH (2026, *NeuroImage: Clinical*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13471709` JATS XML (`DOI 10.1016/j.nicl.2026.104041`) and ClinicalTrials.gov REST API v2 records (`NCT02669212`, `NCT04573062`). Elsevier/PMC supplementary files (`mmc1–mmc4`) were not retrievable as valid documents and were not bypassed. Zero `0/N` assertions, counts below five or small-complement counts, and zero Table 1 individual min–max ranges are printed.

## 1. Table 5 ROI BOLD Analysis: Uncorrected `F(1, 34)` P-Values vs BH-FDR

Methods (MRI section) states: *"We used the same two-way ANOVA function (fitlme in Matlab)... We also used a p ≤ 0.05 and corrected for multiple comparisons with FDR. We formed ROI (Fig. 6A) in the bilateral primary motor cortex, pre-motor cortex, supplementary motor area, and somatosensory cortex (M1, PM, SMA, SS, respectively)."* Every printed p-value in Table 5 equals the raw uncorrected F-distribution tail probability:

| ROI | `F(1, 34)` Group | Printed `p` | Exact raw `p` | BH `q` (8 ROIs) | BH `q` (4 right ROIs) | BH `q` (all 24 tests) | `Group × Block` `p` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `R SS` | 5.69 | 0.02 | 0.0228 | 0.1129 | 0.0565 | 0.3387 | 0.74 |
| `R SMA` | 5.17 | 0.03 | 0.0294 | 0.1129 | 0.0565 | 0.3387 | 0.75 |
| `R M1` | 4.45 | 0.04 | 0.0423 | 0.1129 | 0.0565 | 0.3387 | 0.96 |
| `L SMA` | 2.98 | 0.09 | 0.0934 | 0.1599 | — | 0.4798 | 0.90 |
| `L SS` | 2.86 | 0.10 | 0.1000 | 0.1599 | — | 0.4798 | 0.36 |
| `R PM` | 1.95 | 0.17 | 0.1716 | 0.2288 | 0.1716 | 0.5659 | 0.59 |
| `L M1` | 1.52 | 0.23 | 0.2261 | 0.2584 | — | 0.6029 | 0.50 |
| `L PM` | 1.17 | 0.29 | 0.2870 | 0.2870 | — | 0.6888 | 0.71 |

Result: 0 of 8 ROIs survive 5% BH-FDR (`min q = 0.1129`), 0 of 4 right-hemisphere ROIs survive (`min q = 0.0565`), and 0 of 24 Table 5 tests survive (`min q = 0.3387`). All 8 `Block` main effects (`p = 0.16–0.97`), all 8 `Group × Block` interactions (`p = 0.36–0.96`), and all `1st -> Bn` group contrasts (`all p > 0.23`) are null.

## 2. Whole-Brain `3dLME` Cluster-Defining Threshold & Triple Confounding

- **Whole-brain `3dLME` (`p <= 0.05`, `>= 201` voxels):** AFNI's AutoCorrelation Function (`ACF`) avoids the Gaussian-smoothness bug (Eklund et al., 2016), yet a liberal voxelwise cluster-defining threshold of `p <= 0.05` inflates cluster false-positive rates and merges distinct regions (Woo et al., 2014; Cox et al., 2017). Here, the authors had to slice merged `Group × Block` clusters manually along `z >= 7`, `z <= -7`, and `z = 19` planes to separate thalamus from cerebellum and middle temporal gyrus from temporoparietal junction. (Peak interaction F-values in Table 4 reach `F = 4.79–7.30`, `p = 0.001` to `3e-5`, whereas Table 3 main-effect peaks include `R MTG F = 4.36, p = 0.04` and `Mid-Cingulate F = 5.59, p = 0.02`.)
- **Unequal cumulative physical workload at `Bn`:** Controls reached `Bn` (last successful 50% MVC block) at block `12.0 ± 2` (SEM) versus `4.9 ± 1` in ME/CFS (`t(32) = 3.39, p = 0.002`) — 2.45× more 30-second isometric grip blocks before `Bn`. At workload-matched Block 1, groups did not differ in grip force (`p = 0.95`), MVC (`p = 0.78`), EEG power across all four bands (`p = 0.09–0.63`), BOLD, or CMC.
- **MRI sequence & cohort imbalance:** 5 of 19 controls (26.3%) came from a separate post-COVID-19 convalescence natural history protocol (`NCT04573062`) and were scanned with a multi-echo (`TE = 19, 38.21, 57.42 ms`), multiband-3, `2.5 mm³` (resampled to `3.5 mm³`), `TR = 2.1 s`, 60° flip-angle sequence rather than the single-echo (`TE = 30 ms`, `3.5 mm³`, `TR = 2.0 s`, 70°) protocol. Multi-echo acquisition alters temporal signal-to-noise ratio and variance, which a linear mean-offset covariate does not remove from `Group × Block` interaction slopes.
- **SSRI/SNRI medication subgroup power (`n = 9` on vs `n = 6` off ME/CFS):** 9 of 15 ME/CFS patients continued centrally acting SSRI/SNRI medications during scanning. Comparing 9 versus 6 participants (`df = 13`, two-sided `alpha = 0.05`) gives exact `MDE80 = 1.598 SD`, with only 14.2% power at `d = 0.5`, 29.0% power at `d = 0.8`, and 42.0% power at `d = 1.0`.

## 3. Satterthwaite REML Calibration & Minor Statcheck Notes

- **`fitlme` Satterthwaite degrees of freedom are VALID:** Analytical REML Fisher-information calculations in `reproduce.py` verify that for a reference-coded `Group` contrast at Block 1 (combining between-subject and within-subject variance), exact Satterthwaite denominator df ranges from `35.3` (at `ICC = 0.90`) to `74.7` (`ICC = 0.50`) and `149.5` (`ICC = 0.10`), smoothly producing `df2 = 31–35` across outcomes. We therefore do not fault `F(1, 34)` or `F(1, 35)`.
- **Minor reporting discrepancies (none overturns main conclusions alone):**
  - Table 1 Age (`41.3 ± 13` vs `39.5 ± 12`, `n = 19 vs 15`) computes `t(32) = 0.415, p = 0.681` versus printed `t(32) = 1.08, p = 0.29` (Education `t = 1.65, p = 0.11` and Sex Pearson `χ² = 0.33, p = 0.56` match cleanly).
  - VAS physical fatigue swaps subgroup dfs: ME/CFS (`n = 10`, `df = 9`) prints `t(12) = 2.82, p = 0.02` (exact `df = 9` `p = 0.0200`) and HV (`n = 13`, `df = 12`) prints `t(9) = 3.95, p = 0.003` (exact `df = 9` `p = 0.0034`).
  - Non-significant CMC Group F-to-p slips: `F(1, 34) = 1.89` printed `p = 0.14` (exact `0.1782`); `F = 1.56` printed `0.20` (`0.220`); `F = 0.06` printed `0.83` (`0.808`).

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC13471709`:
- Low sample size & two MRI protocols (*Limitations*): *"The most important limitation of our work relates to the low number of participants. Other limitations include the heterogeneity of the ME/CFS diagnosis and the two different MRI protocols for the HV. While we have included a covariate to account for the two different MRI protocols, it remains an extra source of variability."*
- Medication continuation & prior-study overlap (*Limitations*): *"Medication with centrally acting effects (e.g., SSRI/SNRIs) were continued during the study for nine ME/CFS, but the results of these nine ME/CFS were not significantly different than the other six ME/CFS..."* The authors also disclose that most ME/CFS participants overlapped with Walitt et al. (2024).
- Non-causal design (*Discussion*): *"our methods (e.g., task design, neuroimaging) cannot establish a direct causation between brain and muscles responses and central fatigue."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):
- Main cohort (`19` vs `15`): `MDE80 d = 0.998 SD` | VAS subset (`13` vs `10`): `1.236 SD` | SSRI/SNRI subgroup (`9` vs `6`): `1.598 SD`.
