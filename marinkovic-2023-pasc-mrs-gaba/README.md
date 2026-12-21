# Marinkovic et al. (2023, *Brain Sciences*) — Occipital MEGA-PRESS `1H-MRS` `GABA+` & `Glx` Audit in PASC

- **Publication:** Marinkovic et al., *"Cortical GABA Levels Are Reduced in Post-Acute COVID-19 Syndrome"*, *Brain Sciences* (2023), DOI [`10.3390/brainsci13121666`](https://doi.org/10.3390/brainsci13121666), [`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/).
- **Public Upstream Data (Auto-Downloaded Live, `~5 s`, `26 KB`):** Individual-level workbook (`marinkovic_2023_data.xlsx`, `N = 38`: `18` PASC vs `20` controls, `73` variables) verified dynamically via the NCBI [`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/) XML Data Availability link (`https://stbil.sdsu.edu/data/marinkovic_2023_data.xlsx`).

---

## Plain-English Summary

Marinkovic et al. (*Brain Sciences*, 2023) used occipital cortex MEGA-PRESS `1H-MRS` in an exploratory small cohort of `38` young adults (`18` post-acute COVID-19 syndrome [PASC] vs `20` controls) and reported reduced cortical `GABA+/water` (`F = 6.15, p = 0.018`) after adjusting for gray-matter ratio, sex, and alcohol consumption. Re-analyzing the authors' released individual-level spreadsheet highlights three concrete sensitivity points behind that small-sample estimate: (1) **unadjusted `GABA+/water` is not statistically significant (`stdb = -0.535 [-1.19, +0.13]`, `OLS p = 0.1005`, `Welch p = 0.1155`, `HC3 p = 0.1125`)**, and the adjusted `p = 0.019` emerges only after conditioning on **`2.64×` higher alcohol intake in the PASC group (`4.45` vs `1.69` drinks/weekly day, `Welch p = 0.0313`)**, failing Leave-One-Out robustness (`LOO max p = 0.0808`); (2) **adding even a single deposited spectral fit-error metric (`GABAFitError/water`, which correlates `rho = -0.660, p = 0.0029` with `GABA+/w` inside PASC) to the paper's exact 4-parameter model cuts the `GABA+/w` estimate by `62%` to non-significance (`stdb = -0.297 [-0.88, +0.29], p_ols = 0.2825, p_hc3 = 0.3176`)** (adding all three deposited spectral QC terms gives `-0.329 [-1.01, +0.35], p_hc3 = 0.3442`; full tissue + QC `M4` gives `-0.344 [-1.03, +0.34], p_hc3 = 0.3241`); and (3) **within the `9` PASC participants with recorded sleep-aid use (`PSQI_meds`), sleep-aid use correlates with lower `GABA+/w` (`rho = -0.822, p = 0.0066`)**, and adjusting for or restricting to sleep-aid-free participants moves the estimate near zero with wide confidence intervals given the small subset (`M1 + PSQI_meds`, `n = 29`: `+0.167 [-0.46, +0.79], p_hc3 = 0.6013`; unadjusted `M0` in `PSQI_meds == 1`, `n = 26`: `-0.161 [-1.16, +0.84], p_hc3 = 0.7526`), while occipital `Glx/water` trends modestly negative (`Hedges' g = -0.362, Welch p = 0.2600`) and `Glx/GABA+` is null across all models. Taken together, this `N = 38` exploratory dataset does not establish a spectral-QC-robust reduction in cortical `GABA+` or elevation in `Glx` in PASC. *(Research use only — not clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Cohort integrity: `N = 38` (`18` PASC vs `20` controls, verified from post-COVID `weeks`), `0` duplicate MRS spectra, voxel tissue sums `0.990–1.010`.
  - Unadjusted `GABA+/w` is non-significant (`5.263` vs `5.593`, `Hedges' g = -0.536`, `stdb = -0.535 [-1.19, +0.13]`, `OLS p = 0.1005`, `Welch p = 0.1155`, `HC3 p = 0.1125`, `5,000× Freedman-Lane p = 0.0992`).
  - Alcohol intake is `2.64×` higher in PASC (`4.452` vs `1.688` drinks/weekly day, `Welch p = 0.0313`), producing the paper's adjusted `M1` result (`stdb = -0.784 [-1.52, -0.05], p_ols = 0.0192, p_hc3 = 0.0363, LOO max p = 0.0808`).
  - Within PASC (`n = 18`), `GABA+/w` correlates negatively with `GABAFitError/water` (`rho = -0.660, p = 0.0029`) and positively with `NAAFWHM` (`rho = +0.514, p = 0.0289`), and negatively with `PSQI_meds` (`n = 9`, `rho = -0.822, p = 0.0066`), while showing no significant association with `Fatigue` (`rho = +0.202, p = 0.4224`) or `brain_fog` (`rho = -0.257, p = 0.3742`).
  - Parsimonious spectral QC adjustment (`M1 + GABAFitError/water`, `5` parameters on `N = 38`) reduces `GABA+/w` by `62%` to `-0.297 [-0.88, +0.29]` (`p_ols = 0.2825, p_hc3 = 0.3176, p_fl5k = 0.2869`); `M1 + 3QC` gives `-0.329 [-1.01, +0.35]` (`p_hc3 = 0.3442`); and `M4_FullQC` gives `-0.344 [-1.03, +0.34]` (`p_ols = 0.2663, p_hc3 = 0.3241, p_fl5k = 0.2639`).
  - In the `PSQI_meds` subsets (small `n`, wide CIs), `M1 + PSQI_meds` (`n = 29`: `9/20`) gives `+0.167 [-0.46, +0.79]` (`p_hc3 = 0.6013`), unadjusted `M0` in `PSQI_meds == 1` (`n = 26`: `6/20`) gives `-0.161 [-1.16, +0.84]` (`p_hc3 = 0.7526`), and `M7_NoSleepMeds` (`n = 26`) gives `+0.274 [-0.97, +1.52]` (`p_hc3 = 0.6660`).
  - Occipital `Glx/w` trends negative (`g = -0.362, Welch p = 0.2600`; `M1+3QC stdb = -0.669, p_hc3 = 0.2491`) and `Glx/GABA+` is null across all models (`p_hc3 = 0.4046–0.7444`).
- **Remains open (not established by this check):**
  - Because `N = 38` is a small exploratory sample and `PSQI_meds` is recorded for only `9/18` PASC participants (`20/20` controls), confidence intervals under covariate adjustment and medication-free restriction are wide (e.g., `M1 + GABAFitError/water` `[-0.88, +0.29]`) and do not exclude a modest difference in either direction.
  - Because the study sampled a single occipital voxel in `38` young adults (mean age `~24`), a null result here does not exclude region-specific neurotransmitter alterations in larger, QC-matched, medication-screened cohorts or in frontal/anterior cingulate regions.

## Specific Questions for Authors / Reviewers

1. **Spectral fit-error confounding:** Because `GABA+/water` correlates `rho = -0.660 (p = 0.0029)` with `GABAFitError/water` and `rho = +0.514 (p = 0.0289)` with `NAAFWHM` within PASC, and adding `GABAFitError/water` alone to the paper's `M1` model attenuates the PASC `GABA+/w` estimate from `-0.784 (p = 0.019)` to `-0.297 (p = 0.283)`, were spectral fit-error and linewidth covariates tested in the primary analysis?
2. **Alcohol suppressor & Leave-One-Out sensitivity:** Given that unadjusted `GABA+/w` is non-significant (`p = 0.101–0.116`) and the paper's adjusted `p = 0.019` depends on conditioning on a `2.64×` baseline imbalance in weekly alcohol intake (`p = 0.031`) while failing Leave-One-Out exclusion (`LOO max p = 0.081`), how sensitive is the finding to alcohol-matched subsampling?
3. **Sleep-medication recording (`PSQI_meds`):** Among the `9` PASC participants with recorded `PSQI_meds`, sleep-aid use correlates `rho = -0.822 (p = 0.0066)` with lower `GABA+/w`. What were the sleep-medication statuses of the remaining `9` PASC participants with missing `PSQI_meds` entries, and were GABAergic hypnotics excluded?

---

## Exact Numbers & Reproduction

| Model (`Marinkovic 2023`, `N = 38`, exploratory small sample) | `n` (`PASC/CNT`) | `GABA+ / w` `stdb [95% HC3 CI]` (`p_ols` / `p_hc3` / `p_fl5k` / `LOO max`) | `Glx / w` `stdb` (`p_hc3`) | `Glx / GABA+` `stdb` (`p_hc3`) |
|---|---:|---|---|---|
| `M0_Unadj` | `38` (`18/20`) | `-0.535 [-1.19, +0.13]` (`0.1005` / `0.1125` / `0.0992` / `0.2256`) | `-0.368` (`0.2654`) | `+0.121` (`0.7214`) |
| `M1_Paper (gm_ratio+sex+alc)` | `38` (`18/20`) | **`-0.784 [-1.52, -0.05]`** (`0.0192` / `0.0363` / `0.0198` / `0.0808`) | `-0.402` (`0.4254`) | `+0.275` (`0.5768`) |
| **`M1 + GABAErr` (parsimonious 1-QC)** | `38` (`18/20`) | **`-0.297 [-0.88, +0.29]`** (**`0.2825`** / **`0.3176`** / **`0.2869`** / **`0.5298`**) | `-0.460` (`0.4163`) | `-0.178` (`0.6935`) |
| `M1 + 3QC` (parsimonious 3-QC) | `38` (`18/20`) | `-0.329 [-1.01, +0.35]` (`0.2621` / `0.3442` / `0.2665` / `0.5668`) | `-0.669` (`0.2491`) | `-0.330` (`0.4485`) |
| `M4_FullQC (+age+tissue+3QC)` | `38` (`18/20`) | `-0.344 [-1.03, +0.34]` (`0.2663` / `0.3241` / `0.2639` / `0.5280`) | `-0.772` (`0.2259`) | `-0.406` (`0.4046`) |
| `M1 + PSQI_meds` (parsimonious, small `n`) | `29` (`9/20`) | `+0.167 [-0.46, +0.79]` (`0.6322` / `0.6013` / `0.6343` / `0.9058`) | `-0.145` (`0.7781`) | `-0.221` (`0.6545`) |
| `M0 in PSQI_meds == 1` (small `n`) | `26` (`6/20`) | `-0.161 [-1.16, +0.84]` (`0.7370` / `0.7526` / `0.7439` / `0.9677`) | `-0.261` (`0.4296`) | `-0.153` (`0.6842`) |
| `M7_NoSleepMeds` (FullQC, small `n`) | `26` (`6/20`) | `+0.274 [-0.97, +1.52]` (`0.6249` / `0.6660` / `0.6147` / `0.8029`) | `-0.136` (`0.8339`) | `-0.237` (`0.7444`) |

### Run

```bash
python marinkovic-2023-pasc-mrs-gaba/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --xlsx /path/to/marinkovic_2023_data.xlsx
```
