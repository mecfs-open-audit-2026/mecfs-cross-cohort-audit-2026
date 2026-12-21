# Marinkovic et al. (2023, *Brain Sciences*) — Occipital MEGA-PRESS `1H-MRS` `GABA+` & `Glx` Sensitivity Note in PASC

- **Publication:** Marinkovic et al., *"Cortical GABA Levels Are Reduced in Post-Acute COVID-19 Syndrome"*, *Brain Sciences* (2023), DOI [`10.3390/brainsci13121666`](https://doi.org/10.3390/brainsci13121666), [`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/).
- **Public Upstream Data (Auto-Downloaded Live, `~6 s`, `26 KB`):** Individual-level workbook (`marinkovic_2023_data.xlsx`, `N = 38`: `18` PASC vs `20` controls, `73` variables) verified dynamically via the NCBI [`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/) XML Data Availability link (`https://stbil.sdsu.edu/data/marinkovic_2023_data.xlsx`).

---

## Plain-English Summary

Marinkovic et al. (*Brain Sciences*, 2023) used occipital cortex MEGA-PRESS `1H-MRS` in an exploratory small cohort of `38` young adults (`18` post-acute COVID-19 syndrome [PASC] vs `20` controls) and reported reduced cortical `GABA+/water` (`F(1,33) = 6.15, p = 0.018`) after adjusting for gray-matter ratio, sex, and alcohol consumption. **The deposited workbook reproduces the paper's adjusted `GABA+/w` result closely (`F(1,33) = 6.07, p = 0.0192`, `-0.784 SD`, OLS `95% CI -1.43 to -0.14`)**, and under the paper's OLS ANCOVA, **all `38 of 38` leave-one-out fits remain `p < 0.05` (max `p = 0.0445`)**, with `0.0808` arising only under HC3 robust standard errors with a normal approximation (`31 of 38` still `< 0.05`).

A careful sensitivity audit clarifies **what does and does not drive that estimate**: (1) **covariate dependence on alcohol intake**: unadjusted `GABA+/w` is `-0.535 SD (OLS 95% CI -1.18 to +0.11, OLS p = 0.1005, Welch p = 0.1155)`, and adjusting for gray-matter ratio + sex alone gives `-0.493 SD (p = 0.1215)`; statistical significance emerges only after adding the alcohol-intake covariate (`4.452` vs `1.688` drinks/weekly day, `2.64×`, `Welch p = 0.0313`, rank `MWU p = 0.0824`; alcohol alone gives `-0.804 SD, p = 0.0183`), noting explicitly that **the paper discloses this covariate in its Abstract and Methods, reports the higher drinking, and notes that alcohol did not correlate with `GABA+/w` (`r = 0.21, p = 0.20`, exact `r = 0.212, p = 0.202`)**; (2) **spectral quality metrics**: all `38` participants passed the paper's `<= 12%` fit-error rule, none of the three quality metrics differs significantly between groups (`Welch p = 0.101–0.151`), and adding the **two quality metrics not derived from GABA amplitude (`NAAFWHM` + `NAAFitError`)** leaves the estimate essentially unchanged (**`-0.735 SD, OLS 95% CI -1.44 to -0.03, p_ols = 0.0425`**). Adding `GABAFitError/water` reduces the estimate (`-0.297 SD, p_ols = 0.2825`), **but the paper defines `GABAFitError` as the SD of the fitting residuals divided by the fitted `GABA+` peak amplitude (`SD_resid / GABA_amp`; Spearman `rho = -0.504` across all `38`), so the outcome sits in the denominator of the covariate and conditioning on `GABAFitError` cannot separate a quality problem from a real GABA difference**; and (3) **sleep medication (`PSQI_meds`)**: `PSQI_meds` is recorded for only `9 of 18` PASC participants (`3` coded `4`, `6` coded `1`; all `20` controls coded `1`, where standard `1–4` PSQI item coding maps `4` to *"three or more times a week"*). The paper itself reports `r = -0.82, p = 0.007` (resting on `3` users vs `6` non-users, exact `MWU p = 0.0238`). In the `6` known non-users vs `20` controls, the paper's model gives `+0.128 SD (95% CI -0.51 to +0.77, p = 0.682)`; in the **`9` PASC participants with no sleep-medication record**, the paper's model gives **`-0.782 SD (95% CI -1.45 to -0.11, p = 0.0244)`**, so the result is **not** carried by the `3` known users, and the data are too few to draw conclusions about sleep medication. Occipital `Glx/w` (`-0.368 SD, p = 0.263`) and `Glx/GABA+` (`+0.121 SD, p = 0.715`) do not differ significantly. *(Research use only — not clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - **Reproduction of paper's primary result:** Cohort `N = 38` (`18` PASC vs `20` controls, `0` duplicate spectra, voxel tissue sums `0.990–1.010`). Paper model `M1` (`gm_ratio + sex + alcohol`) reproduces `F(1,33) = 6.07, p_ols = 0.0192` (`-0.784 SD`, OLS `95% CI -1.43 to -0.14`, `5,000× Freedman-Lane p = 0.0198`; paper reports `F(1,33) = 6.15, p = 0.018`). Leave-one-out under the paper's OLS ANCOVA stays `p < 0.05` in **`38 / 38`** fits (`max p = 0.0445`); under HC3 robust SEs with a normal approximation, `31 / 38` stay `< 0.05` (`max p = 0.0808`).
  - **Alcohol covariate dependence (disclosed by paper):** Unadjusted `GABA+/w` is `-0.535 SD (OLS 95% CI -1.18 to +0.11, p_ols = 0.1005, Welch p = 0.1155)`; `gm_ratio + sex` alone is `-0.493 SD (p = 0.1215)`; alcohol alone is `-0.804 SD (p = 0.0183)`. Alcohol intake is `4.452` vs `1.688` (`Welch p = 0.0313`, `MWU p = 0.0824`), and alcohol does not correlate significantly with `GABA+/w` across all `38` (`r = 0.212, p = 0.202`, matching the paper's `r = 0.21, p = 0.20`).
  - **Non-circular vs denominator-coupled spectral QC:** All `38/38` passed the `<= 12%` fit-error rule, and none of `NAAFWHM`, `NAAFitError`, or `GABAFitError/water` differs between groups (`Welch p = 0.101–0.151`). Adding the two non-GABA-derived QC metrics (`NAAFWHM + NAAFitError`) leaves `GABA+/w` essentially unchanged (`-0.735 SD, OLS 95% CI -1.44 to -0.03, p_ols = 0.0425`, `FL p = 0.0412`; HC3 `p = 0.0835`). Adding `GABAFitError/water` attenuates the coefficient (`-0.297 SD, p_ols = 0.2825`), but because `GABAFitError = SD_resid / GABA_amp` puts the fitted GABA+ peak amplitude in the denominator (`Spearman rho = -0.504` across all `38`), conditioning on it is mathematically coupled to the outcome and cannot separate a quality issue from a true GABA difference.
  - **Sleep-medication record breakdown (`PSQI_meds`):** Recorded for `9/18` PASC (`3` coded `4`, `6` coded `1`) and `20/20` controls (all coded `1`). Exact `3 vs 6` MWU is `p = 0.0238` (paper's `r = -0.82, p = 0.007`). In full-cohort SD units under `M1`: `6` known non-users vs `20` controls gives `+0.128 SD [-0.51, +0.77] (p = 0.682)`; `M1 + PSQI_meds` (`n = 29`) gives `+0.170 SD [-0.56, +0.90] (p = 0.632)`; and the `9` PASC participants with missing `PSQI_meds` vs `20` controls give **`-0.782 SD [-1.45, -0.11] (p = 0.0244)`**.
  - **Glx endpoints:** `Glx/w` (`M0 -0.368, p = 0.263`; `M1 -0.402, p = 0.273`) and `Glx/GABA+` (`M0 +0.121, p = 0.715`; `M1 +0.275, p = 0.437`) do not differ significantly.
- **Remains open (not established by this check):**
  - The deposit reproduces the paper's adjusted result (`p = 0.019`), which depends on the disclosed alcohol covariate (`p = 0.10` without it) in a small exploratory sample (`N = 38`).
  - Sleep-medication status is missing for `9/18` PASC participants, so the data are too few to evaluate whether sleep medications contribute to or explain the difference. Larger, alcohol-matched cohorts with complete medication records are needed to test replication.

## Specific Questions for Authors / Reviewers

1. **Alcohol-matched sensitivity:** Because unadjusted `GABA+/w` is `-0.535 SD (p = 0.101)` and significance (`p = 0.019`) emerges once the disclosed alcohol-intake covariate (`4.45` vs `1.69`, `Welch p = 0.031`) is added, does the lower `GABA+/w` replicate in larger cohorts matched on recent alcohol intake?
2. **Missing sleep-medication entries (`PSQI_meds`):** Why are `PSQI_meds` values missing for `9 of 18` PASC participants (the subgroup showing `-0.78 SD, p = 0.024` under `M1`), and could the authors clarify the exact coding of code `4` (standard PSQI *"three or more times a week"* vs the text's *"occasional use"*) and whether GABAergic hypnotics were used among those `9` unrecorded participants?
3. **Residual-only spectral quality check:** Because `GABAFitError` divides fit residuals by the fitted `GABA+` amplitude (coupling it to the outcome), checking whether raw fitting-residual SD (unnormalized by GABA+ amplitude) is balanced between PASC and controls would cleanly rule out any spectral fit-quality difference.

---

## Exact Numbers & Reproduction

All effect sizes below are standardized by the **full-cohort (`N = 38`) outcome SD** (`GABA+/w SD = 0.6167`, `Glx/w SD = 2.5291`, `Glx/GABA+ SD = 0.5446`) so estimates remain on the same scale across subsets.

| Model (`Marinkovic 2023`, `N = 38`, exploratory small sample) | `n` (`PASC/CNT`) | `GABA+ / w` `stdb [95% OLS CI]` | `F (df)` / `p_ols` (`p_hc3` / `p_fl5k`) | `LOO < 0.05` (`max p`): OLS / HC3 | `Glx / w` `stdb` (`p_ols`) |
|---|---:|---|---|---|---|
| `M0_Unadj` | `38` (`18/20`) | `-0.535 [-1.18, +0.11]` | `2.84 (36)` / `0.1005` (`0.1125` / `0.0992`) | `1/38 (0.202)` / `1/38 (0.226)` | `-0.368` (`0.2625`) |
| `M_gm_sex` (no alcohol) | `38` (`18/20`) | `-0.493 [-1.12, +0.14]` | `2.52 (34)` / `0.1215` (`0.1199` / `0.1154`) | `1/38 (0.230)` / `1/38 (0.228)` | `-0.326` (`0.3277`) |
| `M_alc_only` | `38` (`18/20`) | `-0.804 [-1.46, -0.14]` | `6.13 (35)` / `0.0183` (`0.0351` / `0.0156`) | `37/38 (0.055)` / `32/38 (0.083)` | `-0.465` (`0.1944`) |
| **`M1_Paper (gm_ratio+sex+alc)`** | `38` (`18/20`) | **`-0.784 [-1.43, -0.14]`** | **`6.07 (33)` / `0.0192`** (`0.0363` / `0.0198`) | **`38/38 (0.0445)`** / `31/38 (0.0808)` | `-0.402` (`0.2734`) |
| **`M1 + NAA_QC (FWHM + NAAFitErr)`** *(non-circular)* | `38` (`18/20`) | **`-0.735 [-1.44, -0.03]`** | **`4.48 (31)` / `0.0425`** (`0.0835` / `0.0412`) | `23/38 (0.092)` / `1/38 (0.154)` | `-0.679` (`0.0742`) |
| `M1 + GABAFitError` *(outcome in denominator)* | `38` (`18/20`) | `-0.297 [-0.85, +0.26]` | `1.19 (32)` / `0.2825` (`0.3176` / `0.2869`) | `0/38 (0.491)` / `0/38 (0.530)` | `-0.460` (`0.2551`) |
| `M1 + PSQI_meds` *(recorded subset)* | `29` (`9/20`) | `+0.170 [-0.56, +0.90]` | `0.24 (23)` / `0.6322` (`0.6013` / `0.6343`) | `0/29 (0.930)` / `0/29 (0.906)` | `-0.155` (`0.8069`) |
| `M1` in known non-users (`PSQI_meds == 1`) | `26` (`6/20`) | `+0.128 [-0.51, +0.77]` | `0.17 (21)` / `0.6818` (`0.7251` / `0.6727`) | `0/26 (0.889)` / `0/26 (0.916)` | `-0.270` (`0.6242`) |
| **`M1` in PASC with missing `PSQI_meds`** | `29` (`9/20`) | **`-0.782 [-1.45, -0.11]`** | **`5.77 (24)` / `0.0244`** (`0.0633` / `0.0258`) | `28/29 (0.123)` / `3/29 (0.136)` | `-0.872` (`0.0746`) |

### Run

```bash
python marinkovic-2023-pasc-mrs-gaba/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --xlsx /path/to/marinkovic_2023_data.xlsx
```
