# Detailed Verification Notes: Marinkovic et al. (2023) Occipital MRS GABA+ Audit

Full sensitivity regression table and diagnostic details supporting
[README.md](README.md). Research use only; not clinical advice.

## Study Metadata and Upstream File

- **Publication:** Marinkovic et al., *"Cortical GABA Levels Are Reduced in
  Post-Acute COVID-19 Syndrome"*, *Brain Sciences* (2023), DOI
  [`10.3390/brainsci13121666`](https://doi.org/10.3390/brainsci13121666),
  [`PMC10741691`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10741691/).
- **Public dataset:** Individual-level Excel workbook
  `marinkovic_2023_data.xlsx` (26 KB, N = 38: 18 PASC vs 20 controls, 73
  variables) verified via the Data Availability link in `PMC10741691` XML
  (`https://stbil.sdsu.edu/data/marinkovic_2023_data.xlsx`). Zero duplicate
  spectra; voxel tissue fractions sum to 0.990–1.010 across all 38 scans.

## Secondary Diagnostic Checks

- **Alcohol covariate balance:** Mean alcohol intake is 4.452 drinks/weekly day
  in PASC vs 1.688 in controls (2.64x; Welch p = 0.0313, Mann-Whitney U
  p = 0.0824). Across all 38 participants, alcohol does not correlate
  significantly with `GABA+/w` (r = 0.212, p = 0.202; paper reports r = 0.21,
  p = 0.20).
- **Spectral quality metrics:** All 38 participants passed the <=12% fit-error
  threshold, and none of `NAAFWHM`, `NAAFitError`, or `GABAFitError/water`
  differs significantly between groups (Welch p = 0.101–0.151). Because the
  paper defines `GABAFitError` as `SD_resid / GABA_amp`, the outcome sits in
  the denominator of the quality metric (Spearman rho = -0.504 across all 38),
  so conditioning on `GABAFitError/water` cannot separate fit quality from a
  real GABA difference.
- **Sleep-medication records (`PSQI_meds`):** Recorded for 9 of 18 PASC
  participants (3 coded 4, 6 coded 1) and 20 of 20 controls (all coded 1),
  where standard 1–4 PSQI item coding maps 4 to "three or more times a week".
  The paper's correlation (r = -0.82, p = 0.007) rests on those 3 users vs 6
  non-users (exact MWU p = 0.0238).
- **Glutamate-glutamine (`Glx`):** Neither `Glx/w` (`M0` -0.368 SD, p = 0.2625;
  `M1` -0.402 SD, p = 0.2734) nor `Glx/GABA+` (`M0` +0.121 SD, p = 0.715;
  `M1` +0.275 SD, p = 0.437) differs significantly between groups.

## Complete 9-Model Sensitivity Table

All effect sizes below are standardized by the full-cohort (N = 38) outcome SD
(`GABA+/w` SD = 0.6167, `Glx/w` SD = 2.5291, `Glx/GABA+` SD = 0.5446) so
estimates stay on a single scale across subsets.

| Model (N = 38 exploratory sample) | n (PASC/CNT) | `GABA+/w` stdb [95% OLS CI] | F (df) / p_ols (p_hc3 / p_fl5k) | LOO < 0.05 (max p): OLS / HC3 | `Glx/w` stdb (p_ols) |
|---|---:|---|---|---|---|
| `M0_Unadj` | 38 (18/20) | -0.535 [-1.18, +0.11] | 2.84 (36) / 0.1005 (0.1125 / 0.0992) | 1/38 (0.202) / 1/38 (0.226) | -0.368 (0.2625) |
| `M_gm_sex` (no alcohol) | 38 (18/20) | -0.493 [-1.12, +0.14] | 2.52 (34) / 0.1215 (0.1199 / 0.1154) | 1/38 (0.230) / 1/38 (0.228) | -0.326 (0.3277) |
| `M_alc_only` | 38 (18/20) | -0.804 [-1.46, -0.14] | 6.13 (35) / 0.0183 (0.0351 / 0.0156) | 37/38 (0.055) / 32/38 (0.083) | -0.465 (0.1944) |
| `M1_Paper` (`gm_ratio+sex+alc`) | 38 (18/20) | -0.784 [-1.43, -0.14] | 6.07 (33) / 0.0192 (0.0363 / 0.0198) | 38/38 (0.0445) / 31/38 (0.0808) | -0.402 (0.2734) |
| `M1 + NAA_QC` (FWHM + NAAFitErr) | 38 (18/20) | -0.735 [-1.44, -0.03] | 4.48 (31) / 0.0425 (0.0835 / 0.0412) | 23/38 (0.092) / 1/38 (0.154) | -0.679 (0.0742) |
| `M1 + GABAFitError` (outcome in denom) | 38 (18/20) | -0.297 [-0.85, +0.26] | 1.19 (32) / 0.2825 (0.3176 / 0.2869) | 0/38 (0.491) / 0/38 (0.530) | -0.460 (0.2551) |
| `M1 + PSQI_meds` (recorded subset) | 29 (9/20) | +0.170 [-0.56, +0.90] | 0.24 (23) / 0.6322 (0.6013 / 0.6343) | 0/29 (0.930) / 0/29 (0.906) | -0.155 (0.8069) |
| `M1` known non-users (`PSQI_meds == 1`) | 26 (6/20) | +0.128 [-0.51, +0.77] | 0.17 (21) / 0.6818 (0.7251 / 0.6727) | 0/26 (0.889) / 0/26 (0.916) | -0.270 (0.6242) |
| `M1` PASC missing `PSQI_meds` | 29 (9/20) | -0.782 [-1.45, -0.11] | 5.77 (24) / 0.0244 (0.0633 / 0.0258) | 28/29 (0.123) / 3/29 (0.136) | -0.872 (0.0746) |

*Note: Unadjusted Welch t-test on `GABA+/w` yields p = 0.1155.*
