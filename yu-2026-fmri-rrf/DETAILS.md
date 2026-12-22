# Detailed Verification Notes: Qiang Yu (2026) Breath-Holding fMRI RRF Audit

Full spatial-gradient tables, regime diagnostics, and stratified regression
checks supporting [README.md](README.md). Only aggregate alignment counts are
reported; zero participant identifiers or single-person claims appear. Research
use only; not clinical advice.

## Upstream Datasets and Header Verification

- **Primary deposit:** [`Zenodo 19078496`](https://doi.org/10.5281/zenodo.19078496)
  (`RRF_Data_sharing_MECFS.zip`, 395.6 MB, March 18, 2026; N = 174 scans:
  80 ME/CFS, 94 sedentary healthy controls; 4 `MNI152` RRF maps per scan:
  `RRF_H`, `RRF_T`, `RRF_O`, `RRF_W` plus `Demographics.xlsx`).
- **Companion archive:** [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830)
  (Yu et al. 2026 *Human Brain Mapping*, [`../yu-2026-mri/`](../yu-2026-mri/)).
  `reproduce.py` aligns the 127 of 134 shared anonymized study scan indices to
  read native NIfTI-1 headers via 5 batched HTTP Multi-Range requests (~467 KB
  total, avoiding a 1.05 GB download).
- **Volume and alignment integrity:** All 696 volumes (174 x 4) share shape
  (91, 109, 91), 2 mm isotropic voxels, 0 NaN volumes, 0 duplicate `RRF_H`
  maps, and orthogonal `MNI152` affines (obliquity = 0.00 deg). Across the 127
  shared anonymized scan indices, deposited group and age metadata match on
  127 of 127 scans, and native header pitch classifications (`>16.0 deg` polar
  rotvec vs `yu-2026-mri` `>15.59 deg` 2nd-axis angle) agree on 127 of 127 scans
  (r = 0.99999).

## Recruitment Order, Timing Regimes, and `RRF_H` Singularities

- **Recruitment-order imbalance:** ME/CFS scans appear earlier in the numeric
  sequence (mean 191.2, median 160.5) than sedentary controls (mean 294.5,
  median 311.5; Cohen's d = -0.684, Mann-Whitney p = 6.58e-6). In sequence
  <= 100 (n = 38), 71.1% are ME/CFS and 81.8% of overlapping scans are high
  pitch; in sequence 301–500 (n = 51), 13.7% are ME/CFS and 0.0% are high pitch.
- **Timing quantization and bimodal regime:** Timing maps sit on a 999-level
  grid spanning [0.0432, 43.2000] s (`Δt = 0.043243 s`, mean 12.6% floor
  pile-up in `RRF_O`). A 2-component GMM separates Regime 1 (n = 97) vs Regime
  0 (n = 77) with 158 of 174 concordance against a simple `RRF_T mean > 4.6 s`
  cutoff, linking to `Zenodo 16916830` high-pitch scans at 36 of 37 (97.3%, OR =
  54.00, Fisher p = 1.78e-10; `T_mean > 4.6 s` alone: OR = 5.92, p = 2.96e-5).
  Between Regime 0 and Regime 1, whole-brain `RRF_T` rises from 3.003 to 6.350 s
  (2.11x), `RRF_O` from 0.900 to 2.126 s (2.36x), `RRF_W` from 3.146 to 6.349 s
  (2.02x), and lag-1 spatial autocorrelation of `RRF_W` drops 3.8x (0.349 to
  0.092, MWU p = 4.43e-14). Across the 240,700-voxel >=90% consensus brain mask
  (6 mm FWHM smoothed), Regime 1 vs 0 shifts 100.0% of voxels at FDR < 0.05 for
  `RRF_T` (max |t| = 17.59), `RRF_O` (max |t| = 11.69), and `RRF_W` (max |t| =
  16.93), plus 93.1% for `log10(RRF_H)` (max |t| = 8.45).
- **`RRF_H` deconvolution singularities:** Only 5 of 174 scans have bounded
  fits (`H_max < 100`); 169 of 174 (97.1%) contain numerical blow-ups up to
  1.00e10 (mean 99th percentile 6.14e6 vs median 3.47). Standard 6 mm FWHM
  smoothing increases brain voxels > 10,000 from 3.88% (raw) to 40.47%, giving
  0 case-control voxels at p < 0.001. Without global-mean normalization (`Age +
  Sex`), 0 voxels pass FDR < 0.05 on any of the 4 smoothed maps (min q =
  0.629–0.914).

## Spatial Plane Gradients and A Priori ROI Checks (N = 127 Overlap)

3D linear spatial planes `(grad_x, grad_y, grad_z)` were fitted to clean
interior non-boundary `RRF_T` voxels (0.05 < T < 43.1 s):

| Spatial gradient / a priori ROI (N = 127) | Low-pitch (n = 90) | High-pitch (n = 37) | Spearman rho(pitch) (p) | HC-only (n = 65) rho (p) |
|---|---:|---:|---:|---:|
| Left-Right `grad_x` (negative control) | +0.009 | +0.052 | -0.012 (0.894) | +0.041 (0.745) |
| Anterior-Posterior `grad_y` (s / 100 mm) | +0.278 | -0.359 | -0.433 (3.81e-7) | -0.276 (0.0258) |
| `Cerebellum - OFC` (`RRF_T`, s) | -1.188 | +0.736 | +0.526 (2.05e-10) | +0.337 (0.0060) |
| `Cerebellum - OFC` (`log10 H / O / W`) | -0.250 / -0.077 / -2.190 | -0.049 / +0.423 / -0.377 | +0.271 to +0.372 (1.67e-5 to 2.05e-3) | 0.026 / 0.021 / 0.175 |
| Dorsal cortex `z = 30..60` (negative control) | -0.047 | +0.008 | +0.116 (0.193) | +0.150 (0.234) |

## Stratified and Adjusted `Cerebellum - OFC` (`RRF_T`) Checks

- Unadjusted (N = 174): HC -1.083 s vs ME -0.268 s (Cohen's d = +0.538, Welch
  p = 5.16e-4).
- Stratified high-pitch (n = 37): HC +0.724 s vs ME +0.743 s (d = +0.020,
  p = 0.950).
- Stratified low-pitch (n = 90): HC -1.354 s vs ME -0.970 s (d = +0.266,
  p = 0.210).
- Full OLS (N = 127, `Age + Sex + Regime + ID + Pitch + HighPitch`):
  `CB - OFC` beta = +0.240 SD (p = 0.132), `CB_rel` +0.241 (p = 0.170),
  `OFC_rel` -0.186 (p = 0.259).
- Within-ME/CFS (N = 80) clinical correlations with `CB - OFC`: `Bell`
  r = -0.012 (p = 0.919), `PCS` r = -0.006 (p = 0.955).
