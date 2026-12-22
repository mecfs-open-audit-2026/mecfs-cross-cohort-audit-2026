# Detailed Verification Notes: Qiang Yu (2026) Breath-Holding fMRI RRF Audit

Full spatial-gradient tables, timing-tail diagnostics, stratified regression
intervals, and exploratory whole-brain sensitivity models supporting
[README.md](README.md). **No published claim is tested here** (no paper or preprint
on these maps was found as of December 22, 2026; the 264-voxel model is our own
exploratory specification). Only aggregate counts are reported; `reproduce.py`
keeps companion diffusion headers strictly in RAM and never writes a per-scan table
to disk. Research use only; not clinical advice.

## Upstream Datasets and Header Verification

- **Primary deposit:** [`Zenodo 19078496`](https://doi.org/10.5281/zenodo.19078496)
  (`RRF_Data_sharing_MECFS.zip`, 395.6 MB, March 18, 2026; N = 174 scans:
  80 ME/CFS, 94 sedentary controls; 4 `MNI152` RRF maps per scan: `RRF_H`,
  `RRF_T`, `RRF_O`, `RRF_W` plus `Demographics.xlsx`).
- **Companion diffusion archive:** [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830)
  (Yu et al. 2026 *Human Brain Mapping*, [`../yu-2026-mri/`](../yu-2026-mri/)).
  `reproduce.py` aligns the 127 of 134 shared anonymized study scan indices to
  read native **diffusion** NIfTI-1 headers via 5 batched HTTP Multi-Range requests
  (~467 KB total, kept in RAM only). Note that fMRI slice tilt itself is never
  deposited and remains unobserved.
- **Volume and alignment integrity:** All 696 volumes (174 x 4) share shape
  (91, 109, 91), 2 mm isotropic voxels, 0 NaN volumes, 0 duplicate `RRF_H` maps,
  and orthogonal `MNI152` affines (0.00 deg obliquity). Across the 127 shared
  indices, group and age agree on 127 of 127 scans, and two angle formulas on the
  same diffusion header (`>16.0 deg` polar rotvec vs `yu-2026-mri` `>15.59 deg`
  2nd-axis angle) agree on 127 of 127 scans (r = 0.99999). Diffusion tilt correlates
  with scan order (r = -0.597; Spearman r = -0.64).

## Scan Order, Late-Tail Timing Group, and `RRF_H` Amplitude Outliers

- **Scan-order imbalance:** ME/CFS scans appear earlier in the numeric sequence
  (mean 191.2, median 160.5) than controls (mean 294.5, median 311.5; Cohen's
  d = -0.684, Mann-Whitney p = 6.58e-6). In sequence <= 100 (n = 38), 71.1% are
  ME/CFS and 81.8% of overlapping diffusion headers are high-pitch; in sequence
  301–500 (n = 51), 13.7% are ME/CFS and 0.0% are high-pitch.
- **High-mean timing group (`> 20 s` late tail):** Timing maps sit on a 999-level
  grid spanning [0.0432, 43.2000] s (`dt = 0.043243 s`, mean 12.6% floor pile-up
  in `RRF_O`). A 2-component GMM separates Regime 1 (n = 97: 36 high-tilt, 36
  low-tilt, and 25 without diffusion headers) from Regime 0 (n = 77), agreeing on
  158 of 174 scans with `T_mean > 4.6 s`. Regime is unrelated to diagnosis (Fisher
  p = 0.879). Across definitions, the odds ratio linking high-mean timing to
  high-tilt diffusion scans ranges from 5.92 (`T_mean > 4.6 s`, p = 2.96e-5) to
  54.00 (GMM, 36 of 37 high-tilt scans, p = 1.78e-10). Between Regime 0 and
  Regime 1, mean `RRF_T` rises from 3.003 to 6.350 s (median 1.89 to 3.43 s);
  voxels above 20 s rise from 0.2% to 7.3% and account for 81.8% of the mean rise,
  while lag-1 spatial autocorrelation of `RRF_W` drops from 0.349 to 0.092 (MWU
  p = 4.43e-14). Within low-tilt scans (n = 90), Regime 1 still follows scan order
  (53.3% early half vs 26.7% late half). (Because Regime is defined from the same
  maps, a voxelwise Regime 1 vs 0 test naturally shifts nearly 100% of voxels by
  construction and is not treated as an independent finding.)
- **`RRF_H` amplitude outliers:** 169 of 174 scans have maxima above 100 (only 5
  have `H_max < 100`); 10 reach >= 1e9 and 1 reaches 1e10 (median 3.8% of voxels
  > 10,000; mean 99th percentile 6.14e6 vs median 3.47). Standard 6 mm smoothing
  expands voxels > 10,000 from 3.88% to 40.47% and gives 0 case-control voxels at
  p < 0.001. Using `log10(RRF_H)` (or ranks or a cap) avoids the blow-up and still
  yields 0 FDR < 0.05 voxels (min q = 0.607). Without global-mean adjustment
  (`Age + Sex`), 0 voxels pass FDR < 0.05 on any of the four smoothed maps
  (min q = 0.629–0.914).

## Diffusion-Tilt Spatial Gradients and A Priori ROIs (N = 127 Overlap)

3D linear spatial planes `(grad_x, grad_y, grad_z)` fitted to interior `RRF_T`
voxels (0.05 < T < 43.1 s), plus sensitivity excluding late-tail voxels `> 20 s`:

| Spatial gradient / a priori ROI (N = 127) | Low-pitch (n = 90) | High-pitch (n = 37) | Spearman rho(pitch) (p) | HC-only (n = 65) rho (p) |
|---|---:|---:|---:|---:|
| Left-Right `grad_x` (negative control) | +0.009 | +0.052 | -0.012 (0.894) | +0.041 (0.745) |
| Anterior-Posterior `grad_y` (all interior) | +0.278 | -0.359 | -0.433 (3.81e-7) | -0.276 (0.0258) |
| Anterior-Posterior `grad_y` (`<= 20 s` only) | +0.386 | +0.195 | -0.188 (0.0343) | -0.102 (0.419) |
| `Cerebellum - OFC` (`RRF_T`, s) | -1.188 | +0.736 | +0.526 (2.05e-10) | +0.337 (0.0060) |
| `Cerebellum - OFC` (`log10 H / O / W`) | -0.250 / -0.077 / -2.190 | -0.049 / +0.423 / -0.377 | +0.271 to +0.372 | 0.026 / 0.021 / 0.175 |
| Dorsal cortex `z = 30..60` (negative control) | -0.047 | +0.008 | +0.116 (0.193) | +0.150 (0.234) |

## Stratified and Adjusted `Cerebellum - OFC` (`RRF_T`) Estimates

- Unadjusted all scans (N = 174): +0.81 s [+0.36, +1.27], d = +0.54 [+0.23, +0.84], Welch p = 5.16e-4.
- Adjusted for Regime only (N = 174): +0.83 s [+0.42, +1.25], p = 1.04e-4 (regime does not explain the ROI gap).
- Unadjusted overlap (N = 127): +0.57 s [+0.02, +1.12], d = +0.37 [+0.02, +0.72], Welch p = 0.0405.
- Adjusted for diffusion tilt (N = 127): +0.28 s [-0.18, +0.75], p = 0.233 (roughly halved; remainder is inconclusive, not null).
- Stratified diffusion high-pitch (n = 37): +0.02 s [-0.62, +0.66], d = +0.02 [-0.64, +0.68], Welch p = 0.950.
- Stratified diffusion low-pitch (n = 90): +0.38 s [-0.23, +0.99], d = +0.27 [-0.15, +0.69], Welch p = 0.210.
- Full OLS (N = 127, `Age + Sex + Regime + ID + Pitch + HighPitch`): `CB - OFC` beta = +0.240 SD (p = 0.132), `CB_rel` +0.241 (p = 0.170), `OFC_rel` -0.186 (p = 0.259).
- Within-ME/CFS (N = 80) clinical correlations with `CB - OFC`: `Bell` r = -0.012 (p = 0.919), `PCS` r = -0.006 (p = 0.955).

## Exploratory Whole-Brain Sensitivity Table (240,700 Consensus Voxels)

- Note on the map's own spatial gradient (`grad_y`, `grad_z`): those slopes are
  computed from the same `RRF_T` map rather than acquisition tilt, explain ~57% of
  the variance of `Cerebellum - OFC`, and shrink even a planted group effect
  unrelated to tilt by ~59%; they are therefore listed only as a map-gradient
  sensitivity check and NOT used as a tilt control.
- Note on spatial correlation: neighbouring smoothed voxels are correlated. Under
  shuffled labels in the 127-scan overlap, p < 0.001 voxel counts have median 190
  and a 5–95% range of 54–547, so both 434 (before tilt) and 239 (after tilt) sit
  within the chance range; nevertheless, diffusion tilt removes more p < 0.001
  voxels than random covariates with the same group table (236 vs median 421).
- In the 264 exploratory base voxels across N = 127, adding diffusion tilt reduces
  the average standardized difference moderately (0.610 to 0.532 SD by residual SD;
  0.585 to 0.511 SD by total SD), and random 127-scan draws from N = 174 give 0 FDR
  voxels in ~66% of runs.

| Whole-brain model (`RRF_T_smooth6mm`) | N | FDR < 0.05 | p < 0.001 | max \|t\| | min q |
|---|---:|---:|---:|---:|---:|
| `Age + Sex + GlobalMean` (our exploratory base) | 174 | 264 | 1,942 | 5.280 | 0.0236 |
| `+ Regime only` | 174 | 111 | 1,786 | 5.239 | 0.0287 |
| `+ Scan order (ID) only` | 174 | 0 | 711 | 4.572 | 0.2586 |
| `+ Regime + ID` | 174 | 0 | 780 | 4.688 | 0.2080 |
| `+ Map's own spatial gradient (grad_y, grad_z)` | 174 | 0 | 723 | 4.623 | 0.2810 |
| `Excl. 43.2 s ceiling` (no tilt control) | 174 | 54 | 1,639 | 5.516 | 0.0201 |
| `Excl. > 20 s voxels` (no tilt control) | 174 | 0 | 97 | 4.142 | 1.0000 |
| Overlap: `Age + Sex + GlobalMean` (before tilt) | 127 | 0 | 434 | 5.108 | 0.2260 |
| Overlap: `+ Diffusion Pitch` (`Zenodo 16916830`) | 127 | 0 | 239 | 4.749 | 0.8182 |
| Overlap: `+ Pitch + Regime + ID` | 127 | 0 | 196 | 4.800 | 0.6222 |
