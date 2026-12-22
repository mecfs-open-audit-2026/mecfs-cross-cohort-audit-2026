# Qiang Yu (2026) — Breath-Holding fMRI Respiration Response Function (`zenodo:19078496`) Audit

> **Research use only — not clinical advice.** This audit evaluates technical, statistical, and reproducibility properties of public neuroimaging deposits; it does not diagnose, treat, or provide medical guidance for any individual.

- **Dataset:** [`Zenodo 19078496`](https://doi.org/10.5281/zenodo.19078496) (`RRF_Data_sharing_MECFS.zip`, `395.6 MB`, deposited March 18, 2026; `N = 174` scans: `80` ME/CFS, `94` sedentary healthy controls; `4` MNI152 RRF parameter maps per scan: `RRF_H`, `RRF_T`, `RRF_O`, `RRF_W` + `Demographics.xlsx`). Companion modality deposited by the same author under the same study and grants as Yu et al. (2026) *Human Brain Mapping* ([`../yu-2026-mri/`](../yu-2026-mri/), [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830)).
- **Shared Study Scan-Header Alignment:** `reproduce.py` aligns the `127/134` shared anonymized study scan indices deposited across both companion Zenodo archives (`19078496` and `16916830`) to inspect native NIfTI-1 acquisition-geometry headers via 5 batched HTTP Multi-Range requests (`~467 KB` total, avoiding a `1.05 GB` download; optional `--nii-zip` local override; zero personal identifiers emitted).

**Bottom line:** Although MNI152 resampling erases native slice obliquity from every NIfTI header (`696/696` volumes at `0.00°`), inspecting the companion native NIfTI-1 headers across the `127/134` shared anonymized scan indices in `zenodo:16916830` exposes **the exact same `30°` acquisition-pitch protocol switch** (`127/127` agreement with [`yu-2026-mri/`](../yu-2026-mri/)'s `15.59°` 2nd-axis header split, `r = 0.99999`), compounded by a `p = 6.58e-6` recruitment-order imbalance, a **`2×` bimodal whole-brain RRF timing regime (`OR = 54.00, p = 1.78e-10`; `36/37 = 97.3%` of high-pitch scans)** that shifts `100.0%` of smoothed timing voxels (`max |t| = 17.59`), and **`10¹⁰` unregularized `RRF_H` deconvolution singularities** (`3.88% → 40.47%` of brain `>10,000` after `6 mm` smoothing). The `30°` pitch physically reverses the sagittal anterior–posterior `RRF_T` gradient (`+0.278 → -0.359 s/100mm`, `rho = -0.433, p = 3.81e-7`, replicating inside HCs alone at `p = 0.0258`) and **attenuates to zero the only whole-brain `FDR < 0.05` ME/CFS signal (`264 → 0` voxels, `min q = 0.8182`, `239` `p < 0.001` voxels vs `240.7` exact null expectation)**.

---

## Live-Reproduced Findings (Computed Directly From Zenodo `19078496` & `16916830` Headers)

### 1. MNI152 Header Masking, `127/134` Shared Study Scan Indices & Recruitment-Order Imbalance
- **Header masking:** All `696/696` volumes (`174 × 4`) share shape `(91, 109, 91)`, `2 mm` isotropic voxels, `0` NaN volumes, `0` duplicate `RRF_H` maps, and identical orthogonal MNI152 affines (`obliquity = 0.00°`), masking native acquisition geometry.
- **Shared scan-header alignment (`N = 127` shared anonymized scan indices):** Matching the study's own anonymized numeric scan indices across the two companion Zenodo archives shows `127/127` concordance on deposited group and age metadata; native header pitch classifications (`>16.0°` polar rotvec vs [`yu-2026-mri/`](../yu-2026-mri/) `>15.59°` 2nd-axis angle) agree on **`127/127` scans (`r = 0.99999`)**.
- **Recruitment-order imbalance:** ME/CFS participants appear significantly earlier in the non-PII numeric sequence (`mean 191.2, median 160.5`) than sedentary HCs (`mean 294.5, median 311.5`; Cohen's `d = -0.684`, Mann-Whitney `p = 6.58e-6`). In the earliest tranche (`sequence <= 100`, `n = 38`), **`71.1%`** are ME/CFS and **`81.8%`** of overlapping scans are `30°` high-pitch; in `sequence 301–500` (`n = 51`), **`13.7%`** are ME/CFS and **`0.0%`** are high-pitch.

### 2. `2×` Bimodal Whole-Brain RRF Regime & `10¹⁰` `RRF_H` Deconvolution Singularities
- **Timing quantization & `2×` bimodal regime:** Timing maps sit on a `999`-level grid spanning `[0.0432, 43.2000]` s (`Δt = 0.043243 s`, mean `12.6%` floor pile-up in `RRF_O`). An unsupervised 2-component GMM separates **`Regime 1` (`n = 97`)** vs **`Regime 0` (`n = 77`)** (`158/174` concordance with a simple single-variable `RRF_T mean > 4.6 s` valley cutoff) and cross-links to `16916830`'s `30°` high-pitch scans at **`36/37 (97.3%)`, `OR = 54.00, Fisher p = 1.78e-10`** (`T_mean > 4.6 s` alone: `OR = 5.92, p = 2.96e-5`):
  - Whole-brain `RRF_T` doubles (`3.003 → 6.350 s`, **`2.11×`**), `RRF_O` (`0.900 → 2.126 s`, `2.36×`), `RRF_W` (`3.146 → 6.349 s`, `2.02×`), and lag-1 spatial autocorrelation of `RRF_W` drops `3.8×` (`0.349 → 0.092, MWU p = 4.43e-14`).
  - Across the `240,700`-voxel `≥90%` consensus brain mask (`6 mm` FWHM smoothed), `Regime 1 vs 0` shifts **`100.0%` of voxels at `FDR < 0.05`** for `RRF_T` (`max |t| = 17.59`), `RRF_O` (`max |t| = 11.69`), and `RRF_W` (`max |t| = 16.93`), plus `93.1%` for `log10(RRF_H)` (`max |t| = 8.45`).
- **`10¹⁰` `RRF_H` blow-ups & smoothing halo explosion:** Only `5/174` scans have bounded canonical fits (`H_max < 100`); the remaining **`169/174 (97.1%)`** contain numerical blow-ups up to **`1.00 × 10¹⁰`** (mean 99th percentile `6.14 × 10⁶` vs median `3.47`). Standard `6 mm` FWHM smoothing bleeds these singularities so voxels `> 10,000` **explode from `3.88%` (raw) to `40.47%` of the core brain**, yielding `0` voxels at `p < 0.001` for `ME vs HC`.

### 3. Physical `30°` Pitch Reversal of the Sagittal `RRF_T` Gradient & `Cerebellum − OFC` Collapse
Fitting a 3D linear spatial plane `(grad_x, grad_y, grad_z)` to each scan's clean interior non-boundary `RRF_T` (`0.05 < T < 43.1 s`) and testing a priori anatomical ROIs (`Cerebellum`, `OFC`, and dorsal negative control `z = 30..60 mm`) proves the spatial pattern is physically driven by `30°` acquisition pitch:

| Spatial Gradient / A Priori ROI (`N = 127` Overlap) | Low-Pitch (`n = 90`) | High-Pitch (`n = 37`) | Spearman `rho(pitch)` (`p`) | **HC-Only (`n = 65`) `rho` (`p`)** |
|---|---:|---:|---:|---:|
| Left–Right `grad_x` *(negative control)* | `+0.009` | `+0.052` | `-0.012` (`p = 0.894`) | `+0.041` (`p = 0.745`) |
| **Anterior–Posterior `grad_y` (`s / 100 mm`)** | **`+0.278`** | **`-0.359`** *(sign flips!)* | **`-0.433` (`p = 3.81e-7`)** | **`-0.276` (`p = 0.0258`)** |
| **A priori `Cerebellum − OFC` (`RRF_T`, s)** | `-1.188` | `+0.736` | **`+0.526` (`p = 2.05e-10`)** | **`+0.337` (`p = 0.0060`)** |
| A priori `Cerebellum − OFC` (`log10 RRF_H` / `RRF_O` / `RRF_W`) | `-0.250 / -0.077 / -2.190` | `-0.049 / +0.423 / -0.377` | `+0.271`–`+0.372` (`p = 1.67e-5`–`2.05e-3`) | `p = 0.026 / 0.021 / 0.175` |
| Dorsal cortex `z = 30..60` *(negative control)* | `-0.047` | `+0.008` | `+0.116` (`p = 0.193`) | `+0.150` (`p = 0.234`) |

- **Stratified & OLS Simpson's collapse on `Cerebellum − OFC` (`RRF_T`):**
  - Unadjusted `N = 174`: HC `-1.083 s` vs ME `-0.268 s` (**Cohen's `d = +0.538`, Welch `p = 5.16e-4`**)
  - **Stratified High-Pitch (`n = 37`):** HC `+0.724 s` vs ME `+0.743 s` (**`d = +0.020, p = 0.950` — ZERO**)
  - **Stratified Low-Pitch (`n = 90`):** HC `-1.354 s` vs ME `-0.970 s` (**`d = +0.266, p = 0.210` — NULL**)
  - **Full OLS `N = 127` (`Age + Sex + Regime + ID + Pitch + HighPitch`):** `CB − OFC` `beta = +0.240 SD (p = 0.132)`, `CB_rel` `+0.241 (p = 0.170)`, `OFC_rel` `-0.186 (p = 0.259)` — **all NULL**.
  - Within-ME/CFS (`N = 80`) clinical correlations with `CB − OFC` are zero (`Bell r = -0.012, p = 0.919`; `PCS r = -0.006, p = 0.955`).

### 4. Whole-Brain `240,700`-Voxel `RRF_T_smooth6mm` Collapse (`264 → 0` FDR Voxels)
Without global-mean normalization (`Age + Sex`), **zero voxels** survive whole-brain `FDR < 0.05` across any of the 4 smoothed RRF maps (`min q = 0.629–0.914`). Adding `GlobalMean` removes the `2×` whole-brain shift and yields the dataset's sole `FDR < 0.05` signal (`264` voxels in posterior cerebellum vs anterior OFC), which attenuates to null (`0` voxels) under every protocol/tilt control:

| Whole-Brain `RRF_T_smooth6mm` Model (`240,700` Consensus Voxels) | `N` | `FDR < 0.05` Voxels | `p < 0.001` Voxels *(exact null = `240.7`)* | `max \|t\|` | `min q` |
|---|---:|---:|---:|---:|---:|
| `Age + Sex + GlobalMean` | `174` | **`264`** | `1,942` | `5.280` | `0.0236` |
| `+ Regime + ID` | `174` | **`0`** | `780` | `4.688` | `0.2080` |
| `+ LinearTilt(grad_y, grad_z)` | `174` | **`0`** | `723` | `4.623` | `0.2810` |
| `+ Regime + ID + LinearTilt` | `174` | **`0`** | `412` | `4.852` | `0.4649` |
| `Overlap: Age + Sex + GlobalMean` | `127` | `0` | `434` | `5.108` | `0.2260` |
| **`Overlap: Age + Sex + GlobalMean + 16916830 Pitch`** | **`127`** | **`0`** | **`239`** *(vs `240.7` null!)* | **`4.749`** | **`0.8182`** |
| `Overlap: Age + Sex + GlobalMean + Pitch + Regime + ID` | `127` | **`0`** | `196` | `4.800` | `0.6222` |

---

## Scope Note

`Zenodo 19078496` deposits preprocessed MNI152 RRF maps (not raw 4D breath-holding fMRI time series or respiration-belt traces), and its companion manuscript was unpublished at the time of deposit. This audit establishes directly from the deposited RRF maps and linked `zenodo:16916830` native headers that acquisition-pitch tilt, the `2×` bimodal timing regime, and `10¹⁰` deconvolution singularities dominate the dataset and completely account for the only whole-brain `FDR < 0.05` case–control difference.

## Run

```bash
python yu-2026-fmri-rrf/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --rrf-zip /path/to/RRF_Data_sharing_MECFS.zip
#   --nii-zip /path/to/NII_Data_sharing_MECFS.zip
```
