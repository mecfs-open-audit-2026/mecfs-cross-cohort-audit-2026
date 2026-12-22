# Yu et al. (2026, Diffusion MRI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number below is computed live by `reproduce.py` directly from all 134 native NIfTI scans in [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (`NII_Data_sharing_MECFS.zip`; 67 ME/CFS, 67 sedentary controls), with no external atlas or registration required.

## 1. Non-Circular NIfTI Header-Only Classification

Fitting two groups to the NIfTI header's 2nd-axis pitch angle alone — before reading any image voxels, diagnosis labels, or covariates — yields a cutoff of 15.59 degrees that agrees with 131 of 134 anatomy-based orientation labels (28 of 67 ME/CFS cases vs 15 of 67 controls in the high-tilt header group).

## 2. Six-Covariate OLS Across Orientation Specifications

Global white-matter mean Restricted Fraction (`RF`; mask `0.35 < FA < 1` and `0.00012 < MD < 0.0025`; covariates: `age`, `sex`, `BMI`, `MET`, `anxiety`, `depression`; HC3 95% confidence intervals in SD units):

| Model for global mean white-matter `RF` | ME/CFS minus controls (SD, 95% HC3 CI) | Paired shift vs. 6 covariates (SD, 95% HC3 CI) |
|---|---:|---:|
| Six covariates only | -0.387 [-0.750, -0.024] | — |
| + Header-only group (`> 15.59°`, blind to intensities) | -0.085 [-0.414, +0.245] | +0.302 [+0.065, +0.539] |
| + Continuous header angle | -0.072 [-0.406, +0.263] | +0.315 [+0.055, +0.575] |
| + Anatomy-to-array group (`native pitch < 0°`) | +0.003 [-0.313, +0.320] | +0.390 [+0.130, +0.650] |

- **Bootstrap sensitivity:** Refitting both the header split and the OLS models across 5,000 diagnosis-stratified bootstraps gives a 95% percentile interval of `[+0.081, +0.527]` SD for the paired shift. The interaction between within-orientation case contrasts is uncertain (`+0.041 [-0.633, +0.716]`).
- **Alternative masks:** Across the MD-defined whole-brain mask (`RFmd`, `0.00012 < MD < 0.0025`), the six-covariate gap moves from `-0.460 [-0.865, -0.055]` to `-0.173 [-0.500, +0.154]` with the header group (paired shift `+0.287 [+0.062, +0.512]`), `-0.158 [-0.477, +0.160]` with continuous header angle, and `-0.101 [-0.431, +0.229]` with the anatomy-to-array group. Results are consistent under `0.30 < FA < 1` and `0.40 < FA < 1`.

## 3. Exact Geometry: Voxel Array vs. NIfTI Header vs. Scanner World Coordinates

- **White-matter principal axis relative to voxel array** (`0.35 < FA < 1` and `0.00012 < MD < 0.0025`): two non-overlapping clusters, -22.23 to -3.35 degrees (mean -14.26 degrees; 29 of 67 ME/CFS vs 15 of 67 controls) vs +2.85 to +30.38 degrees (mean +14.41 degrees), a 28.67-degree mean separation with a 6.20-degree empty gap.
- **NIfTI header 2nd-axis angle:** overlaps between those two groups from 12.04 to 19.03 degrees (full ranges -11.32 to 19.03 vs 12.04 to 48.92 degrees).
- **Scanner world coordinates:** transforming the same white-matter mask axis into scanner world coordinates gives a 0.68-degree mean difference between orientation groups (+17.26 vs +16.58 degrees), an estimate from the mask rather than an independent head-position measurement.

## 4. Unadjusted Four-Group Means and Participant-Number Ordering

Whole-brain white-matter `RF` (`0.35 < FA < 1` and `0.00012 < MD < 0.0025`):

| Anatomy-to-array orientation | ME/CFS mean (n) | Controls mean (n) |
|---|---:|---:|
| Negative (high-tilt batch) | 0.081570 (29) | 0.081192 (15) |
| Positive (low-tilt batch) | 0.084268 (38) | 0.084245 (52) |
| Combined (unadjusted) | 0.083101 (67) | 0.083562 (67) |

- Exact decomposition: raw difference -0.000461 equals within-orientation term +0.000140 plus group-composition term -0.000601 (the two small positive within-group differences are descriptive).
- In controls alone, the orientation shift on white-matter `RF` is -1.3 SD.
- Ordered by participant number, 38 of 45 earliest scans are high-tilt versus almost none of the last 67 scans, and patients are concentrated in the earliest-numbered scans (18 of the first 23; no scan dates are stored in Zenodo, so enrollment chronology cannot be verified directly).
- This check covers the diffusion MRI NIfTI maps only (not the paper's `1H-MRS` brain spectroscopy) and notes that Yu et al.'s published correction (`PMC13239124`) revised the biological interpretation.
