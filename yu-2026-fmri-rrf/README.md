# Qiang Yu (2026) — Breath-Holding fMRI Respiration Response Function Audit

Technical audit of the public breath-holding fMRI deposit at
[`Zenodo 19078496`](https://doi.org/10.5281/zenodo.19078496) (N = 174 scans:
80 ME/CFS, 94 sedentary controls; March 18, 2026), cross-checked against native
acquisition headers from the companion deposit
[`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (see
[`../yu-2026-mri/`](../yu-2026-mri/)). Research use only; not clinical advice.

## Summary

This Zenodo archive shares brain-wide breathing-response maps from 80 ME/CFS
patients and 94 sedentary healthy controls aligned to standard `MNI152` space,
which removes how each scan was originally angled in the scanner. Checking
aggregate native scan headers across the 127 shared anonymized scan indices in
the companion deposit shows the same 30-degree slice-tilt protocol switch found
in the paired structural MRI release, with patients scanned much earlier in the
sequence than controls (p = 6.58e-6). That protocol switch coincides with a
twofold shift in whole-brain response timing across 97.3% of tilted scans and
numerical blow-ups up to 10^10 in 97.1% of amplitude maps. After adjusting for
scan tilt or protocol regime, the only whole-brain case-control signal
surviving multiple-testing adjustment drops from 264 voxels to zero
(min q = 0.8182).

## Main findings

Because all 696 deposited volumes (174 scans x 4 maps: `RRF_H`, `RRF_T`,
`RRF_O`, `RRF_W`) were resampled into `MNI152` space, every header reports
0.00 degrees of tilt. Aligning the 127 shared anonymized scan indices (of 134)
across both companion archives gives 127 of 127 agreement on group, age, and
native header pitch classification (r = 0.99999 with `yu-2026-mri`). Patients
occur much earlier in the numeric scan order than controls (mean 191.2 vs
294.5, Mann-Whitney p = 6.58e-6): in sequence <= 100 (n = 38), 71.1% are
ME/CFS and 81.8% of overlapping scans are 30-degree tilted, versus 13.7% ME/CFS
and 0.0% tilted in sequence 301–500 (n = 51).

Two map-level artifacts dominate the deposit. Whole-brain timing splits into
two regimes (n = 97 vs 77) where `RRF_T` doubles from 3.003 to 6.350 s (2.11x),
shifting 100.0% of smoothed brain voxels at FDR < 0.05 (max |t| = 17.59) and
matching 36 of 37 (97.3%) high-pitch scans (OR = 54.00, p = 1.78e-10).
Meanwhile, 169 of 174 amplitude maps (`RRF_H`, 97.1%) contain numerical
blow-ups up to 1.00e10; 6 mm smoothing expands voxels > 10,000 from 3.88% to
40.47% of the brain, yielding zero case-control voxels at p < 0.001.

Tilting scan slices by 30 degrees reverses the front-to-back timing slope
(`grad_y`) from +0.278 to -0.359 s per 100 mm (rho = -0.433, p = 3.81e-7),
replicating inside healthy controls alone (p = 0.0258) while left-right and
dorsal controls stay flat. The apparent `Cerebellum - OFC` timing difference
(unadjusted d = +0.538, p = 5.16e-4) disappears within high-pitch (p = 0.950),
within low-pitch (p = 0.210), and in adjusted regression (p = 0.132). Across
240,700 consensus voxels, the dataset's sole FDR < 0.05 signal (264 voxels)
drops to 0 under every protocol or tilt control (239 voxels at p < 0.001 vs
240.7 null expectation).

### Whole-brain `RRF_T_smooth6mm` sensitivity across 240,700 consensus voxels

| Whole-brain model (`RRF_T_smooth6mm`) | N | FDR < 0.05 voxels | p < 0.001 (null = 240.7) | max \|t\| | min q |
|---|---:|---:|---:|---:|---:|
| `Age + Sex + GlobalMean` | 174 | 264 | 1,942 | 5.280 | 0.0236 |
| `+ Regime + ID` | 174 | 0 | 780 | 4.688 | 0.2080 |
| `+ LinearTilt(grad_y, grad_z)` | 174 | 0 | 723 | 4.623 | 0.2810 |
| `+ Regime + ID + LinearTilt` | 174 | 0 | 412 | 4.852 | 0.4649 |
| Overlap: `Age + Sex + GlobalMean` | 127 | 0 | 434 | 5.108 | 0.2260 |
| Overlap: `+ 16916830 Pitch` | 127 | 0 | 239 | 4.749 | 0.8182 |
| Overlap: `+ Pitch + Regime + ID` | 127 | 0 | 196 | 4.800 | 0.6222 |

## What holds up and limits

Sharing preprocessed whole-brain RRF maps publicly ahead of publication is
valuable, and all 696 volumes are clean of NaNs and duplicate `RRF_H` maps.
Because `Zenodo 19078496` omits raw 4D breath-holding fMRI time series and
respiration-belt traces and no companion manuscript was published at deposit
time, this audit cannot re-estimate RRF fits from raw series. Only aggregate
alignment counts are reported, with zero subject IDs.

## Questions for the authors

1. Did a scanner or processing change partway through recruitment create the
   30-degree tilt switch and twofold bimodal RRF timing regime?
2. Could raw 4D breath-holding time series and regularized deconvolution fits
   (removing 10^10 `RRF_H` singularities) be shared or analyzed within one
   acquisition pitch?
3. When adjusting for acquisition pitch and scan order in the forthcoming
   manuscript, do any whole-brain or ROI differences remain?

## Reproduce

Fetches `Zenodo 19078496` maps and 5 batched HTTP Multi-Range header reads
(~467 KB) from `Zenodo 16916830`:

```bash
python yu-2026-fmri-rrf/reproduce.py
# Optional: --cache-dir /path/to/cache --rrf-zip /path/to/RRF.zip --nii-zip /path/to/NII.zip
```

See [DETAILS.md](DETAILS.md) for the spatial gradient table, negative-control
checks, stratified `Cerebellum - OFC` models, and regime-shift statistics.
