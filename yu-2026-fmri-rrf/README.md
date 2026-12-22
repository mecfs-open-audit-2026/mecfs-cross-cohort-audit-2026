# Qiang Yu (2026) — Breath-Holding fMRI Respiration Response Function Audit

Technical audit of [`Zenodo 19078496`](https://doi.org/10.5281/zenodo.19078496)
(N = 174 scans: 80 ME/CFS, 94 sedentary controls; March 18, 2026), cross-checked
against native diffusion MRI headers from
[`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830) (see
[`../yu-2026-mri/`](../yu-2026-mri/)). **No published claim is tested here:** no
paper or preprint on these RRF maps was found as of December 22, 2026; the
264-voxel model below is our own exploratory check. Research use only; not
clinical advice.

## Summary

This Zenodo archive shares brain-wide breathing-response maps from 80 ME/CFS
patients and 94 sedentary controls resampled into `MNI152` space, which removes
native slice orientation. Matching 127 overlapping scan indices against the
companion diffusion deposit (`Zenodo 16916830`) shows that diffusion scans from
the same sessions or participants switched tilt by ~30 degrees early in
recruitment (fMRI tilt itself is not deposited), and patients appear earlier in
the scan sequence than controls (p = 6.58e-6). Two map issues stand out: a
high-mean timing group with a long late tail above 20 s (commoner in early scans)
and amplitude outliers above 100 in 169 of 174 maps (largest 1e10). Adjusting for
diffusion tilt halves an unadjusted `Cerebellum - OFC` gap from +0.57 s to
+0.28 s (95% CI -0.18 to +0.75 s), leaving the remainder inconclusive rather than
null, while our exploratory 264-voxel model is fragile to scan order, subsetting
to the 127 overlapping scans, and excluding voxels above 20 s.

## Main findings

All 696 volumes (174 scans x 4 maps: `RRF_H`, `RRF_T`, `RRF_O`, `RRF_W`) have 0
NaNs, 0 duplicate `RRF_H` maps, and 0.00-degree `MNI152` affines. Across the 127
overlapping indices in `Zenodo 16916830`, group and age agree on 127 of 127 scans,
two angle formulas on the same diffusion header agree 127 of 127 (r = 0.99999),
and diffusion tilt tracks scan order (r = -0.60). Patients appear much earlier in
numeric scan order (mean 191.2 vs 294.5, p = 6.58e-6): sequence <= 100 is 71.1%
ME/CFS and 81.8% high-tilt diffusion versus 13.7% ME/CFS and 0.0% high-tilt in
sequence 301–500.

A two-component mixture separates a high-mean timing group (Regime 1, n = 97: 36
high-tilt, 36 low-tilt, and 25 without diffusion headers) from Regime 0 (n = 77).
Regime is unrelated to diagnosis (p = 0.88), and 81.8% of its mean `RRF_T` rise
(3.003 to 6.350 s; median 1.89 to 3.43 s) comes from voxels above 20 s (7.3% vs
0.2% of voxels), pointing to a possible fitting effect; even inside low-tilt
scans, Regime 1 is commoner in early scans (53.3% vs 26.7%). In `RRF_H`, 169 of
174 scans have maxima above 100 (ten reach 1e9, one reaches 1e10); 6 mm smoothing
expands voxels > 10,000 from 3.88% to 40.47%, while logs, ranks, or a cap avoid
the blow-up and still give 0 significant voxels.

Diffusion tilt is associated with the front-to-back timing slope (`grad_y`:
+0.278 vs -0.359 s per 100 mm, rho = -0.433, p = 3.81e-7; controls p = 0.0258),
though the sign change depends on extreme timing values: excluding voxels > 20 s
gives +0.386 vs +0.195 with no reversal. For `Cerebellum - OFC` (`RRF_T`),
adjusting for diffusion tilt in the 127 overlapping scans halves the gap from
+0.57 s (+0.02 to +1.12) to +0.28 s (-0.18 to +0.75, p = 0.233; high-tilt
d = +0.02 [-0.64, +0.68], low-tilt d = +0.27 [-0.15, +0.69]); timing regime does
not explain this ROI gap (+0.83 s adjusted vs +0.81 s unadjusted).

Our exploratory smoothed `RRF_T` model (240,700 voxels; age, sex, global mean)
yields 264 FDR < 0.05 voxels, but is fragile: it is already 0 in the 127 scans
with diffusion headers before adding tilt (~66% of random 127-scan draws give 0),
0 after adjusting for scan order alone, and 0 (min q = 1.0) when excluding voxels
above 20 s with no tilt control (excluding only the 43.2 s ceiling leaves 54),
whereas regime alone leaves 111 voxels (min q = 0.029). Because neighbouring
voxels are correlated, both 434 (before tilt) and 239 (after tilt) voxels at
p < 0.001 fall within the shuffled chance range (54–547), though tilt cuts
p < 0.001 counts more than random covariates with the same group table (236 vs
median 421).

| Exploratory `RRF_T_smooth6mm` model (240,700 voxels) | N | FDR < 0.05 | p < 0.001 | max \|t\| | min q |
|---|---:|---:|---:|---:|---:|
| `Age + Sex + GlobalMean` (exploratory base) | 174 | 264 | 1,942 | 5.280 | 0.0236 |
| `+ Regime only` / `+ Scan order (ID) only` | 174 | 111 / 0 | 1,786 / 711 | 5.239 / 4.572 | 0.0287 / 0.2586 |
| `Excl. 43.2 s ceiling` / `Excl. > 20 s` (no tilt) | 174 | 54 / 0 | 1,639 / 97 | 5.516 / 4.142 | 0.0201 / 1.0000 |
| Overlap: base (before tilt) / `+ Diffusion Pitch` | 127 | 0 / 0 | 434 / 239 | 5.108 / 4.749 | 0.2260 / 0.8182 |

## What holds up and limits

Sharing preprocessed whole-brain maps ahead of publication is valuable; this
audit shows neither the absence of a group difference nor a depositor error.
Diffusion tilt is a credible confounder worth checking, but fMRI tilt is
unobserved, the tilt-adjusted ROI remainder (+0.28 s) is inconclusive rather than
null, and raw 4D fMRI and respiration traces are not deposited.

## Questions for the authors

1. Did the breath-holding fMRI scans share the ~30-degree tilt switch seen in the
   companion diffusion headers (`Zenodo 16916830`)?
2. What caused the late tail (> 20 s) in `RRF_T` and `RRF_H` maxima up to 1e10,
   and do capped or regularized fits alter group comparisons?
3. When adjusting for acquisition tilt and scan order in the forthcoming
   manuscript, do any whole-brain or ROI differences remain?

## Reproduce

Fetches `Zenodo 19078496` and 5 batched HTTP Multi-Range diffusion-header reads
(~467 KB, kept strictly in RAM with zero per-scan disk cache):

```bash
python yu-2026-fmri-rrf/reproduce.py
```

See [DETAILS.md](DETAILS.md) for spatial gradients, stratified ROI intervals, and
all sensitivity models.
