# Yu et al. (2026): Diffusion MRI Slice-Tilt Confound

Paper: Yu et al., *Human Brain Mapping* (2026), [DOI
10.1002/hbm.70505](https://doi.org/10.1002/hbm.70505); published correction
[`PMC13239124`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13239124/) (which revised
the biological interpretation).
Public data: [`Zenodo 16916830`](https://doi.org/10.5281/zenodo.16916830)
(`NII_Data_sharing_MECFS.zip`, 134 diffusion MRI scans: 67 ME/CFS patients, 67
sedentary controls).

**Verdict:** Main claim affected — one scan batch tilted MRI slices roughly 30 degrees steeper (-1.3 SD in controls alone), and adjusting for header angle cuts the white-matter gap from -0.39 to -0.09 SD; the confidence interval still leaves open a modest deficit up to 0.41 SD.

## Summary

Yu et al. reported lower brain white-matter Restricted Fraction (a diffusion MRI
measure of water restriction) in ME/CFS patients compared with sedentary controls.
An MRI scanner captures the brain as a stack of flat 2D slices, and reading the 134
public file headers shows that one batch of scans was acquired with the slice stack
tilted roughly 30 degrees steeper than the rest. That steeper slice angle lowers
white-matter Restricted Fraction by 1.3 standard deviations in healthy controls
alone, and nearly twice as many ME/CFS patients as controls fell into the high-tilt
batch (28 vs 15). Adjusting solely for the slice angle stored in the file header
shrinks the apparent white-matter gap from -0.387 SD to -0.085 SD (95% CI [-0.414,
+0.245]), though the confidence interval still leaves open a modest deficit of up to
0.41 SD.

## Main findings

Classifying all 134 scans strictly from the NIfTI header's 2nd-axis pitch angle,
before reading a single brain voxel or diagnosis label, yields a 15.59-degree split
that matches almost all (97.8%) of the 134 anatomy-based orientation labels. Ordered by participant
number, 38 of the first 45 scans sit in the high-tilt batch compared with almost
none of the last 67 scans, suggesting an acquisition-protocol change partway through the study.

| Regression model for global white-matter `RF` | ME/CFS minus controls (SD, 95% CI) | Paired shift vs. 6-covariate model |
|---|---|---|
| Published 6 covariates (`age`, `sex`, `BMI`, `MET`, `anxiety`, `depression`) | -0.387 [-0.750, -0.024] | — |
| + Header-only tilt group (`> 15.59°`, blind to voxels) | -0.085 [-0.414, +0.245] | +0.302 [+0.065, +0.539] |
| + Continuous NIfTI header angle | -0.072 [-0.406, +0.263] | +0.315 [+0.055, +0.575] |
| + Anatomy-to-array orientation group | +0.003 [-0.313, +0.320] | +0.390 [+0.130, +0.650] |

Within each slice-tilt group, unadjusted patient and control white-matter means are
nearly identical (high-tilt batch: 0.08157 vs 0.08119; low-tilt batch: 0.08427 vs
0.08425). Refitting both the header split and the regression across 5,000 stratified
bootstraps yields a 95% interval of `[+0.081, +0.527]` SD for the shift, and the
same pattern holds across alternative whole-brain and fractional-anisotropy masks.

## What holds up and limits

The authors deserve credit for releasing all 134 native NIfTI scans openly on
Zenodo. After adjusting for slice-stack angle, the 95% confidence interval (`-0.414`
to `+0.245` SD) still does not rule out a true white-matter deficit up to 0.41 SD.
In addition, this check evaluates global white-matter and whole-brain diffusion maps
only; it does not touch the paper's `1H-MRS` brain spectroscopy, cannot confirm
exact scan dates (absent from Zenodo), and cannot replace re-running the original
voxelwise Figure 3 spatial model with acquisition orientation included.

## Questions for the authors

1. Did the diffusion MRI slice-prescription protocol (such as oblique angulation or
   `b`-vector rotation during preprocessing) change partway through recruitment,
   explaining why 38 of 45 early-numbered scans vs almost none of the last 67 carry
   a ~30-degree steeper tilt?
2. Because high-tilt acquisition lowers white-matter `RF` by 1.3 SD inside healthy
   controls alone, were diffusion gradient tables rotated cleanly into image
   coordinates before `RF` fitting?
3. When NIfTI header pitch angle is added to the original voxelwise Figure 3 model —
   or when analysis is restricted to the 91 low-tilt scans — do any regional
   white-matter clusters remain significant?

## Reproduce

Runtime is about 13 seconds once the 1.05 GB Zenodo zip is cached. Full mask
sensitivities, voxel-vs-world geometry, and four-group mean decompositions are in
[DETAILS.md](DETAILS.md).

```bash
python yu-2026-mri/reproduce.py
# Or reuse an existing local download:
python yu-2026-mri/reproduce.py --zip /path/to/NII_Data_sharing_MECFS.zip
```
