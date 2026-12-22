# Detailed Verification Notes: DTI-ALPS Public GWAS Reanalysis

Complete dataset accessions, eigenvalue tests, exploratory variance-share
models, and literature context supporting [README.md](README.md). Research use
only; this methodological critique does not evaluate clinical fluid clearance
rates or establish any disease mechanism.

## Context and Prior Critiques

- **Evaluated ME/CFS study:** DOI
  [`10.3389/fnins.2026.1875420`](https://doi.org/10.3389/fnins.2026.1875420)
  compared 31 ME/CFS patients with 27 controls using 3 T MRI and hand-placed
  3 mm regions in adults aged 18–65 (global ALPS index 1.44 vs 1.51, p = 0.014,
  FDR 0.028; lower on the right side, not on the left) and inferred impaired
  glymphatic function. Stated limitations cover small cross-sectional sample
  size, handedness, sleeping position, manual region placement, algorithm, and
  sex, without addressing crossing fibers or white-matter tissue geometry.
- **Prior imaging critiques:** Crossing-fiber and tissue-geometry confounding
  of ALPS has been shown directly in imaging studies: DOI
  [`10.1093/braincomms/fcae421`](https://doi.org/10.1093/braincomms/fcae421)
  (2024), Schilling et al. (2025, DOI
  [`10.1002/hbm.70282`](https://doi.org/10.1002/hbm.70282)), and a 2026 review
  led by the index's originator (DOI
  [`10.1007/s11604-026-02035-0`](https://doi.org/10.1007/s11604-026-02035-0),
  published after the ME/CFS paper was accepted).
- **Source ALPS GWAS credit:** Huang et al. (*Nature Communications* 2025, DOI
  [`10.1038/s41467-024-55706-9`](https://doi.org/10.1038/s41467-024-55706-9))
  reported genetic correlations between ALPS and lateral ventricular volume
  (-0.47 to -0.42), and also reported that 85.7% of lead ALPS variants survive
  adjustment for whole-brain `FA` and `MD`.

## Public Upstream Summary-Level Datasets

No controlled-access or participant-level records are used:

- **UK Biobank ALPS index GWAS** (n = 31,021):
  [`GCST90454295`](https://www.ebi.ac.uk/gwas/studies/GCST90454295) (bilateral
  mean), `GCST90454294` (right), `GCST90454293` (left).
- **Extensive white-matter perivascular spaces** (n = 38,598, binary yes/no
  reading from a partly overlapping sample):
  [`GCST90244151`](https://www.ebi.ac.uk/gwas/studies/GCST90244151).
- **Oxford BIG40 dMRI eigenvalues, MO, ISOVF, and CSF** (n = 31,356 to 33,224):
  `https://open.oxcin.ox.ac.uk/ukbiobank/big40/release2/stats33k/` (IDPs
  `0003`, `1551–1552`, `1567–1568`, `2076–2077`, `2092–2093`, and `MD/L1/L2/L3`
  `1626–1787`).
- **DecodeME GWAS-1** (15,579 cases, 259,909 controls):
  [`OSF:rgqs3`](https://osf.io/rgqs3/)
  ([DOI 10.1101/2025.08.06.25333109](https://doi.org/10.1101/2025.08.06.25333109)).
- **EUR HapMap3 LD scores:** GenomicSEM primary reference (987,858 aligned
  SNPs for eigenvalue fits; 917,486 for DecodeME) and
  [`Zenodo 10515792`](https://zenodo.org/records/10515792) phase-3 sensitivity
  reference.

## Detailed Eigenvalue, Variance-Share, and DecodeME Results

1. **Diffusion eigenvalue covariance (in within-tract MD SD units estimated
   from GWAS z-scores):**
   - `λ1` (largest axis): -0.1057 [-0.1476, -0.0637], p = 8.02e-7.
   - `λ3` (smallest axis): -0.1173 [-0.1561, -0.0785], p = 3.06e-9.
   - `λ2` (middle axis): +0.0476 [+0.0127, +0.0825], p = 7.53e-3, coming
     primarily from superior corona radiata (`SCR`: +0.0804 [+0.0426, +0.1181],
     p = 3.06e-5) and absent in superior longitudinal fasciculus alone (`SLF`:
     +0.0149 [-0.0226, +0.0524], p = 0.437).
   - Joint Wald tests reject both an isolated middle-axis shift
     (chi2(2) = 36.81, p = 1.02e-8) and a fixed-trace perpendicular swap
     (chi2(2) = 70.34, p = 5.31e-16). Rejecting the fixed-trace swap also
     rejects the simplest two-fiber crossing-fiber model at constant total
     diffusivity; the pattern combines a wider `λ2 - λ3` gap with lower total
     diffusivity.
   - Genetic correlation with `λ2 - λ3`: `r_g` = +0.827 [+0.782, +0.871]
     (+0.849 phase-3) in `SCR` and +0.419 [+0.324, +0.515] (+0.376 phase-3) in
     `SLF`. High correlation is expected by construction because ALPS is
     approximately `λ2 / λ3` on overlapping UK Biobank diffusion tensors
     (cross-trait LDSC intercept correlations +0.655 in `SCR` and +0.422 in
     `SLF`).
2. **Single-predictor and exploratory 2-predictor R² (statistical shares of
   ALPS common-variant variance, not shares of physiology):**
   - Single predictors: 4-region mean tensor mode (`MO`) 44.6% [35.9%, 53.4%]
     (45.2% phase-3); ventricular CSF volume (`VM`) 30.8% [22.3%, 39.2%]
     (33.2% phase-3); 4-region free water (`ISOVF`) 0.6% (0.0% phase-3);
     extensive perivascular spaces (`PVS`) 0.7% (0.9% phase-3; PVS heritability
     z = 5.9 primary / 4.1 phase-3).
   - Exploratory 2-predictor sets (checked among five sets after inspecting the
     data): `MO + VM` = 53.1% [45.5%, 60.6%] (55.9% phase-3), with tensor mode
     adding ~22 percentage points above ventricular volume (mean diffusivity,
     orientation dispersion, or mode in an unrelated tract add at most ~1.5
     points). `ISOVF + VM` = 30.8% (33.7% phase-3), and `ISOVF + PVS` = 0.9%
     (indistinguishable from noise; plausible upper bound ~6–8%).
3. **Prespecified same-side test (did not reach threshold):** Same-side minus
   opposite-side `ALPS x -MO` (prespecified threshold +0.015) = +0.0033
   [-0.0012, +0.0078], p = 0.146 (phase-3 +0.0040 [-0.0001, +0.0080]); an
   anterior-posterior check also missed threshold.
4. **DecodeME GWAS-1 genetic correlation:** Against 917,486 SNPs, genetic
   covariance = +0.0069 [-0.0170, +0.0308] (p = 0.570), `r_g` = +0.027 [-0.065,
   +0.118] (p = 0.571; phase-3 +0.011 [-0.093, +0.115]). Direct 2-trait per-SNP
   LDSC cross-check (987,905 SNPs): `r_g` = +0.024 [-0.068, +0.115]
   (p = 0.614).
5. **Intermediate matrices:** [`reproduce.py`](reproduce.py) reads pre-computed
   LDSC jackknife covariance files (`axes_primary.npz`, `initial_primary.npz`,
   `calibration.csv`, plus optional `*_phase3.npz`) not bundled in this
   repository.
