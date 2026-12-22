# DTI-ALPS Methodological Critique (Public GWAS Reanalysis)

> **Research use only — not clinical advice.** This module is a **methodological critique** adding a genetic line of evidence to published imaging critiques of the diffusion-tensor imaging analysis along the perivascular space (`DTI-ALPS`) index as applied to ME/CFS (DOI [`10.3389/fnins.2026.1875420`](https://doi.org/10.3389/fnins.2026.1875420)). It is **NOT positive evidence of glymphatic impairment** and does not measure fluid clearance.

## Context: The Paper Evaluated & Prior Imaging Critiques

- **Evaluated ME/CFS paper:** DOI [`10.3389/fnins.2026.1875420`](https://doi.org/10.3389/fnins.2026.1875420) compared `31` ME/CFS patients with `27` controls using `3 T` MRI and hand-placed `3 mm` regions in adults aged `18–65` (global ALPS index `1.44` vs `1.51`, `p = 0.014`, FDR `0.028`; lower on the right side, not on the left) and concluded that glymphatic function was impaired. Its stated limitations cover small cross-sectional sample size, handedness, sleeping position, manual region placement, algorithm, and sex, but do not mention crossing fibers or white-matter tissue geometry.
- **Prior imaging critiques:** Direct imaging studies have already shown crossing-fiber and tissue-geometry confounding of ALPS: DOI [`10.1093/braincomms/fcae421`](https://doi.org/10.1093/braincomms/fcae421) (2024), Schilling et al. (2025, DOI [`10.1002/hbm.70282`](https://doi.org/10.1002/hbm.70282)), and a 2026 review led by the index's originator (DOI [`10.1007/s11604-026-02035-0`](https://doi.org/10.1007/s11604-026-02035-0); published after the ME/CFS paper was accepted, so the authors are not faulted for omitting it).
- **Source ALPS GWAS credit:** Huang et al. (*Nature Communications* 2025, DOI [`10.1038/s41467-024-55706-9`](https://doi.org/10.1038/s41467-024-55706-9)) already reported genetic correlations between ALPS and lateral ventricular volume (`-0.47` to `-0.42`), and also reported on the other side that `85.7%` of lead ALPS variants survive adjustment for whole-brain `FA` and `MD`.

## Public Upstream Datasets

All upstream datasets are 100% public summary-level GWAS releases (no controlled-access data, no participant-level records):

- **UK Biobank ALPS index GWAS** (`n = 31,021`): [`GCST90454295`](https://www.ebi.ac.uk/gwas/studies/GCST90454295) (bilateral mean), `GCST90454294` (right), `GCST90454293` (left).
- **Extensive white-matter perivascular spaces** (`n = 38,598`, binary yes/no reading from a partly overlapping sample): [`GCST90244151`](https://www.ebi.ac.uk/gwas/studies/GCST90244151).
- **Oxford BIG40 dMRI eigenvalues, MO, ISOVF, and CSF** (`n = 31,356`–`33,224`): `https://open.oxcin.ox.ac.uk/ukbiobank/big40/release2/stats33k/` (IDPs `0003`, `1551–1552`, `1567–1568`, `2076–2077`, `2092–2093`, and `MD/L1/L2/L3` `1626–1787`).
- **DecodeME GWAS-1** (`15,579` cases, `259,909` controls): [OSF `rgqs3`](https://osf.io/rgqs3/) (DOI [`10.1101/2025.08.06.25333109`](https://doi.org/10.1101/2025.08.06.25333109)).
- **EUR HapMap3 LD scores:** GenomicSEM primary reference (`987,858` aligned SNPs for eigenvalue fits; `917,486` for DecodeME) and [Zenodo `10515792`](https://zenodo.org/records/10515792) phase-3 sensitivity reference.

## Key Findings

1. **Shared genetic signal with the `λ2 − λ3` eigenvalue gap (primary LD panel; phase-3 in parentheses):** In units of the within-tract SD of mean diffusivity (estimated from GWAS z-scores), higher ALPS covaries with *lower* diffusion along both the largest (`λ1`: **`-0.1057`** `[-0.1476, -0.0637]`, `p = 8.02e-07`) and smallest (`λ3`: **`-0.1173`** `[-0.1561, -0.0785]`, `p = 3.06e-09`) principal axes and *higher* diffusion along the middle axis (`λ2`: **`+0.0476`** `[+0.0127, +0.0825]`, `p = 7.53e-03`), with the `λ2` result coming mainly from superior corona radiata (`SCR`: **`+0.0804`** `[+0.0426, +0.1181]`, `p = 3.06e-05`) and absent in superior longitudinal fasciculus alone (`SLF`: **`+0.0149`** `[-0.0226, +0.0524]`, `p = 0.437`). Joint Wald tests reject both an isolated middle-axis shift (`χ²(2) = 36.81`, `p = 1.02e-08`) and a fixed-trace perpendicular swap (`χ²(2) = 70.34`, `p = 5.31e-16`) — note that rejecting the fixed-trace swap also rejects the simplest crossing-fiber model (a pure exchange between two perpendicular fiber populations at fixed total diffusivity); the observed pattern is a wider `λ2 − λ3` gap together with lower overall diffusivity.
   - **Genetic correlation with `λ2 − λ3`:** **`r_g = +0.827`** `[+0.782, +0.871]` (**`+0.849`** phase-3) in `SCR` and **`+0.419`** `[+0.324, +0.515]` (**`+0.376`** phase-3) in `SLF`. **A high correlation is expected by construction**, because ALPS is approximately `λ2/λ3` computed from the same diffusion tensors in overlapping UK Biobank participants (cross-trait LDSC intercept correlations **`+0.655`** in `SCR` and **`+0.422`** in `SLF`). These summary statistics show that ALPS is not specific to fluid movement, but cannot determine how much of its signal reflects directional water movement versus fiber geometry.
   - **Single-predictor and exploratory `R²` in ALPS common-variant variance (statistical variance shares, not shares of physiology):**
     - Single predictors: 4-region mean tensor mode (`MO`) alone **`44.6%`** `[35.9%, 53.4%]` (`45.2%` phase-3); ventricular CSF volume (`VM`) alone **`30.8%`** `[22.3%, 39.2%]` (`33.2%` phase-3); 4-region mean free water (`ISOVF`) alone **`0.6%`** (`0.0%` phase-3); perivascular spaces (`PVS`) alone **`0.7%`** (`0.9%` phase-3; PVS heritability is detectable, `z = 5.9` primary / `4.1` phase-3).
     - Exploratory 2-predictor sets: in an exploratory analysis (one of five predictor sets checked after inspecting the data), `MO + VM` accounts for **`53.1%`** `[45.5%, 60.6%]` (`55.9%` phase-3) — tensor mode adds **`~22` percentage points** on top of ventricular volume (whereas mean diffusivity, orientation dispersion, or mode in an unrelated tract add at most `~1.5` points). By contrast, **`ISOVF + VM` accounts for `30.8%` (`33.7%` phase-3)**, identical to ventricular volume alone, and **`ISOVF + PVS` shows no detectable share** (point estimate `0.9%`, indistinguishable from noise; plausible upper end roughly `6–8%`).
   - **Prespecified same-side test (did not reach threshold):** A prespecified same-side minus opposite-side test intended to separate local crossing-fiber geometry from a global fluid effect (`ALPS × −MO`, prespecified threshold `+0.015`) gave **`+0.0033`** `[-0.0012, +0.0078]` (`p = 0.146`; phase-3 `+0.0040` `[-0.0001, +0.0080]`) and missed its threshold; an anterior-posterior check also missed.
2. **Null ME/CFS genetic correlation:** Against DecodeME GWAS-1 (`917,486` SNPs), ALPS yields genetic covariance **`+0.0069`** `[-0.0170, +0.0308]` (`p = 0.570`), **`r_g = +0.027`** `[-0.065, +0.118]` (`p = 0.571`; phase-3: **`r_g = +0.011`** `[-0.093, +0.115]`). A direct 2-trait per-SNP LDSC cross-check (`987,905` SNPs) gives **`r_g = +0.024`** `[-0.068, +0.115]` (`p = 0.614`). **Genetic correlations beyond roughly `±0.12` are unlikely; this does not test whether ME/CFS patients differ in ALPS for non-inherited (acquired) reasons.**

## Population & Reproducibility Notes

- **Population & ROI difference:** UK Biobank imaging consists of older community adults measured with automated TBSS regions, whereas the ME/CFS paper used hand-placed `3 mm` regions in adults aged `18–65`.
- **Intermediate matrices:** [`reproduce.py`](reproduce.py) prints results from pre-computed LDSC jackknife covariance matrices (`axes_primary.npz`, `initial_primary.npz`, `calibration.csv`, plus optional `*_phase3.npz`) that are **not bundled in this repository**; `--download` fetches the 29 public EBI/BIG40 GWAS files (`~7 GB`), and DecodeME GWAS-1 must be downloaded separately from OSF [`rgqs3`](https://osf.io/rgqs3/).

## Usage

```bash
# Run from pre-computed LDSC jackknife covariance matrices:
python dti-alps-2026/reproduce.py --data-dir /path/to/ldsc_outputs
# Optional direct per-SNP LDSC cross-check (O vs AM):
python dti-alps-2026/reproduce.py --data-dir /path/to/ldsc_outputs --snp-dir /path/to/aligned_snps
# Optional: stream the 29 public EBI/BIG40 summary statistics (~7 GB):
python dti-alps-2026/reproduce.py --data-dir /path/to/download_dir --download
```

This audit tests whether the ALPS index isolates directional fluid transport or shares substantial common-variant variance with diffusion-tensor geometry; it does not evaluate clinical clearance rates or prove any disease mechanism.
