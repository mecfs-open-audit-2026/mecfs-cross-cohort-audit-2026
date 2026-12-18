# DTI-ALPS Methodological Critique (Public GWAS Reanalysis)

> **Important:** This module is a **methodological critique** of the diffusion-tensor imaging analysis along the perivascular space (`DTI-ALPS`) index as applied to ME/CFS (DOI [`10.3389/fnins.2026.1875420`](https://doi.org/10.3389/fnins.2026.1875420)). It is **NOT positive evidence of glymphatic impairment**.

All upstream datasets are 100% public summary-level GWAS releases (no controlled-access data, no participant-level records, no hardcoded outputs):

- **UK Biobank ALPS index GWAS** (`n = 31,021`): [`GCST90454295`](https://www.ebi.ac.uk/gwas/studies/GCST90454295) (bilateral mean), `GCST90454294` (right), `GCST90454293` (left).
- **Extensive white-matter perivascular spaces** (`n = 38,598`): [`GCST90244151`](https://www.ebi.ac.uk/gwas/studies/GCST90244151).
- **Oxford BIG40 dMRI eigenvalues, MO, ISOVF, and CSF** (`n = 31,356`–`33,224`): `https://open.oxcin.ox.ac.uk/ukbiobank/big40/release2/stats33k/` (IDPs `0003`, `1551–1552`, `1567–1568`, `2076–2077`, `2092–2093`, and `MD/L1/L2/L3` `1626–1787`).
- **DecodeME GWAS-1** (`15,579` cases, `259,909` controls): [OSF `rgqs3`](https://osf.io/rgqs3/) (DOI [`10.1101/2025.08.06.25333109`](https://doi.org/10.1101/2025.08.06.25333109)).
- **EUR HapMap3 LD scores:** GenomicSEM primary reference (`987,858` aligned SNPs for eigenvalue fits; `917,486` for DecodeME) and [Zenodo `10515792`](https://zenodo.org/records/10515792) phase-3 sensitivity reference.

## Key Findings

1. **Crossing-fiber eigenvalue-gap confounding (primary LD panel; phase-3 in parentheses):** Higher ALPS index covaries with *lower* diffusion along both the largest (`λ1`: **`-0.1057`** `[-0.1476, -0.0637]`, `p = 8.02e-07`) and smallest (`λ3`: **`-0.1173`** `[-0.1561, -0.0785]`, `p = 3.06e-09`) principal axes and *higher* diffusion along the middle axis (`λ2`: **`+0.0476`** `[+0.0127, +0.0825]`, `p = 7.53e-03`). Joint Wald tests reject both an isolated middle-axis shift (`χ²(2) = 36.81`, `p = 1.02e-08`) and a fixed-trace perpendicular swap (`χ²(2) = 70.34`, `p = 5.31e-16`).
   - Genetic correlation with the crossing-fiber eigenvalue gap (`λ2 − λ3`): **`r_g = +0.827`** `[+0.782, +0.871]` (**`+0.849`** phase-3) in superior corona radiata (SCR) and **`+0.419`** `[+0.324, +0.515]` (**`+0.376`** phase-3) in superior longitudinal fasciculus (SLF).
   - Mean 4-region tensor shape (`MO`) plus ventricular CSF volume (2 predictors) explains **`53.1%`** `[45.5%, 60.6%]` (**`55.9%`** phase-3) of modeled common-variant variance in ALPS, versus **`0.9%`** `[-1.4%, 3.2%]` (**`1.0%`** phase-3) for mean `ISOVF` plus perivascular spaces. Shared UKB imaging scans mean both tissue geometry and directional water movement can contribute.
2. **Null ME/CFS genetic correlation:** Against DecodeME GWAS-1 (`917,486` SNPs), ALPS yields genetic covariance **`+0.0069`** `[-0.0170, +0.0308]` (`p = 0.570`), **`r_g = +0.027`** `[-0.065, +0.118]` (`p = 0.571`; phase-3: **`r_g = +0.011`** `[-0.093, +0.115]`). A direct 2-trait per-SNP LDSC cross-check (`987,905` SNPs) gives **`r_g = +0.024`** `[-0.068, +0.115]` (`p = 0.614`).

## Usage

```bash
python reproduce.py --data-dir /path/to/ldsc_outputs
# Optional direct per-SNP LDSC cross-check (O vs AM):
python reproduce.py --data-dir /path/to/ldsc_outputs --snp-dir /path/to/aligned_snps
# Optional: stream raw public EBI/BIG40 summary statistics (~6 GB):
python reproduce.py --data-dir /path/to/download_dir --download
```

This audit tests whether the ALPS index isolates directional fluid transport or shares substantial common-variant variance with diffusion-tensor geometry; it does not evaluate clinical clearance rates or prove any disease mechanism.
