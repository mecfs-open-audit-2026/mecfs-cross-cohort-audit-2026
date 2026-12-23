# Azcue et al. (2026): GPCR Autoantibodies in Post-COVID Condition and ME/CFS Audit

Paper: N. Azcue, A. Prada, R. Del Pino, M. Acera, T. Fernández-Valle, N. Ayo-Mentxakatorre, T. Pérez-Concha, A. Murueta-Goyena, J. V. Lafuente, A. López de Munain, G. Ruiz Irastorza, L. Ribacoba, I. Gabilondo, B. Tijero-Merino, and J. C. Gómez-Esteban, *Scientific Reports* (May 5, 2026; vol. 16, 20609), [DOI 10.1038/s41598-026-49131-9](https://doi.org/10.1038/s41598-026-49131-9) (`PMC13334049`, PMID 42082542).  
Public data: `PMC13334049` XML (Table 1 and text) and `MOESM1` (`41598_2026_49131_MOESM1_ESM.docx`, cognitive test list only). No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — for claimed group differences and clinical links of G protein-coupled receptor (GPCR) autoantibodies, 0 of 7 continuous antibodies pass Benjamini–Hochberg false discovery rate (BH-FDR) adjustment (smallest q = 0.291), CellTrend "pathological" M4R positivity is triple in healthy controls (58.3%) versus patients, and Table 1 and subgroup models show shifted columns, copied cells, impossible stars, impossible degrees of freedom, and large undisclosed missingness.

## Summary

Azcue and colleagues assayed plasma autoantibodies against seven adrenergic and muscarinic G protein-coupled receptors (GPCRs; CellTrend enzyme-linked immunosorbent assay, ELISA) with autonomic and cognitive tests in 96 post-COVID condition (PCC) patients, 59 myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) patients, and 36 healthy controls (HCs; 191 total). Across the seven continuous analysis of covariance (ANCOVA) tests, the sole nominal hit — beta-2 adrenergic receptor (`β2R`, F = 3.15, p = 0.045) — fails 5% and 20% BH-FDR (q = 0.291), uses parametric ANCOVA under extreme skew (26.2× variance ratio), and shifts Table 1 post-hoc p-values one column left. Under CellTrend cutoffs, muscarinic M4 (`M4R`) positivity is inverted (58.3% of HCs vs 18.6% of ME/CFS and 21.9% of PCC; omitted from Abstract), 58.3% of HCs also test "pathological" on alpha-1 (`α1R`), and binary muscarinic M3 (`M3R`) positivity is null (p = 0.919). Table 1 and subgroup regressions also show copied cells, impossible stars, impossible residual degrees of freedom (186 in subgroups of 36–96), and large undisclosed missingness.

## Main findings

| Check (`PMC13334049` XML & Table 1) | Paper reported | Public-file audit |
|---|---|---|
| Continuous antibodies (7 ANCOVAs, df = 2, 186) | `β2R` F = 3.15* (p = 0.046); PCC vs HC 0.031, ME/CFS vs HC 0.033 | 0 of 7 pass 5% or 20% BH-FDR (`β2R` p = 0.0451, q = 0.2912); coefficient of variation (CV) 190.3%–226.8%, 26.2× variance ratio; `β2R` post-hocs shifted left 1 column (PCC 11.35 vs HC 9.57 least significant difference, LSD, p = 0.726, Welch p = 0.344; ME/CFS vs PCC blank) |
| CellTrend "pathological" rates (`M4R`, `α1R`, `M3R`, `β2R`) | `M4R` chi-square = 20.89 (p <= 0.001); `M3R` chi-square = 12.48 (p = 0.014) | `M4R` is ~3× higher in HCs (58.3%) than ME/CFS (18.6%) or PCC (21.9%; binary chi-square = 20.89, p = 2.9e-5); `α1R` is 58.3% in HCs (p = 0.971); binary `M3R` is null (p = 0.919; 12.48 uses df = 4 with unreported borderline counts); `β2R` rates (21.5%, 27.5%) cannot arise from 96 or 59 |
| Table 1 copied cells, stars & outlier | `M3R`/`M4R` F = 0.03 vs 2.52; Tilt F = 0.05, 0.16, 13.26***; Visual memory F = 1.94***; HC `E/I` 3.64 (13.80) | ME/CFS (9.28 ± 8.77) and HC (11.75 ± 17.69) are identical across `M3R` and `M4R`; Tilt F-values copy Supine; p(2, 185) is 0.147 for Visual memory F = 1.94*** and 0.087 for Visuoconstructive F = 2.47*; HC `E/I` SD (13.80 vs 0.13–0.14) indicates an uncleaned outlier |
| Subgroup models & missingness | `F(2, 186)` / `F(4, 186)` in subgroups of 36–96; PCC `β2R`–COMPASS-31 r = 0.27, p = 0.048 | Residual df2 = 186 is the full-cohort df, impossible in subgroups; PCC `β2R`–COMPASS-31 p = 0.048 matches about half the PCC subgroup (~44% missing vs p = 0.0078 at 96); PCC/ME/CFS stepwise models imply ~22%–39% missingness |

## What holds up and limits

The authors openly disclose *"no correction for multiple comparisons"*, that ELISA binding does *"not directly assess functional receptor activity"*, that principal component analysis (PCA) showed *"no clear separation between PCC, ME/CFS, and HCs"*, modest group differences with *"substantial overlap"*, and unadjusted medications. Large autonomic (`COMPASS-31`), fatigue (`MFIS`), and cognitive gaps between patients and controls appear in Table 1, though several cognitive post-hocs show alignment errors. Without raw data, rank-based ANCOVAs cannot be re-run. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are about 0.6 standard deviations (SD) for ME/CFS (59) or PCC (96) versus HCs (36).

## Questions for the authors

1. Do any continuous autoantibodies survive non-parametric testing and BH-FDR across the seven receptors, and can the `β2R` column shift and copied `M3R`/`M4R` and Supine/Tilt entries be corrected?
2. Why did 58.3% of HCs test "pathological" on `M4R` and `α1R`, and what were the complete normal, borderline, and pathological counts and per-assay denominators?
3. What were the analyzed sizes and degrees of freedom behind the subgroup models (`df2 = 186`) and PCC `β2R`–`COMPASS-31`, and how does removing the extreme control `E/I` outlier change Table 1?
4. Could the de-identified dataset be shared under controlled access?

## Reproduce

Runs cold in ~1 s (~107 MiB peak memory), downloading `PMC13334049` XML and `MOESM1` live. Zero sex complements below five, healthy-control `β1R` counts below five, small missing counts, single-subject outlier estimates, or emails are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python azcue-2026-scirep-gpcr-autoantibodies/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
