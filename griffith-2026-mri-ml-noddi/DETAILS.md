# Detailed Verification Notes: Griffith University / NCNED (Dec 2026) MRI Audits

Complete simulation tables, family-size breakpoints, and winner's-curse checks
supporting [README.md](README.md). Research use only; not clinical advice.

## Publications and Live Inputs

- **Part A (Dec 2, 2026):** Huynh et al., *Frontiers in Neurology* 2026, DOI
  [`10.3389/fneur.2026.1906190`](https://doi.org/10.3389/fneur.2026.1906190)
  ([`PMC13873781`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13873781/)) —
  *"Assessment of supervised machine learning approaches for distinguishing
  ME/CFS from healthy controls using MRI-derived brain features"* (`AUC = 0.86`).
  Parsed live from JATS XML and `Data_Sheet_1.docx` (NCBI PMC OA S3 /
  E-utilities).
- **Part B (Dec 18, 2026):** Singh et al., *Frontiers in Neuroscience* 2026,
  DOI [`10.3389/fnins.2026.1986467`](https://doi.org/10.3389/fnins.2026.1986467)
  — *"Neurite orientation dispersion and density imaging reveals brain
  microstructural alterations in ME/CFS and long COVID"*. Parsed live from
  Frontiers NLM XML (`10.3389/fnins.2026.1986467/xml/nlm`). Neither study
  deposited raw MRI features or analysis code.

## Part A — Huynh et al. (`PMC13873781`) Full Simulation Breakdown

| Scenario (N = 173: 106 ME/CFS vs 67 HC) | Live-computed metric |
|---|---|
| Table 1 Sex alone (76/106 vs 23/67 F; OR = 4.85, p = 1.74e-6) | Zero-biology `AUC = 0.6868 [0.6084–0.7653]` |
| Table 1 Age alone (45.12 ± 12.39 vs 39.85 ± 12.11 y; p = 0.0065) | Zero-biology `AUC = 0.6195 [0.5356–0.7034]` |
| Table 1 `Sex + Age` combined (preserved by `CovBat` `mod`) | Zero-biology `AUC = 0.7381 [0.6652–0.8110]` (Scanner p = 0.533) |
| Pure white noise (p = 279, 10 MC reps, 3-stage selection 279 -> 26) | Leaked LR = 0.8674 ± 0.0237, SVM = 0.8572 vs leak-free 0.4889 / 0.4920 (+0.3785 / +0.3652 bias) |
| Zero ME/CFS + `CovBat`-preserved Sex & Age MRI proxy (p = 279) | Leaked LR = 0.8978 ± 0.0156, SVM = 0.8922 vs leak-free 0.5983 / 0.6021 (+0.2994 / +0.2900 bias) |
| `Data_Sheet_1.docx` hyperparameter narrowing | Verbatim `"narrower, feature-specific search ranges"` + `SVM C in [10^-1.8, 10^-1.7]` (0.10 log10-decade); Table 5 `Testing > Validation` AUC in 4/5 models |

## Part B — Singh et al. (`10.3389/fnins.2026.1986467`) Multiplicity, Voxels, and CIs

| Family size / correction applied to all 11 reported clusters | Total survivors (< 0.05) | ME/CFS vs HC survivors |
|---|---:|---:|
| Published pre-filtered BH (`m = 11` only; exact 4-decimal match) | 11/11 (cannot remove p < 0.05 rows) | 2/2 (q = 0.008, 0.022) |
| BH across `m = 18` directional maps (3 NODDI metrics x 6 contrasts) | 8/11 | 2/2 (q = 0.013, 0.036) |
| BH across `m = 25` (first breakpoint) / `m = 36` (2 clusters/map) | 7/11 (`R Precentral` q = 0.050 / 0.072) | 1/2 |
| BH across `m = 70` (second breakpoint) / `m = 100` / Bonferroni `m = 18` | 4/11 | 0/2 (`L SMA` q = 0.050 / 0.071 / 0.090; `R Precentral` q = 0.140 / 0.200 / 0.288) |

- **Long COVID brainstem stability:** The three Long COVID brainstem `NDI`
  clusters survive every family size listed above; the two ME/CFS vs HC
  clusters are fragile under broader family-size correction across maps rather
  than eliminated at `m = 18`.
- **Voxel inflation and unsmoothed RFT:** 69–99 reported 1 mm³ voxels equal
  8.6–12.4 native 2 mm³ acquisition voxels with `"No additional spatial
  smoothing"` (`FWHM = 0 mm`), sitting on the cortical CSF boundary where
  healthy-control `FWF` reaches 0.51.
- **Impossible 95% CIs:** `Right amygdala` ME/CFS (0.54 ± 0.04) reports
  [0.50, 0.54] (exact parametric 95% CI [0.527, 0.553]); `Left pons` ME/CFS
  (0.70 ± 0.03) reports [0.67, 0.70] (exact [0.690, 0.710]).
- **Additional covariates:** 0 mentions of BMI or head motion, +9.42 yr older
  Long COVID cohort (p = 0.0136), and 0 FDR-surviving clinical correlations.
- **Winner's-curse simulation (n = 19 vs 32, M = 2,000 independent loci,
  p < 0.001):** Under pure null (true d = 0.0), mean selected d = 1.04 (95th
  percentile peak = 1.27); under modest true d = 0.4–0.6, median peak
  d = 1.53–1.77 (95th percentile = 1.79–1.98).
