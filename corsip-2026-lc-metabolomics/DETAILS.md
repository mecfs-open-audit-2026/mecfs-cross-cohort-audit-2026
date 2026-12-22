# Detailed Verification Notes — CORSIP Multi-Omics Study (2026, `PMC13275656`)

Technical supplement to [README.md](README.md). All results below are computed live by
[`reproduce.py`](reproduce.py) from the public GitHub repository
[`estefespin/CORSIP_omics`](https://github.com/estefespin/CORSIP_omics)
(`SubjectsNoRep.csv`, `Joined_BMI.csv`, `NormNoRepNoHK.csv`,
`DifferentialExpression_Cohen.csv`, `Metabolomics_CORSIP.csv`, the 6 unfiltered LC-MS
mode matrices `HILIC_Pos/Neg`, `RP_Pos/Neg`, `Lipid_Pos/Neg`, and the 6 deposited
within-mode hit lists). Zero participant IDs or individual extreme values are emitted.

## 1. Whole-Blood NanoString Transcriptomics (N = 37: 8 LC vs 29 Controls, 750 Genes)

- **Global multivariate separation (PERMANOVA):** One-way PERMANOVA across all 750
  genes reproduces the paper's published result (F = 2.337, R² = 0.0626, p = 0.0170;
  paper reports F = 2.337, R² = 0.063, p = 0.016). Leaving out one extreme record
  shifts PERMANOVA to p = 0.0949 (versus at most p = 0.0412 when leaving out any other
  Long COVID record), and capping BMI does not remove this sensitivity. Excluding the
  222 genes sitting at the per-sample background floor in >= 50% of samples restores
  multivariate significance both overall (F = 2.666, p = 0.0013) and without that
  record (F = 2.124, p = 0.0107).
- **Differentially expressed genes (DEGs):** The paper's own unadjusted `limma`
  result — 63 genes at FDR < 0.10 (35 at FDR < 0.05) — reproduces exactly from
  `DifferentialExpression_Cohen.csv`. In a covariate-adjusted model (`M1b`: Age + Sex
  + `BMI_winsor<=50`, HC3 normal reference), 34 of 750 genes pass BH q < 0.05 (44 at
  q < 0.10), including `ATF2`, `RPS6`, `S100A8`, `ANXA1`, and `ITGA2B`. Sensitivity
  checks show this list depends heavily on model specification and single records:
  4 genes pass with a t reference (df = 32), 49 with ordinary least squares, 8 (6 OLS;
  1 `limma` < 0.05 and 8 < 0.10) without the one extreme record, and 4–60 (median
  14.5; 4 of 34 stable across all 37 leave-one-out fits) when dropping one Long COVID
  record at a time. Freedman–Lane permutations (B = 1,000) estimate an empirical FDR
  near 9.4% at our cutoff (mean 3.19 false positives), while >= 34 hits occur in only
  1.3% of permutations.
- **External replication and cell-proportion context:** As the authors reported,
  external transcriptomic cohorts (`GSE224615`, `GSE275334`) did not reach FDR
  significance (54% and 46% directional agreement; correlations r = 0.05 and -0.12).
  Modest blood cell-proportion shifts (`Platelet` score from 3 of 7 panel markers:
  g = -0.89, 95% CI -1.69 to -0.08, p = 0.0855; `Monocyte` score from 6 of 7 markers:
  g = -0.70, 95% CI -1.50 to +0.09, p = 0.1161) cannot be separated without CBC or
  flow-cytometry counts.
- **Implausible BMI entry:** One record in `Joined_BMI.csv` holds an implausible
  body-mass index value. Because Table 1 uses medians and a rank test, excluding that
  record shifts the Long COVID median from 31.1 to 29.0 (controls 29.4; Mann–Whitney
  p = 0.495 -> 0.873), and the paper's `limma` gene analysis does not use BMI.
- **Viral probes (5 probes):** All 5 viral probes (`SARS-CoV-2 N/M/S`, `EBV LMP2`,
  `CMV UL83`) sit at the per-sample background floor in 95%–100% of samples; any group
  test merely compares per-sample normalization scaling factors, and the paper does
  not report viral-probe results (0 of 5 appear in `DifferentialExpression_Cohen.csv`).

## 2. Six-Mode LC-MS Metabolomics (N = 12 Paired: 6 LC vs 6 Controls)

- **Unfiltered feature space:** Across all 6 raw mode matrices (37,642 total features;
  36,278 non-constant at `T1`; 31,966 detected in >= 3 of 12 samples at `T1`; 32,783
  detected in >= 4 of 24 samples across `T0`/`T1`), 856 features pass unadjusted `T1`
  Student p < 0.05 (749 Welch). Across all 462 exact label splits of 6 versus 6, the
  permutation median is 1,332 (mean 1,433, or 3.8%; middle 95% range 613–2,682),
  placing 856 at the 12th percentile. The authors' six deposited within-mode hit lists
  carry within-mode FDR minima from 0.088 to 0.9999 (none below 0.05). Global BH-FDR
  across all features gives 0 of 37,642 hits (`T1` Student min q = 1.0000 total /
  0.9569 detected >= 3/12; `T1` Welch 0.9999; paired `T1 - T0` `DiD` 0.9467 detected
  >= 4/24).
- **Multivariate PERMANOVA:** On the unfiltered 31,966 features detected in >= 3 of 12
  samples at `T1`, exact 462-split PERMANOVA is null (F = 0.790, R² = 0.0732, exact
  p = 0.9437). Using the native log2 scale of `Metabolomics_CORSIP.csv` (without
  double-logging), standardized `T1` PERMANOVA on the 24 selected metabolites jumps to
  F = 7.34, R² = 0.423, exact p = 0.0022. Mathematically, with 6 versus 6 samples, any
  set of features that individually pass p < 0.05 forces standardized R² >= 0.332
  (F >= 4.96). Furthermore, the paper's published R² = 0.181 comes from running
  PERMANOVA on both visits combined (24 rows, two per person treated as independent;
  exact reproduction R² = 0.1811), not the post-infection visit alone.
- **Full-pipeline shuffled-label calibration:** Repeating the full screening and
  retesting pipeline with shuffled labels across the 4 non-lipid modes produces
  both-visit PERMANOVA p <= 0.001 in 41% of shuffles, `limma` >= 22 of 24 at
  FDR < 0.05 in 22%, any change-over-time hit at FDR < 0.05 in 29%, minimum `DiD`
  p <= 0.00097 in 14%, and a calibrated combined score at least this strong about 1
  time in 8 (p = 0.120; p = 0.073 when restricted to features detected in >= 10 of 12
  samples). Change over time (`T1 - T0`) is partly, not fully, circular: under
  permuted labels, 19.8% of `T1`-screened features show change p < 0.05 versus 3.9%
  overall (5.0-fold enrichment).
- **File-deposition note:** Deposited `Metabolites_ttest_T1.csv` in the GitHub
  repository is byte-identical to `Metabolites_ttest_T0.csv` (a file-saving typo that
  does not appear to affect the paper's text).

## 3. Curated Metabolite Trajectories (N = 12 Paired, Native log2 Scale, Top 6 by `DiD` p)

On the native log2 scale, `OXOGLUTARATE` has exact permutation p = 0.0022 alone,
0.013 across the 24 curated metabolites, and ~0.14 after accounting for the full
screening pipeline.

| Metabolite | `T0` Hedges' g [95% CI] (p) | `T1` Hedges' g [95% CI] (p) | `DiD (T1 - T0)` Hedges' g [95% CI] (p_stud / p_welch) | q (M = 24) | Global q (total / det >= 4) |
|---|---|---|---|---:|---:|
| `OXOGLUTARATE` | -0.35 [-1.49, +0.79] (0.531) | +1.28 [+0.04, +2.53] (0.044) | +2.45 [+0.96, +3.95] (0.00097 / 0.0021) | 0.0234 | 1.0000 / 0.9467 |
| `OXOADIPATE` | -0.02 [-1.15, +1.11] (0.968) | +1.61 [+0.31, +2.92] (0.029) | +1.54 [+0.25, +2.83] (0.01624 / 0.0184) | 0.1949 | 1.0000 / 0.9467 |
| `THREONINE` | -0.38 [-1.52, +0.76] (0.500) | +1.54 [+0.25, +2.83] (0.017) | +1.32 [+0.07, +2.57] (0.03302 / 0.0466) | 0.2641 | 1.0000 / 0.9467 |
| `1,2-Dilinoleoylglycerol` | +0.00 [-1.13, +1.13] (0.997) | +2.49 [+0.98, +4.00] (0.001) | +1.16 [-0.06, +2.38] (0.05482 / 0.0550) | 0.2809 | 1.0000 / 0.9467 |
| `ASPARAGINE` | -0.36 [-1.50, +0.78] (0.519) | +1.34 [+0.09, +2.59] (0.044) | +1.14 [-0.08, +2.36] (0.05852 / 0.0587) | 0.2809 | 1.0000 / 0.9467 |
| `LAUROYLCARNITINE` | -0.45 [-1.59, +0.70] (0.425) | -1.52 [-2.80, -0.23] (0.018) | -1.06 [-2.27, +0.15] (0.07500 / 0.1007) | 0.3000 | 1.0000 / 0.9467 |
