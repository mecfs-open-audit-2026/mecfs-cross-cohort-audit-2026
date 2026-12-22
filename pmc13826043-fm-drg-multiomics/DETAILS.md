# Detailed Verification Notes — Hall et al. (2026, `PMC13826043`)

Technical supplement to [README.md](README.md). All figures below reproduce live in
~10 s via [`reproduce.py`](reproduce.py) from open-access supplementary workbook
`mmc1.xlsx` (~9 MB, `Table 1`, `S1 Demographics`, `S2 padj`, `S3 pvalue`, `S4
NormalizedExpression` [60,286 x 18], and `S5 Metabolites` [481 x 10]) on the NCBI PMC
Open Access S3 mirror (`PMC13826043.1/mmc1.xlsx`). Raw sequencing data are listed by
the paper under dbGaP `phs004768`. Zero raw donor codes, individual clinical details,
or single-sample expression values are printed.

## 1. `S5 Metabolites` Formula, Scaling, `PQN`, and BH-FDR Audit

- **Native Excel formulas vs published Figure 5:** Column `I` (`TT`) holds
  `=TTEST(M...:R..., U...:X..., 1, 2)` (one-tailed equal-variance Student t-test) in
  472 rows; unlabeled Column `J` holds `=TTEST(M...:P..., V...:X..., 1, 2)` (a
  subset-dropped one-tailed formula) in 169 rows. The sheet footnote cites Welch's
  t-test, and the methods section does not name the test or direction. Published
  Figure 5 significance marks match two-tailed equal-variance tests for 13 of 14
  plotted metabolites; the one-tailed column appears only in `mmc1.xlsx`. The paper
  presents metabolite findings tentatively (outside the title and abstract, noting
  limited sample size).
- **Group scaling and per-donor intensity spread:** The paper states that patient
  intensities were multiplied by 5.36 to bring the median ratio to 1. Among the 335
  testable metabolites (`>= 2` positive values per group), the median ratio of group
  means remains 1.55x in patients. Restricting probabilistic quotient normalization
  (`PQN`) strictly to the 235 metabolites detected (`> 0`) in all 10 donors (4 F
  fibromyalgia vs 6 controls [4 F, 2 M]) yields a 3.95-fold donor spread
  (0.550 to 2.170).
- **BH-FDR across 335 testable metabolites (`>= 2` positive values per group):**
  - Sheet one-tailed `TT`: 87 nominal p < 0.05, 0 pass q < 0.05, 0 pass q < 0.10
    (min q = 0.1004).
  - Two-tailed Welch (raw deposited scale): 18 nominal p < 0.05 (vs 16.8 expected),
    0 pass q < 0.05 or q < 0.10 (min q = 0.5412).
  - Two-tailed equal-variance Student (raw deposited scale): 68 nominal p < 0.05,
    0 pass q < 0.05, 1 passes q < 0.10 (min q = 0.0662).
  - Two-tailed Welch (`log2` deposited scale): 62 nominal p < 0.05, 0 pass q < 0.05
    or q < 0.10 (min q = 0.1782).
  - Two-tailed equal-variance (`log2` deposited scale): 75 nominal p < 0.05, 0 pass
    q < 0.05 or q < 0.10 (min q = 0.1363).
  - Per-donor `PQN` (`log2` two-tailed Welch, 235 complete-detection reference):
    31 nominal p < 0.05, 0 pass q < 0.05 or q < 0.10 (min q = 0.3494).
  - Female-only 4F vs 4F `PQN` (`log2` two-tailed Welch): 14 of 333 nominal p < 0.05
    (vs 16.7 expected), 0 pass q < 0.05 or q < 0.10 (min q = 0.7777).
- **Plotted medium-chain fatty acids and bacterial-degradation metabolites under `PQN`
  two-tailed Welch (`log2`):**
  - `Octanoic acid`: FC = 0.94, p = 0.9362, q = 0.9710.
  - `Decanoic acid`: FC = 1.12, p = 0.3410, q = 0.7737.
  - `Undecanoic acid`: FC = 1.23, p = 0.2255, q = 0.6405.
  - `Tridecanoic acid`: FC = 1.35, p = 0.2230, q = 0.6405.
  - `Lauric acid`: FC = 1.53, p = 0.0763, q = 0.5197.
  - `Phenaceturic acid`: FC = 2.13, p = 0.0554, q = 0.5024.

## 2. Group-Level Covariate Balance and Power Limits

- **Cohort overview (`Table 1` and `S1 Demographics`):** 20 total donors (6 FM,
  14 CTRL); `S1` contains no per-donor PMI or RIN columns. Collection year is not a
  column in `S1`; the year summaries below are inferred from the two-digit prefix of
  the donor code.
- **Bulk RNA-seq subset (5 F FM vs 7 F CTRL, unadjusted `DESeq2`):**
  - BMI: 39.5 vs 29.2 (+10.3 kg/m², Welch p = 0.0833). The paper reports this gap and
    states it "did not use BMI as a covariate since obesity can contribute to FMS pain."
  - Storage buffer (`RNAlater`): 0 of 5 vs 3 of 7.
  - Year inferred from donor code: median 2021.0 vs 2017.0 (MWU p = 0.0262).
- **RT-PCR subset (6 FM vs 12 CTRL):**
  - BMI: 38.2 vs 27.1 (+11.1 kg/m², p = 0.0321); `RNAlater` 0 of 6 vs 5 of 12;
    inferred year median 2022.0 vs 2018.0 (MWU p = 0.0036).
- **Metabolomics subset (4 F FM vs 6 CTRL):**
  - BMI: 40.7 vs 31.6 (+9.2 kg/m², p = 0.1927); `RNAlater` 0 of 4 vs 0 of 6;
    inferred year median 2020.5 vs 2019.5 (MWU p = 0.5696).
- **Minimum detectable effects (80% power, two-sided Student t-test):**
  - 4 vs 6 metabolomics: 2.1 SD at nominal p < 0.05; 5.3 SD at first correction step
    (alpha = 0.05 / 335).
  - 5 vs 7 RNA-seq: 1.8 SD at nominal p < 0.05; 6.6 SD at first correction step
    (alpha = 0.05 / 21,600).

## 3. `SIGLEC10` `S2` Adjustment, Covariate Ladder, and Ion Channels

- **`S2 padj` vs `ManAdjP`:** `DESeq2` `padj` applies Benjamini-Hochberg after
  standard independent filtering (~21,600 genes); `ManAdjP` applies the same
  correction without independent filtering (~44,500 genes). `SIGLEC10` passes both
  (`padj = 0.0050`, `ManAdjP = 0.0103`). Four of 7 protein-coding DEGs (`GALNT6`,
  `ST8SIA2`, `TSKU`, `WNK4`) sit at `ManAdjP >= 0.05`. The paper also reports lower
  `SIGLEC10` expression by RT-PCR (p < 0.0005, largely in the same donors).
- **Correlations in the 12 female RNA-seq samples (`S4` `log2(x + 1)`):**
  - `Adipocyte_Fat` transcript module: r = -0.799 (p = 0.0018).
  - Year inferred from donor code: r = -0.750 overall (p = 0.0050); within-group
    partial correlation r = -0.434 (p = 0.158).
  - `Macrophage_Myeloid` transcript module: r = +0.701 (p = 0.0111).
- **Single-variable models (`SIGLEC10` survives every single adjustment tried):**
  - Unadjusted (5 FM vs 7 CTRL): beta = -2.035 [-3.06, -1.01], SE = 0.459, p = 0.0013.
  - `+ BMI`: beta = -2.240 [-3.55, -0.93], p = 0.0037.
  - `+ Storage (RNAlater)`: beta = -2.308 [-3.49, -1.13], p = 0.0017.
  - Snap-frozen only (5 vs 4): beta = -2.308 [-3.63, -0.99], p = 0.0044.
  - `+ Inferred Year`: beta = -1.417 [-2.80, -0.04], p = 0.0451.
  - `+ Adipocyte_Fat module`: beta = -1.343 [-2.25, -0.44], p = 0.0084.
  - `+ Macrophage_Myeloid module`: beta = -1.536 [-2.67, -0.40], p = 0.0138.
- **Joint models (2–3 covariates in 12 donors; intervals include zero):**
  - `+ BMI + Storage + Inferred Year`: beta = -1.312 [-2.83, +0.21], p = 0.0803 (R² = 0.834).
  - `+ Inferred Year + Macrophage`: beta = -0.991 [-2.37, +0.39], p = 0.1360 (R² = 0.804).
  - `+ Inferred Year + Adipocyte + Macrophage`: beta = -0.920 [-2.01, +0.17], p = 0.0872 (R² = 0.898).
- **Sensory-neuron ion channels (9 canonical genes, 12 female DRGs):** 0 of 9 reach
  p < 0.05 (OLS p = 0.094–0.972), with 95% confidence interval half-widths of 0.59 to
  1.39 log2 units (`ASIC1` -0.37 ± 0.69, `ASIC2` -0.05 ± 0.76, `ASIC3` -0.63 ± 0.75,
  `TRPM3` +0.01 ± 0.80, `TRPV1` -0.32 ± 0.59, `SCN9A` -0.12 ± 0.68, `SCN10A`
  -0.55 ± 1.20, `SCN11A` -0.59 ± 1.39, `GRIN3B` -0.07 ± 0.91); moderate differences
  cannot be excluded.
