# Detailed Verification Notes — Hall et al. (2026, `PMC13826043`)

Technical supplement to [README.md](README.md). All figures below reproduce live in
~6 s via [`reproduce.py`](reproduce.py) from open-access supplementary workbook
`mmc1.xlsx` (~9 MB, `Table 1`, `S1 Demographics`, `S2 padj`, `S3 pvalue`, `S4
NormalizedExpression` [60,286 x 18], and `S5 Metabolites` [481 x 10]) on the NCBI PMC
Open Access S3 mirror (`PMC13826043.1/mmc1.xlsx`). Zero raw donor or tissue-bank
accession IDs are printed.

## 1. `S5 Metabolites` Formula, Normalization, and BH-FDR Audit

- **Native Excel formulas:** Column `I` (`TT`) uses `=TTEST(M...:R..., U...:X..., 1,
  2)` (one-tailed equal-variance Student t-test). Unlabeled Column `J` uses
  `=TTEST(M...:P..., V...:X..., 1, 2)` (a second one-tailed test omitting two controls
  and one fibromyalgia donor).
- **Per-sample intensity spread:** Probabilistic quotient normalization (`PQN`) across
  the 10 metabolomics donors (4 F fibromyalgia vs 6 controls [4 F, 2 M]) reveals a
  3.92-fold intensity spread (0.505 to 1.978).
- **BH-FDR across 335 testable metabolites (>= 2 non-ND per group):**
  - Paper's one-tailed `TT`: 0 of 335 pass q < 0.10 (min q = 0.1004).
  - Two-tailed Welch on deposited matrix: 18 of 335 pass p < 0.05 (vs 16.8 expected by
    chance), 0 of 335 pass q < 0.10 (min q = 0.5412).
  - Per-sample `PQN` log2 two-tailed Welch: 40 of 335 pass p < 0.05, 0 of 335 pass
    q < 0.10 (min q = 0.2825).
  - Female-only 4F vs 4F `PQN`: 15 of 333 pass p < 0.05 (vs 16.7 expected), 0 of 333
    pass q < 0.10 (min q = 0.2895).
- **Headline metabolites under `PQN` two-tailed Welch:**
  - Medium-chain fatty acids (`MCFAs`): `octanoic` p = 0.518, `decanoic` p = 0.204,
    `undecanoic` p = 0.149, `tridecanoic` p = 0.134, `lauric` p = 0.062 (overall
    q = 0.407–0.841).
  - `Imidazole-4-acetic acid` (`IAA`): authors' own one-tailed `TT` p = 0.111; `PQN`
    two-tailed p = 0.205, q = 0.586.
  - `Phenaceturic acid`: drops to p = 0.0714 upon excluding one fibromyalgia donor
    with recorded prior gastric bypass.

## 2. Donor Imbalances, Exclusion Discrepancy, and Unlisted Sample

- **Cohort overview (`Table 1` and `S1 Demographics`):** 20 total donors (6 FM [5F/1M]
  vs 14 CTRL [8F/6M]); 0 per-donor PMI or RIN columns in `S1`.
- **Bulk RNA-seq subset (5 F FM vs 7 F CTRL, unadjusted `DESeq2`):**
  - BMI: 39.5 vs 29.2 (+10.3 kg/m²).
  - Storage buffer (`RNAlater`): 0 of 5 vs 3 of 7.
  - Collection year median: 2021 vs 2017 (MWU p = 0.0262).
- **RT-PCR subset (6 FM vs 12 CTRL):**
  - BMI: 38.2 vs 27.1 (p = 0.032).
  - Storage buffer (`RNAlater`): 0 of 6 vs 5 of 12.
  - Collection year median: 2022 vs 2018 (p = 0.0036).
- **Exclusion criterion and sample provenance:** One included male fibromyalgia donor
  (retained in RT-PCR, histology, and `S4`) is recorded in `S1` with an autoimmune
  gastrointestinal condition (Crohn's disease, colectomy) treated with biologic
  immunosuppression and systemic corticosteroid therapy, despite the manuscript's
  stated exclusion of autoimmune diseases. In addition, `S4 NormalizedExpression`
  contains 18 sample columns, including 1 unlisted male sample (`XIST` = 0.0,
  `RPS4Y1` = 1,420.8) absent from `Table 1` and `S1`.

## 3. `SIGLEC10` Covariate Ladder, `S2` `ManAdjP`, and Ion Channels

- **Unadjusted and single-variable models (12 female DRGs in `S4`):**
  - Unadjusted OLS: beta = -2.035, p = 0.0013.
  - Adjusted for BMI: p = 0.0037.
  - Adjusted for storage: p = 0.0017.
  - Restricted to snap-frozen samples only (5 vs 4): p = 0.0044.
- **Correlations with technical and tissue-composition variables:**
  - `Adipocyte_Fat` transcript module: r = -0.799 (p = 0.0018).
  - Collection year: r = -0.750 (p = 0.0050).
  - `Macrophage_Myeloid` transcript module: r = +0.701 (p = 0.0111).
- **Joint covariate models (attenuation of 35%–55% to non-significance):**
  - `+BMI + Storage + Year`: beta = -1.312, p = 0.0803.
  - `+Year + Macrophage`: beta = -0.991, p = 0.1360.
  - `+Year + Adipocyte + Macrophage`: beta = -0.920, p = 0.0872 (R² = 0.898).
- **`S2 padj` and sensory-neuron ion channels:** In `S2 padj`, the workbook's own
  `ManAdjP` column places 4 of 7 protein-coding DEGs (`GALNT6`, `TSKU`, `WNK4`,
  `ST8SIA2`) above 0.05. Across 9 canonical sensory-neuron ion channels (`ASIC1`,
  `ASIC2`, `ASIC3`, `TRPM3`, `TRPV1`, `SCN9A`, `SCN10A`, `SCN11A`, `GRIN3B`), 0 of 9
  reach p < 0.05 (OLS p = 0.094–0.972).
