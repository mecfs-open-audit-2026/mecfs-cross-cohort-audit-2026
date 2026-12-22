# Yale COVID Mind Study (`GSE297499`) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) from
`GSE297499_series_matrix.txt.gz`,
`GSE297499_final_processed_tpm_values_csf.txt.gz`,
`GSE297499_final_processed_tpm_values_pbmc.txt.gz`, `MSigDB_Hallmark_2020`
(Enrichr), and `Top100DEG.xlsx` (`PMC12811860/supplementaryFiles`; `--supp-zip`
supported). Zero raw donor numbers, accession IDs, or single-library outlier
maxima are embedded or printed. Research use only; not medical advice.

## 1. Cohort Structure and Deposited Claims

- **Cohort:** 46 female bulk RNA-seq libraries (`Y-chr = 0.00` in 46 of 46
  libraries): 20 CSF (13 NP-Long COVID cases vs 7 asymptomatic post-COVID
  controls) and 26 PBMC (17 cases vs 9 controls). Fourteen donors are paired by
  GEO title (8 cases, 6 controls), with two CSF columns requiring approximate
  name matching.
- **Published claims vs deposited inputs:** The paper reports 1,927
  differentially expressed genes across both compartments (1,884 in another
  sentence — an internal count mismatch) from `DESeq2` on raw counts, which
  cannot be recomputed from the deposited TPM matrices; 85 extreme CSF DEGs
  (`|log2FC| > 20`, led by `FBXO2` +22.99 and `CRYM` -26.02); and Hallmark
  pathway shifts (`OXPHOS`, `ROS`, `P53`, plus `mTORC1` enriched in controls in
  both CSF and PBMC).

## 2. Lead Check: 85 Extreme CSF DEGs (`|log2FC| > 20`)

In `Top100DEG.xlsx`, 85 CSF genes have published `|log2FC| > 20`. Evaluated in
the deposited CSF TPM table:
- 71 of 85 are completely zero in one group.
- Median detection across the 20 CSF libraries is 4.0 of 20 (range 2–6).
- Only 11 of 85 pass a standard expression filter.
- Only 3 of 85 reach Fisher presence/absence p < 0.05 (5 of 85 on Mann-Whitney
  p < 0.05).
- `FBXO2` (6 of 13 cases vs 0 of 7 controls) and `CRYM` (0 of 13 vs 2 of 7)
  both have median 0.00 TPM in both groups.

## 3. CSF Differential Expression, Label Shuffles, and Random-Noise Control

Across 12,989 expressed CSF genes (`log2[TPM + 0.5]`):
- **Unadjusted OLS:** 145 genes pass BH-FDR q < 0.05 (207 on Welch; 197 at p <
  0.001). Across 2,000 shuffled-label permutations, mean BH-FDR hits = 0.4
  (95th percentile = 2, P(>= 145) = 0.0005).
- **Quality adjustment (`QCadj`: `log2_HB + MT% + nDet`):** 0 genes pass at 5%
  (min q = 0.0617), 236 pass at 10%, 151 reach p < 0.001 (vs Freedman-Lane
  shuffled median 9, P = 0.0020), and 93.4% of unadjusted effect size is
  retained (145 of 145 same sign). Hemoglobin alone (`+log2_hb`) yields 0 at 5%,
  55 at 10%, and 96.0% effect size retained.
- **Ribosomal-protein transcript share (`ribo_pct`, `RP[SL][0-9]`):** Median
  20.1% in Case CSF vs 12.2% in Controls (Hedges' g = +1.85, MWU p = 0.0012,
  Pearson r = +0.70 with case status). Pan-leukocyte `PTPRC` is 847 vs 2,053
  TPM (g = -2.29, p = 0.0012).
- **Pure random-noise covariate control (500 draws, r = +0.70 with case):**
  Produces 0 genes at q < 0.05 in 72% of draws, confirming that a zero hit
  count alone is not evidence against the paper. However, random noise keeps a
  median 101% of unadjusted effect sizes (5th–95th percentile: 82%–120%, 0.0%
  <= 61.6%).
- **Actual `+ribo_pct` and `QC + ribo_pct`:** `+ribo_pct` alone shrinks the 145
  hits to 61.6% median effect retention; `QC + ribo_pct` shrinks them to 47.2%
  (143 of 145 same sign; 8 genes at p < 0.001 vs shuffled median 8, P = 0.5010).
- **Circularity check:** 32 of 145 unadjusted hits are `RP[SL]` genes.
  Excluding all `RP[SL]` genes leaves 61 unadjusted hits, which retain 67.1%
  median effect size under `+ribo_pct`.
- **Within-group cell correlation:** Inside diagnosis groups, `ribo_pct`
  correlates with a dendritic-cell marker score (r = -0.84; myeloid r = -0.47;
  T-cell r = -0.06). Adjusting for T-cell and myeloid scores does not explain
  the case-control `ribo_pct` gap (+7.3 percentage points before vs +7.5 after).
  Methods report `RIN >= 7` and 500 pg input thresholds, without per-library
  values in GEO.

## 4. Full MSigDB Hallmark 2020 Pathways, Blood-Tap Covariates, PBMC, and Power

- **MSigDB Hallmark 2020 in CSF (uncorrected OLS under `QCadj` / `QC + ribo`):**
  - Reactive Oxygen Species (47 genes): b = +0.21, p = 0.033 / p = 0.216.
  - p53 Pathway (150 genes): b = +0.13, p = 0.044 / p = 0.139.
  - mTORC1 Signaling (179 genes): b = -0.14 (lower in cases, matching the paper's
    control-enrichment direction in both CSF and PBMC), p = 0.038 / p = 0.697.
  - Oxidative Phosphorylation (182 genes): p = 0.678 / p = 0.594.
  - All four correlate with `MT%` (rho = -0.47 to -0.89).
- **Blood-tap `HBB` and `'R'` suffix in CSF:** 5 of 13 Case CSF libraries vs 0
  of 7 Controls exceed 1,000 TPM `HBB` (4 of 13 vs 0 of 7 exceed 10,000 TPM;
  Fisher p = 0.114, MWU p = 0.067). An unexplained `'R'` suffix appears on 4 of
  13 Case vs 0 of 7 Control libraries (Fisher p = 0.249; excluding those 4
  retains 91.2% of unadjusted effect sizes).
- **PBMC (15,356 genes, 17 vs 9):** 628 unadjusted Welch hits (496 OLS,
  tracking PC1 library complexity rho = +0.975) drop to 0 of 15,356 under
  `QCadj` (min q = 0.2652, 44.2% effect retention).
- **Paired `delta(CSF - PBMC)` (16,596 genes, 14 title-paired donors):** 0
  hits unadjusted (min q = 0.1429) and 0 under `QC + CCadj` (min q = 0.4295).
  Swapping the two approximately matched CSF columns shifts unadjusted paired
  hits from 0 to 2 (min q = 0.0123).
- **80% statistical power (median residual SD = 1.58 log2):** In N = 20 CSF at
  p < 0.001, 80% power requires 2.29 SD (3.60 log2, ~12-fold) unadjusted and
  3.21 SD (5.06 log2, ~33-fold) with `ribo_pct` included. For the 14-donor
  paired contrast (8 vs 6) at p < 1e-4, 80% power requires 3.70 SD (5.6 log2).
