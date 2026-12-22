# Vahdani, Raj, Moreau et al. (`GSE352406`) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) (~4 s default, ~35 s with
`--include-raw-fe`) from `GSE352406_series_matrix.txt.gz` (118 KB), Zenodo
23896435 CSVs (< 120 KB), and all 20 raw Agilent Feature Extraction files on
NCBI GEO (`GPL25134`, 2,549 unfiltered human miRNAs; N = 20 female plasma
samples: 5 ME, 5 ME+POTS, 5 POTS, 5 HC). Zero raw participant, accession, or
sample-title suffixes are printed. Research use only; not medical advice.

## 1. Discovery Screen Multiple-Testing Summary

- **4-group ANOVA across 2,549 unfiltered miRNAs (N = 20):** 0 of 2,549 pass
  BH-FDR q < 0.05 (min q = 0.1330). The four validated headline miRNAs have
  4-group ANOVA q = 0.250–0.505 (ranks #23, #37, #57, #111).
- **3-group `EM-/TEM-` ANOVA (N = 15, excluding POTS):** 0 of 2,549 pass BH-FDR
  q < 0.05 (min q = 0.5088). `hsa-miR-181a-5p` sits at rank #1,053 of 2,549
  (p = 0.364, q = 0.875).
- **Housekeeping adjustment:** Adjusting `hsa-miR-181a-5p` for canonical plasma
  marker `hsa-miR-23a-3p` renders every pairwise contrast non-significant
  (p = 0.173–0.398).

## 2. Quantile-Normalization Abundance Inversion and Raw Feature Extraction

- **Abundance-vs-fold-change correlation:** Overall Pearson r = -0.6839
  (Spearman rho = -0.5396). Confirmed on disjoint arrays as
  `r(HC mean, POTS - ME) = -0.6533` versus `r(HC mean, ME+POTS - ME) = -0.0320`
  (no independence p-value is claimed because the 2,549 probes are correlated).
- **Direction across abundance tiers in POTS:** 48 of 50 top abundant `EM-/TEM-`
  plasma miRNAs drop in POTS (median -1.464 log2FC), whereas 424 of 500 bottom
  low-signal probes rise (median +0.428 log2FC).
- **Canonical plasma miRNAs in POTS vs `EM-/TEM-`:** `miR-23a-3p` median 1.02
  vs 89–148; `miR-16-5p` median 0.40 vs 187–400; canonical markers
  (`miR-23a-3p`, `miR-16-5p`, `miR-223-3p`, `miR-451a`) drop 10- to 147-fold.
- **Raw pre-quantile Agilent well-above-background probe shares (`--include-raw-fe`):**
  - HC: median 3.92% (range 0.47%–7.98%; mean 3.86%).
  - ME+POTS: median 1.20% (range 0.50%–3.50%).
  - ME: median 0.65% (range 0.50%–5.49%).
  - POTS: median 0.44% (range 0.09%–0.59%; mean 0.40%).
- **Raw background-subtracted signal (`gProcessedSignal` / `gIsWellAboveBG`) of
  nominated biomarkers:**
  - `hsa-miR-452-3p` (abundance rank #2,476 of 2,549): negative mean raw
    background-subtracted signal in all four groups (HC -1.239, ME+POTS -0.288,
    ME -0.275, POTS -0.024) and 0% probes well above background in 19 of 20
    arrays.
  - `hsa-miR-5010-3p`: 0.0% well above background across all 20 of 20 arrays.
  - `hsa-miR-181a-5p`: 0.0% well above background in all 5 POTS and all 5 ME
    arrays.

## 3. Discovery (`GSE352406`) vs Validation (`Zenodo 23896435`) Sign Reversals

Comparing all 6 pairwise group contrasts across the 4 biomarkers (24 total
contrasts) between `GSE352406` and `Zenodo 23896435` qPCR validation:
- Overall: 11 of 24 (45.8%) reverse direction.
- Across the three `EM-/TEM-` contrasts (HC, ME, ME+POTS): 8 of 12 (66.7%)
  reverse direction, including 3 of 4 markers (`miR-452-3p`, `miR-5010-3p`,
  `miR-3940-3p`) in `ME+POTS vs ME`.
- `hsa-miR-3940-3p`: 6 of 6 (100%) pairwise contrasts reverse direction (for
  example, -1.72 log2FC down in discovery `POTS vs HC` versus 11.4-fold up in
  qPCR validation).
