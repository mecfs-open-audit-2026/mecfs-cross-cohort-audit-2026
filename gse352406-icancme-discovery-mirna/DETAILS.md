# Vahdani, Raj, Moreau et al. (`GSE352406`) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) (~4 s default, ~95 s with
`--include-raw-fe`) from `GSE352406_series_matrix.txt.gz` (118 KB), Zenodo
23896435 CSVs (< 120 KB), and all 20 raw Agilent Feature Extraction files on
NCBI GEO (`GPL25134`, 2,549 unfiltered human miRNAs; N = 20 female plasma
samples: 5 ME, 5 ME+POTS, 5 POTS, 5 HC). Zero raw participant, accession, or
sample-title suffixes are printed. Research use only; not medical advice.

## 1. Discovery Screen Multiple-Testing and Power Summary

- **4-group ANOVA across 2,549 unfiltered miRNAs (N = 20):** 0 of 2,549 pass
  BH-FDR q < 0.05 (min q = 0.1330). The four nominated miRNAs have 4-group ANOVA
  q = 0.250–0.505 (ranks #23, #37, #57, #111).
- **3-group `EM-/TEM-` ANOVA (N = 15, excluding POTS):** 0 of 2,549 pass BH-FDR
  q < 0.05 (min q = 0.5088). `hsa-miR-181a-5p` sits at rank #1,053 of 2,549
  (p = 0.364, q = 0.875).
- **Pairwise two-tailed Student t-tests across 2,549 miRNAs:**
  - `POTS vs ME+POTS`: **8 of 2,549** pass BH-FDR q < 0.05 (min q = 0.0033); all 8
    are lower in POTS, consistent with the weak signal on those arrays.
  - Other 5 pairwise contrasts: 0 of 2,549 pass BH-FDR q < 0.05 (min q =
    0.124–0.924).
  - `hsa-miR-452-3p` normalized pairwise p-values: `POTS vs HC` p = 0.00017 (rank
    #1 smallest p of all 2,549 miRNAs), `ME+POTS vs HC` p = 0.0035, `ME vs HC`
    p = 0.0253. The GEO deposit notes candidates were chosen "based on fold change,
    statistical significance, and predicted regulation of genes involved in
    catecholamine metabolism and calcium handling."
- **Statistical power:** With 5 arrays per group, 80% power at the first BH step
  (alpha = 0.05 / 2,549, df = 8) requires a standardized difference of 6.75 SD
  (~6.8 SD).
- **Housekeeping adjustment:** Adjusting `hsa-miR-181a-5p` for canonical plasma
  marker `hsa-miR-23a-3p` renders every pairwise contrast non-significant
  (p = 0.173–0.398).

## 2. Signal Ratios, Quantile-Normalization Inversion, and Raw Feature Extraction

- **Normalized group-median signal ratios (non-POTS groups divided by POTS):**
  - `hsa-miR-23a-3p`: 88x to 145x (HC 114.6, ME 89.4, ME+POTS 147.5 vs POTS 1.02).
  - `hsa-miR-16-5p`: 470x to 1,005x (HC 315.0, ME 187.1, ME+POTS 400.0 vs POTS 0.40).
  - `hsa-miR-223-3p`: 25x to 43x (HC 400.0, ME 706.2, ME+POTS 706.2 vs POTS 16.2).
  - `hsa-miR-451a`: 11x to 19x (HC 706.2, ME 400.0, ME+POTS 706.2 vs POTS 36.8).
- **Abundance-vs-fold-change correlation:** Overall Pearson r = -0.6839
  (Spearman rho = -0.5396). Disjoint-array check: `r(HC mean, POTS - ME) = -0.6533`
  versus `r(HC mean, ME+POTS - ME) = -0.0320` (no independence p-value claimed
  because probes are correlated). Forty-eight of the top 50 abundant `EM-/TEM-`
  microRNAs drop in POTS (median -1.464 log2FC), whereas 424 of the bottom 500
  probes rise (+0.428 log2FC).
- **Raw Agilent Feature Extraction QC (`--include-raw-fe`):**
  - Abundant plasma microRNA dropout: **4 of 5 POTS arrays** and **1 of 5 control
    arrays** (0 of 5 ME, 0 of 5 ME+POTS) have 0% well-above-background probes for
    `miR-23a-3p` and `miR-16-5p` and near-zero raw signal across the four abundant
    microRNAs.
  - Scanner, protocol, and scan dates: all 20 arrays ran on 1 scanner with 1
    protocol across 6 scan dates; POTS arrays span 4 scan dates, all 4 shared with
    other groups, and the POTS signal drop persists after adjusting for scan date
    (log2 score beta = -7.02, p < 0.0001).
  - Built-in positive controls (`ControlType == 1`, 90th-percentile `gMeanSignal`):
    cohort median 2,445.8; exactly **2 arrays — both POTS** — fall below 10% of the
    cohort median (< 21 raw units), indicating a partial technical cause while the
    remaining low-signal arrays are unexplained.
  - Raw well-above-background probe shares (median [min–max]): HC 3.92%
    [0.47%–7.98%], ME+POTS 1.20% [0.50%–3.50%], ME 0.65% [0.50%–5.49%], POTS 0.44%
    [0.09%–0.59%].
  - Raw pre-quantile signal of nominated markers: `hsa-miR-452-3p` (abundance rank
    #2,476 of 2,549) has negative mean background-subtracted signal in all four
    groups (-1.239 HC, -0.288 ME+POTS, -0.275 ME, -0.024 POTS), 0% well-above-BG in
    19 of 20 arrays, and no group difference without normalization (clipped log2
    4-group ANOVA p = 0.2800; raw p = 0.0759); its normalized differences rest on
    ranks among background-level signals. `hsa-miR-5010-3p` is 0% above BG in 20 of
    20 arrays; `hsa-miR-181a-5p` is 0% above BG in all 5 POTS and all 5 ME arrays.

## 3. Discovery (`GSE352406`) vs Validation (`Zenodo 23896435`) Sign Concordance

Comparing all 6 pairwise contrasts across the 4 nominated microRNAs (24 total):
- Overall: 11 of 24 (45.8%) reverse direction.
- `EM-/TEM-` contrasts (HC, ME, ME+POTS): 8 of 12 (66.7%) reverse direction,
  including 3 of 4 markers (`miR-452-3p`, `miR-5010-3p`, `miR-3940-3p`) in
  `ME+POTS vs ME`.
- `hsa-miR-3940-3p`: 6 of 6 (100%) contrasts reverse direction.
- **Other three microRNAs in POTS contrasts:** `hsa-miR-181a-5p`, `hsa-miR-452-3p`,
  and `hsa-miR-5010-3p` agree in direction in **9 of 9** contrasts involving POTS.
