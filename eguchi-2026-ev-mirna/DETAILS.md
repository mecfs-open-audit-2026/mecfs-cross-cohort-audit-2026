# Detailed Verification Notes — Eguchi et al. (2026, `PMC13425937`)

Technical supplement to [README.md](README.md). All results below reproduce live in
~7.2 s cold via [`reproduce.py`](reproduce.py) from Springer ESM workbooks
[`MOESM5`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM5_ESM.xlsx),
[`MOESM6`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM6_ESM.xlsx)
(550 miRNAs x 20 subjects: 6 ME/CFS, 6 ICF, 8 Depression),
[`MOESM7`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM7_ESM.xlsx)
(114-miRNA classifier panel),
[`MOESM8`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM8_ESM.xlsx),
NCBI PMC JATS XML (`PMC13425937`), and GEO
[`GSE141770`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141770) (15 ME/CFS
EV vs 15 HC EV on NanoString `GPL26945`, 798 human miRNA probes).

## 1. Dominant Abundance Axis (`PC1 = 74.71%`, `PC2 = 5.2%`) and Plasma Ranks

All 115 rising detectable miRNAs load on the same dominant abundance axis (62 of 550
individually achieve AUC = 1.0000), including both abundant blood-cell miRNAs and the
hemolysis-insensitive comparator `hsa-miR-23a-3p`.

| Marker / axis (`MOESM6`, N = 20) | Role (`MOESM5` rank) | r with `PC1` (p) | Single-marker ROC-AUC |
|---|---|---:|---:|
| `PC1` (74.71% of all 550-miRNA variance) | Global EV-miRNA abundance axis | +1.0000 | 1.0000 |
| `hsa-miR-223-3p` | Abundant plasma / myeloid (#7 ME vs Dep) | +0.9699 (1.71e-12) | 1.0000 |
| `hsa-miR-16-5p` | Abundant plasma / RBC (#1 ME vs ICF) | +0.9693 (2.06e-12) | 1.0000 |
| `hsa-miR-23a-3p` | Hemolysis-insensitive comparator | +0.9461 (2.99e-10) | 1.0000 |
| `hsa-miR-126-3p` | Abundant plasma / endothelial (#3 ME vs ICF) | +0.9423 (5.48e-10) | 1.0000 |
| `hsa-miR-451a` | Erythrocyte reference (#9 ME vs ICF) | +0.8886 (1.66e-07) | 0.9524 |
| `Sum_550` | Total signal across all 550 miRNAs | +0.9326 (2.13e-09) | 0.9048 |

- **Blondal hemolysis index (`miR-451a - miR-23a-3p`):** `miR-451a` shifts by
  +4.99 log2 (31.7x) and hemolysis-insensitive `miR-23a-3p` shifts by +4.49 log2
  (22.5x), leaving their difference flat between groups (+1.51 vs +1.01, MWU
  p = 0.9680, AUC = 0.4881).
- **Low-RNA comparison samples under 75th-percentile scaling:** Across all 550 probes,
  the 115 rising detectable miRNAs shift by median +2.95 log2 (7.7x) while the
  remaining 435 stay near background (-0.34 log2). All 6 of 6 ME/CFS samples carry
  ordinary plasma EV-miRNA ranks (`Sum_550` = 206.8–367.8), whereas 8 of 14 ICF +
  Depression comparison samples sit at the exact detection floor (< -5.0) on
  `miR-16-5p`, `miR-126-3p`, and `miR-21-5p`.

| Abundant plasma EV miRNA | `MOESM6` ME/CFS median rank (n = 6, of 550) | `MOESM6` comparison median rank (n = 14, of 550) | `GSE141770` median rank (15 ME / 15 HC, of 798) |
|---|---:|---:|---:|
| `hsa-miR-451a` | 27.0 | 436.0 (top 100 in 1/14) | #1.0 / #1.0 |
| `hsa-miR-223-3p` | 33.5 | 428.5 (top 100 in 0/14) | #4.0 / #5.0 |
| `hsa-miR-16-5p` | 136.0 | 509.0 (top 100 in 0/14) | #18.0 / #20.0 |
| `hsa-miR-21-5p` | 130.5 | 509.0 (top 100 in 0/14) | #109.0 / #302.0 |

## 2. Within-Controls Check and Abundance-Proxy Adjustment

- **Inside non-ME/CFS controls alone (n = 14 ICF + Dep, zero ME/CFS patients):** Each
  miRNA's within-control Pearson r with `hsa-miR-451a` predicts its claimed ME/CFS raw
  effect across all 550 miRNAs at r = +0.6203 (p = 8.51e-60).
- **Panel-wide BH-FDR (q < 0.05) reduction:**
  - Unadjusted raw (ME vs ICF + Dep): 485 of 550, Top-114: 108 of 114 (median
    `|beta|` = 2.55).
  - Adjusted for Blondal index (`451a - 23a`): 481 of 550 (-0.8%), Top-114: 106 of 114
    (-1.9%), confirming hemolysis does not explain the axis.
  - Adjusted for `miR-451a + miR-223-3p`: 34 of 550 (-93.0%), Top-114: 9 of 114
    (-91.7%), median `|beta|` = 0.61 (4.2x drop).
- **Headline biomarkers (0 of 7 tested non-covariate, 0 of 9 total pass BH q < 0.05):**

| Headline miRNA | Raw beta (BH q) | Adj `miR-451a + miR-223-3p` beta (BH q) | Within-control r w/ `miR-451a` |
|---|---:|---:|---:|
| `hsa-miR-16-5p` | +5.65 (0.00030) | -0.05 (q = 0.9498) | +0.923 |
| `hsa-miR-126-3p` | +5.03 (0.00075) | -0.68 (q = 0.4028, sign flip) | +0.937 |
| `hsa-miR-21-5p` | +5.89 (0.00006) | +0.97 (q = 0.2023) | +0.908 |
| `hsa-miR-20a-5p` | +5.31 (0.00007) | +0.96 (q = 0.3298) | +0.849 |
| `hsa-let-7f-5p` | +5.63 (0.00003) | +1.81 (q = 0.1533) | +0.750 |
| `hsa-miR-26b-5p` | +5.48 (0.00003) | +1.89 (q = 0.1695) | +0.691 |
| `hsa-miR-6073` | +4.89 (0.000004) | +2.69 (q = 0.0504) | +0.404 |
| `hsa-miR-451a` / `hsa-miR-223-3p` | +4.99 / +5.09 | (abundance-proxy covariates) | +1.000 / +0.814 |

## 3. Demographic Imbalances and Pre-Split Selection Leakage

- **Sex imbalance (`PMC13425937` Table 1):** ME/CFS 0M / 6F (100% F) vs ICF 4M / 2F
  (33% F, Fisher p = 0.0606), HC 3M / 1F (25% F, p = 0.0333), all non-ME 9M / 9F
  (p = 0.0519).
- **Age and duration imbalance:** HC cohort (n = 4) is +15.67 years older (56.00 +/-
  3.46 vs 40.33 +/- 6.12, Welch p = 0.0009), and Depression illness duration is 28.4x
  shorter (0.50 vs 14.20 years).
- **Pre-split top-114 leakage simulation (30x pure Gaussian white noise, N = 20,
  P = 2,565):** Selecting the top 114 features on all 20 samples before LOOCV gives
  L2-LR AUC = 1.0000 +/- 0.0000 (30 of 30 runs >= 0.95) versus properly nested
  0.4052 +/- 0.1758 (L1-LR `C=1.0`: 0.5294 +/- 0.2914 vs nested 0.4087 +/- 0.3057).

## 4. Independent Replication in `GSE141770` (15 ME/CFS EV vs 15 HC EV)

Across all 9 tested Eguchi markers present on NanoString `GPL26945` (8 exact
single-miRNA probes plus compound probe `hsa-miR-20a-5p+hsa-miR-20b-5p`; `hsa-miR-6073`
is absent from `GPL26945`), 0 of 9 reach nominal p < 0.05, and the 50 most abundant
control EV miRNAs shift by -0.11 log2 (MWU p = 0.6187, Welch p = 0.5588):

- `hsa-miR-451a`: 0.99x (ranksums p = 0.9504, MWU p = 0.9669; median rank #1.0 in both
  groups)
- `hsa-miR-16-5p`: 0.91x (p = 0.6936)
- `hsa-miR-26b-5p`: 1.18x (p = 0.7875)
- `hsa-let-7c-5p`: 1.00x (p = 0.6936)
- `hsa-miR-20a-5p` (`+20b-5p`): 1.11x (p = 0.6334)
- `hsa-let-7f-5p`: 1.51x (p = 0.2372)
- `hsa-miR-21-5p`: 1.58x (p = 0.1585)
- `hsa-miR-126-3p`: 2.33x (p = 0.1409)
- `hsa-miR-223-3p`: 2.48x (p = 0.0852)
