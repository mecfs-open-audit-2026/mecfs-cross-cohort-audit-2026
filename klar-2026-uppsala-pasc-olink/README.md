# Fineschi, Klar, Schuster, Bergquist & Dahl (2026): Uppsala 34-Month PASC Plasma Proteomics Audit

Paper: Fineschi, Klar, Schuster, Bergquist & Dahl, *Frontiers in Immunology* (Feb 23, 2026),
[DOI 10.3389/fimmu.2026.1775044](https://doi.org/10.3389/fimmu.2026.1775044)
(`PMC12968220`, PMID `41808838`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2026),
[DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779)
(`XL-4180_raw_data.csv`; 92 Swedish 34-month PASC patients vs 73 recovered COVID controls; 358 passing Olink Explore Inflammation proteins).
Research use only; not clinical advice.

**Verdict:** Main result holds — the reported protein list reproduces from the deposit; BMI adjustment is not testable from it, and several printed Table 1 summaries and p-values do not agree.

## Summary

The paper reports 358 inflammatory blood proteins measured in 92 non-hospitalized Swedish Long COVID patients 34 months after infection and 73 recovered controls, finding 26 altered proteins (23 higher, 3 lower) led by `OSM` and `IL1RN`. Re-running the public Olink dataset confirms the main assay result: all 26 proteins reproduce to 0.0000 discrepancy, there is no significant plate or well imbalance, all 26 agree in direction across both assay plates, and the main overall variation axis does not differ between groups. The audit flags two secondary reporting inconsistencies in Table 1. First, the printed body-mass-index means, standard deviations, and p-value do not agree (26.3 ± 5.4 vs 24.3 ± 3.6 with printed p = 0.96, whereas the paper's stated equal-variance t-test on those printed values gives p ≈ 0.007; which figure is in error cannot be told, and the paper's Supplementary Table S3 notes that 15 of the 26 proteins correlate with BMI inside patients). Second, four printed categorical p-values equal what Fisher's exact test returns if group totals replace the counts without the feature (one explanation, while Wave 1 matches neither calculation). The Olink file holds no clinical columns; the paper points to a per-participant Supplementary Table S1, not checked here, so BMI adjustment cannot be tested from the SciLifeLab deposit alone.

## Main findings

The core Olink proteomics analysis is reproducible and internally consistent. Across 165 biological samples (92 PASC, 73 recovered controls) and 358 assays passing Olink batch quality control (10 excluded by Olink QC, 0 sample warnings), Welch t-tests with false-discovery adjustment match all 26 of 26 published Table 2 proteins (23 higher, 3 lower) with a 0.0000 maximum difference in rounded group means and adjusted p-values. There is no significant plate imbalance (54 vs 34 on plate 1 and 38 vs 39 on plate 2, Fisher p = 0.157) or well-index imbalance (rank p = 0.480). Splitting the dataset by plate reproduces the direction of all 26 proteins (26 of 26 sign agreement; 26-protein correlation r = 0.721; panel-wide Cohen's d rank correlation +0.441, p = 1.7e-18), and none of the 26 hits has more than 25% of measurements below the detection limit.

The largest global axis of variation (`PC1`, 24.7% of variance) correlates tightly with 13 intracellular and platelet markers (r = 0.978) and varies with sample number inside both patients (rank correlation -0.665, p = 5.0e-13) and controls (-0.577, p = 8.9e-8); the Olink file records no collection dates or waves, so a blood-handling or collection-period difference is one interpretation. Importantly, this axis does not differ between patients and controls (p = 0.659), and adjusting for it in regression keeps all 26 of 26 published proteins significant while raising total false-discovery hits to 61.

| Audit check (`scilifelab.31316779`, 92 PASC vs 73 controls) | Recomputed result | Context |
|---|---|---|
| Main 358-protein Welch BH-FDR < 0.05 | 26 / 26 exact match (23 up, 3 down; max diff 0.0000) | Reported protein list reproduces |
| Plate & well balance / split-plate replication | Plate p = 0.157, well p = 0.480; 26/26 same sign (`rho = +0.441`) | No significant plate imbalance; 0/26 > 25% below LOD |
| Global `PC1` (24.7% var, r = 0.978 with 13 lysis probes) | Balanced (p = 0.659); `PC1`-adjusted OLS keeps 26/26 (61 total) | Varies with sample number in both groups; no period column in CSV |
| Table 1 BMI (26.3 ± 5.4 vs 24.3 ± 3.6 kg/m²) | Printed p = 0.96 vs equal-variance t-test p ≈ 0.007 (0.0072) | Printed values do not agree; which figure is in error is unknown |
| Table 1 categorical rows (Fisher's exact test) | High ed 0.47 vs 0.085; Secondary 0.18 vs 0.080; Wave 1 0.09 vs 0.045 | 4 rows match replacing non-events with group totals; Wave 1 matches neither |

Two secondary inconsistencies appear in Table 1. First, Table 1 prints mean body mass index as 26.3 ± 5.4 in PASC versus 24.3 ± 3.6 in controls with p = 0.96. The printed means, SDs, and p-value do not agree: the paper's stated equal-variance t-test on those printed values gives p ≈ 0.007 (0.0072; Welch sensitivity 0.0050 in `DETAILS.md`), and which printed figure is in error cannot be told. In Results and Supplementary Table S3, the authors note that 15 of the 26 altered proteins correlate with body mass index inside PASC (14 positively and `SCGB3A2` negatively) and discuss BMI as a possible confounder. All 15 align in sign with a higher patient BMI, though most of the 26 proteins (23 of 26) are higher in patients regardless. Because `XL-4180_raw_data.csv` holds no clinical columns — the paper points to a per-participant Supplementary Table S1, not checked here — BMI adjustment is not testable from the SciLifeLab deposit.

Second, four printed categorical p-values in Table 1 equal what Fisher's exact test returns if group totals (`N`) replace the counts without the feature (`N - k`): High education (60/92 vs 57/73) prints 0.47 against standard 2×2 Fisher 0.085 and alternative 0.470; Secondary education (31/92 vs 15/73) prints 0.18 against standard 0.080 and alternative 0.179; and two further small-cell rows follow the same pattern. This is one explanation for those four rows; Wave 1 (35/92 vs 17/73, printed 0.09 vs standard 0.045 and alternative 0.150) matches neither calculation.

## What holds up and limits

The authors deserve credit for an open Olink deposit whose main 26-protein result reproduces to four decimal places with no significant plate imbalance, balanced global variation, and candid disclosure in the text and Table S3 that 15 of the 26 proteins associate with body mass index. This note flags secondary Table 1 inconsistencies rather than challenging the assay measurements themselves. Because `XL-4180_raw_data.csv` contains no clinical columns (and the paper's Supplementary Table S1 was not checked here), BMI-adjusted re-testing is not testable from the SciLifeLab deposit alone.

## Questions for the authors

1. Could Table 1 be checked where the printed values do not agree — specifically BMI (printed 26.3 ± 5.4 vs 24.3 ± 3.6 and p = 0.96, where the paper's stated equal-variance t-test on the printed summaries gives p ≈ 0.007) and the categorical rows (High education 0.47 vs 0.085, Secondary education 0.18 vs 0.080, and Wave 1 0.09 vs 0.045)?
2. Because `XL-4180_raw_data.csv` holds no clinical columns (and Supplementary Table S1 was not checked here for linkage to Olink sample IDs), could the authors report how many of the 26 proteins remain significant at 5% false-discovery rate after adjusting for BMI and recruitment phase, or provide a linkable de-identified covariate file alongside the SciLifeLab deposit?

## Reproduce

Runs in ~2–3 seconds (`~262 MiB` peak RSS). Because SciLifeLab/Figshare sometimes returns HTTP 403 to automated or cloud-server requests, download `XL-4180_raw_data.csv` from [DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779) if needed and pass `--data-dir`. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download XL-4180_raw_data.csv from the DOI and run:
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py --data-dir /path/to/folder
```
