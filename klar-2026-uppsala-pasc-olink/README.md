# Fineschi, Klar, Schuster, Bergquist & Dahl (2026): Uppsala 34-Month PASC Plasma Proteomics Audit

Paper: Fineschi, Klar, Schuster, Bergquist & Dahl, *Frontiers in Immunology* (Feb 23, 2026),
[DOI 10.3389/fimmu.2026.1775044](https://doi.org/10.3389/fimmu.2026.1775044)
(`PMC12968220`, PMID `41808838`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2026),
[DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779)
(`XL-4180_raw_data.csv`; 92 Swedish 34-month PASC patients vs 73 recovered COVID controls; 358 passing Olink Explore Inflammation proteins).
Research use only; not clinical advice.

**Verdict:** **Main result holds** — the reported protein list reproduces from the deposit; BMI is not in the deposit (the paper's supplementary table holds it; a BMI-adjusted analysis was not done here), and several printed Table 1 p-values do not match the underlying values.

## Summary

The paper reports 358 inflammatory blood proteins measured in 92 non-hospitalized Swedish Long COVID patients 34 months after infection and 73 recovered controls, finding 26 altered proteins (23 higher, 3 lower) led by `OSM` and `IL1RN`. Re-running the public Olink dataset reproduces the main assay result: under unequal-variance t-tests, all 26 reported proteins match at printed precision (to four decimal places for the adjusted p-values), there is no significant plate or well imbalance, and the main overall variation axis does not differ between groups. The audit flags two secondary reporting inconsistencies in Table 1. First, the printed body-mass-index p-value (0.96) does not match the roughly 2-unit gap between groups (26.3 ± 5.4 vs 24.3 ± 3.6; in a separate check on the paper's supplementary table, the paper's stated equal-variance t-test gives about p = 0.008, unequal-variance t-test 0.005–0.006, and rank test 0.015), and the authors note in Supplementary Table S3 that 15 of the 26 proteins correlate with BMI inside patients. Second, four printed categorical p-values equal what Fisher's exact test returns if group totals replace the counts without the feature (one explanation, while Wave 1 matches neither calculation). BMI is not in the deposit; the paper's supplementary table holds it; a BMI-adjusted analysis was not done here.

## Main findings

The core Olink proteomics analysis is reproducible and internally consistent. Across 165 biological samples (92 PASC, 73 recovered controls) and 358 assays passing Olink batch quality control (10 excluded by Olink QC, 0 sample warnings), unequal-variance (Welch) t-tests with false-discovery adjustment reproduce all 26 of 26 published Table 2 proteins (23 higher, 3 lower): group means and p-values match at printed precision, and adjusted p-values match to four decimal places (0.0000 maximum difference). There is no significant plate imbalance (54 vs 34 on plate 1 and 38 vs 39 on plate 2, Fisher p = 0.157) or well-index imbalance (rank p = 0.480), and none of the 26 hits has more than 25% of measurements below the detection limit. All 26 have the same sign on both plates, as expected when proteins are selected on the pooled data (under shuffled labels, the top 26 selected on pooled data still agree in sign in a median of 25, and all 26 agree about a third of the time; panel-wide rank correlation rho = +0.441 has a shuffled-label p = 0.10 in a separate check). Chosen on one plate and tested on the other, 22 to 24 of 26 keep their sign and 6 to 7 reach p < 0.05.

The largest global axis of variation (`PC1`, 24.7% of variance) correlates tightly with 13 intracellular and platelet markers (r = 0.978) and varies with sample number inside both patients (rank correlation -0.665, p = 5.0e-13) and controls (-0.577, p = 8.9e-8); the Olink file records no collection dates or waves, so a blood-handling or collection-period difference is one interpretation. Importantly, this axis does not differ between patients and controls (p = 0.659), and adjusting for it in regression keeps all 26 of 26 published proteins significant while raising total false-discovery hits to 61.

| Audit check (`scilifelab.31316779`, 92 PASC vs 73 controls) | Recomputed result | Context |
|---|---|---|
| Main 358-protein Welch BH-FDR < 0.05 | 26 / 26 match (23 up, 3 down; padj exact to 4 decimals) | Means and p-values match at printed precision |
| Plate & well balance / across-plate check | Plate p = 0.157, well p = 0.480; 22–24/26 cross-plate sign, 6–7 p < 0.05 | All 26 same sign on both plates as expected for pooled selection (pooled rho = +0.441, shuffled p = 0.10*) |
| Global `PC1` (24.7% var, r = 0.978 with 13 intracellular and platelet markers) | Balanced (p = 0.659); `PC1`-adjusted OLS keeps 26/26 (61 total) | Varies with sample number in both groups; no period column in CSV |
| Table 1 BMI (26.3 ± 5.4 vs 24.3 ± 3.6 kg/m²) | Printed p = 0.96 vs ~0.008 equal-var (0.005–0.006 Welch; 0.015 rank)* | Printed p = 0.96 does not match (~2-unit gap); BMI not in CSV |
| Table 1 categorical rows (Fisher's exact test) | High ed 0.47 vs 0.085; Secondary 0.18 vs 0.080; Wave 1 0.09 vs 0.045 | 4 rows match replacing non-events with group totals (one explanation); Wave 1 matches neither |

*\*Separate checks outside `reproduce.py`: independent re-derivation on the paper's supplementary table for BMI p-values and shuffled-label calibration of rho = +0.441.*

Two secondary inconsistencies appear in Table 1. First, Table 1 prints mean body mass index as 26.3 ± 5.4 in PASC versus 24.3 ± 3.6 in controls with p = 0.96. Recomputed from the paper's supplementary table in a separate check, BMI gives about 0.008 under the paper's stated equal-variance t-test (0.005–0.006 with unequal variances; 0.015 by rank test; a difference of about 2 units), matching the printed summary values (equal-variance p = 0.0072, unequal-variance p = 0.0050), so the printed p = 0.96 does not match. In Results and Supplementary Table S3, the authors note that 15 of the 26 altered proteins correlate with body mass index inside PASC (14 positively and `SCGB3A2` negatively) and discuss BMI as a possible confounder. All 15 of 15 BMI-linked proteins lie in the direction BMI predicts — since 23 of the 26 are higher in patients anyway, high agreement is expected (15 of 15 would arise about 2% of the time by chance). BMI is not in the deposit; the paper's supplementary table holds it; a BMI-adjusted analysis was not done here.

Second, four printed categorical p-values in Table 1 equal what Fisher's exact test returns if group totals (`N`) replace the counts without the feature (`N - k`): High education (60/92 vs 57/73) prints 0.47 against standard 2×2 Fisher 0.085 and alternative 0.470; Secondary education (31/92 vs 15/73) prints 0.18 against standard 0.080 and alternative 0.179; and two further small-cell rows follow the same pattern. This is one explanation for those four rows; Wave 1 (35/92 vs 17/73, printed 0.09 vs standard 0.045 and alternative 0.150) matches neither calculation.

## What holds up and limits

The authors deserve credit for an open Olink deposit whose main 26-protein result reproduces at printed precision (to four decimal places for adjusted p-values) with no significant plate imbalance, balanced global variation, and candid disclosure in the text and Table S3 that 15 of the 26 proteins associate with body mass index. This note flags secondary Table 1 inconsistencies rather than challenging the assay measurements themselves. BMI is not in the deposit; the paper's supplementary table holds it; a BMI-adjusted analysis was not done here.

## Questions for the authors

1. Could Table 1 be checked where the printed p-values do not match — specifically BMI (printed p = 0.96 vs about 0.008 under the stated equal-variance t-test, or 0.005–0.006 with unequal variances, for the ~2-unit difference) and the categorical rows (High education 0.47 vs 0.085, Secondary education 0.18 vs 0.080, and Wave 1 0.09 vs 0.045)?
2. Could the authors report how many of the 26 proteins remain significant at 5% false-discovery rate after adjusting for BMI and recruitment phase?

## Reproduce

Runs in ~2–3 seconds (`~262 MiB` peak memory). Because SciLifeLab/Figshare sometimes returns HTTP 403 to automated or cloud-server requests, download `XL-4180_raw_data.csv` from [DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779) if needed and pass `--data-dir`. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download XL-4180_raw_data.csv from the DOI and run:
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py --data-dir /path/to/folder
```
