# Fineschi, Klar, Schuster, Bergquist & Dahl (2026): Uppsala 34-Month PASC Plasma Proteomics Audit

Paper: Fineschi, Klar, Schuster, Bergquist & Dahl, *Frontiers in Immunology* (Feb 23, 2026),
[DOI 10.3389/fimmu.2026.1775044](https://doi.org/10.3389/fimmu.2026.1775044)
(`PMC12968220`, PMID `41808838`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2026),
[DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779)
(`XL-4180_raw_data.csv`; 92 Swedish 34-month PASC patients vs 73 recovered COVID controls; 358 passing Olink Explore Inflammation proteins).
Research use only; not clinical advice.

**Verdict:** Main result holds — all 26 reported plasma proteins reproduce to four decimal places with clean plate balance, full split-plate replication, and balanced blood-handling scores; however, Table 1 prints a wrong body-mass-index p-value (0.96 vs exact 0.0050) alongside a 2×2 Fisher coding error, leaving body-mass-index adjustment open because per-sample covariates were omitted from the public CSV.

## Summary

Fineschi, Klar, Dahl and colleagues measured 358 inflammatory blood proteins in 92 non-hospitalized Swedish Long COVID patients 34 months after infection and 73 recovered controls, reporting 26 altered proteins (23 higher, 3 lower) led by `OSM` and `IL1RN`. Re-running the public Olink dataset confirms the main laboratory finding cleanly: all 26 proteins reproduce to 0.0000 discrepancy, plates and wells are well balanced, all 26 agree in direction across both assay plates, and the main blood-processing variation axis is equal between groups. The audit flags two secondary reporting issues in Table 1: body mass index is printed as 26.3 ± 5.4 versus 24.3 ± 3.6 with p = 0.96 when the exact test gives p = 0.0050 (while the authors' own Table S3 notes that 15 of the 26 proteins track body mass index, all 15 in the same direction as the higher patient weight), and several Table 1 categorical p-values reflect a 2×2 table coding bug using total group size instead of non-event counts. Because per-sample demographics and body mass index were omitted from the public CSV, independent BMI-adjusted re-testing cannot yet be run on the open file.

## Main findings

The core Olink proteomics analysis is reproducible and technically clean. Across 165 biological samples (92 PASC, 73 recovered controls) and 358 assays passing Olink batch quality control (10 excluded by Olink QC, 0 sample warnings), Welch t-tests with false-discovery adjustment match all 26 of 26 published Table 2 proteins (23 higher, 3 lower) with a 0.0000 maximum difference in rounded group means and adjusted p-values. Samples were properly mixed across the two plates (54 vs 34 on plate 1 and 38 vs 39 on plate 2, Fisher p = 0.157) and across plate wells (rank p = 0.480). Splitting the dataset by plate reproduces the direction of all 26 proteins (26 of 26 sign agreement; 26-protein correlation r = 0.721; genome-wide Cohen's d rank correlation +0.441, p = 1.7e-18), and none of the 26 hits has more than 25% of measurements below the detection limit.

The largest global axis of variation (`PC1`, 24.7% of variance) tracks 13 classic intracellular and platelet blood-handling markers tightly (r = 0.978) and follows sequential sample numbering symmetrically inside both patients (rank correlation -0.665, p = 5.0e-13) and controls (-0.577, p = 8.9e-8), matching the study's two recruitment and freezing waves (spring 2023 vs late 2024). Crucially, this processing axis does not differ between patients and controls (p = 0.659), and adjusting for it in regression keeps all 26 of 26 published proteins significant while raising total FDR hits to 61.

| Audit check (`scilifelab.31316779`, 92 PASC vs 73 controls) | Recomputed result | Context |
|---|---|---|
| Main 358-protein Welch BH-FDR < 0.05 | 26 / 26 exact match (23 up, 3 down; max diff 0.0000) | Main assay result holds |
| Plate & well balance / split-plate replication | Plate p = 0.157, well p = 0.480; 26/26 same sign (`rho = +0.441`) | Clean randomization; 0/26 > 25% below LOD |
| Blood-handling `PC1` (24.7% var, r = 0.978 lysis) | Balanced (p = 0.659); `PC1`-adjusted OLS keeps 26/26 (61 total) | Tracks 2023 vs 2024 waves symmetrically |
| Table 1 BMI (26.3 ± 5.4 vs 24.3 ± 3.6 kg/m²) | Printed p = 0.96 vs exact Welch p = 0.00504 (Student 0.00723) | All 15/15 Table S3 BMI-linked DEPs align with +2.0 gap |
| Table 1 Fisher 2×2 coding (`[[k1, N1], [k2, N2]]`) | High ed printed 0.47 vs true 0.085; Secondary 0.18 vs 0.080 | Total-`N` typo matches 4 Table 1 p-values; Wave 1 0.09 vs 0.045 |

Two secondary issues appear in Table 1. First, Table 1 prints mean body mass index as 26.3 ± 5.4 in PASC versus 24.3 ± 3.6 in controls with p = 0.96, whereas the exact Welch test on those numbers gives t = +2.844, p = 0.00504 (Student p = 0.00723; even worst-case rounding gives p = 0.00831). Reading the manuscript closely, the authors themselves noted in Results and Supplementary Table S3 that 15 of the 26 altered proteins correlate with body mass index inside PASC (14 positively and `SCGB3A2` negatively) and discussed BMI as a possible confounder — and all 15 of 15 shift in the exact direction predicted by the +2.0 kg/m² higher BMI in PASC. Yet the primary case-control tests were left unadjusted for BMI, and per-sample covariates were omitted from `XL-4180_raw_data.csv`. Second, four categorical Table 1 p-values match passing total sample sizes `N` instead of non-event counts `N - k` into `fisher.test()` to the printed decimal (for example, High education 60/92 vs 57/73 prints 0.47 against true 0.085 and buggy 0.4695; Secondary education 31/92 vs 15/73 prints 0.18 against true 0.080 and buggy 0.1785; two smaller comorbidity rows follow the same pattern), and Wave 1 (35/92 vs 17/73) prints 0.09 versus exact 0.0452.

## What holds up and limits

The authors deserve full credit for an open, clean Olink deposit that reproduces to four decimal places, well-randomized plates, balanced pre-analytical blood processing, and candid disclosure in the text and Table S3 that 15 of the 26 proteins associate with body mass index. This note flags secondary Table 1 reporting errors and the missing covariate columns rather than challenging the assay measurements themselves. Because per-sample BMI, age, sex, and recruitment wave are not included in `XL-4180_raw_data.csv`, we cannot yet test directly how many of the 26 proteins remain significant after BMI adjustment on this cohort alone.

## Questions for the authors

1. Could Table 1 be corrected for the printed body-mass-index p-value (0.96 vs exact 0.0050) and the categorical Fisher p-values (High education 0.47 vs 0.085, Secondary education 0.18 vs 0.080, and Wave 1 0.09 vs 0.045)?
2. Could the authors release a de-identified sample-level covariate table (BMI, age, sex, recruitment phase, and wave) alongside `XL-4180_raw_data.csv` — or report how many of the 26 proteins remain significant at 5% FDR after adjusting for BMI and recruitment phase?

## Reproduce

Runs in ~2–3 seconds (`~262 MiB` peak RSS). Because SciLifeLab/Figshare sometimes returns HTTP 403 to automated or cloud-server requests, download `XL-4180_raw_data.csv` from [DOI 10.17044/scilifelab.31316779](https://doi.org/10.17044/scilifelab.31316779) if needed and pass `--data-dir`. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download XL-4180_raw_data.csv from the DOI and run:
OMP_NUM_THREADS=1 python klar-2026-uppsala-pasc-olink/reproduce.py --data-dir /path/to/folder
```
