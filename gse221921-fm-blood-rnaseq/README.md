# Mohapatra et al. (`GSE221921`, *Sci. Rep.* 2024) — Fibromyalgia Whole-Blood RNA-Seq Audit

Paper: Mohapatra et al., *Scientific Reports* (2024), DOI
[`10.1038/s41598-024-53874-8`](https://doi.org/10.1038/s41598-024-53874-8),
[`PMC10873305`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10873305/). Public
deposit: NCBI GEO
[`GSE221921`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221921)
(N = 189 whole-blood libraries: 96 fibromyalgia, 93 controls; 21,375 genes).
Research use only; not medical advice.

## Summary

Mohapatra et al. profiled whole-blood gene activity in 96 people with
fibromyalgia and 93 controls and reported distinct patient gene signatures and
three subgroups. Auditing the public GEO spreadsheet reveals a 50.7
percentage-point sex imbalance (94.8% vs 44.1% female), 9 of 189 libraries
whose sex-chromosome expression disagrees with recorded sex, and systematically
higher sample-name numbers in patients than controls (median 597.0 vs 439.0).
Adjusting for sequencing scale or sample order alone leaves thousands of genes
significant, whereas adjusting for seven blood-cell-mix scores estimated from
the RNA table cuts sex-concordant female hits from 5,177 to 348 (and to 1 gene,
ZNF827, under full adjustment). Because cell scores come from the same RNA
matrix and clinical blood counts and subgroup labels were not deposited,
disease-driven immune shifts cannot be separated from sample handling here, and
modest residual differences remain.

## Main findings

Ninety-one of 96 fibromyalgia patients (94.8%) are recorded female versus 41 of
93 controls (44.1%, Fisher p = 3.47e-15). The paper lists these counts in
Methods without describing sex or batch adjustment, whereas the GEO summary
describes "93 matched controls" and two major signatures (44 and 31 patients)
rather than the paper's three subgroups (first group 43). Separately, 9 of 189
libraries (4.8%) show X- and Y-chromosome gene activity disagreeing with
recorded sex (4 recorded control males with minimal Y signal and 5 recorded
females with strong Y signal). Excluding recorded females with elevated Y
signal leaves 122 sex-concordant females (83 fibromyalgia, 39 controls).

Numbers embedded in deposited sample names are systematically higher in
patients than controls (median 597.0 vs 439.0, p = 1.87e-7; 5-fold separation
AUC = 0.718 overall, 0.759 in concordant females) and track detected gene
count, mitochondrial share, and red-cell precursor genes (|rho| = 0.52 to
0.57), suggesting patients and controls may have been collected or processed at
different times. Because the paper's three subgroup labels are absent from GEO,
they could not be tested directly; broad unsupervised variation inside both
patients and controls tracks total normalized signal, detected genes, and
platelet genes (rho = +0.71 to +0.85).

Across 15,785 expressed genes in concordant females (5,177 unadjusted hits at
5% false-discovery rate), library metrics alone leave 3,446 hits (75.1% effect
kept) and sample numbers alone leave 2,339 (79.4%). Adding the seven
RNA-derived blood-cell scores drops hits to 348 (48.6% effect kept), and the
full covariate model (`F3`) leaves 1 hit (`ZNF827`). Yet 89.7% of unadjusted
female hits still point in the same direction at 33.8% of their original size
(14.2% at p < 0.05 vs 5% expected), and residualized cross-validated AUC stays
at 0.687 in females (0.625 overall).

| Model (15,785 Expressed Genes) | Cohort N | BH-FDR < 0.05 | Effect Kept | Same Sign | % p < 0.05 |
|---|---:|---:|---:|---:|---:|
| `M0` All unadjusted | 189 | 7,806 | 100.0% | 100.0% | 55.5% |
| `M1` All + inferred sex | 189 | 4,585 | 80.5% | 100.0% | 40.7% |
| `M1+Cell7` All + sex + 7 cell scores | 189 | 731 | 37.7% | 86.5% | 21.4% |
| `M3` All full covariate model | 189 | 89 | 21.4% | 76.3% | 13.5% |
| `F0` Concordant females unadjusted | 122 | 5,177 | 100.0% | 100.0% | 44.1% |
| `F_Cell7` Concordant F + 7 cell scores | 122 | 348 | 48.6% | 97.4% | 18.5% |
| `F3` Concordant F full model | 122 | 1 (`ZNF827`) | 33.8% | 89.7% | 14.2% |

## What holds up and limits

The paper accurately disclosed the 91F/5M vs 41F/52M split in Methods, and
modest directional signal persists after full adjustment (89.7% same sign, 198
genes at p < 0.001, residual AUC 0.625–0.687). Because blood-cell scores come
from the same expression table and GEO omits complete blood counts, raw counts,
age, BMI, medications, processing dates, and subgroup labels, disease-related
immune differences cannot be separated from pre-analytical or demographic
confounding, nor can labeling errors be separated from cross-sample bleed in
the 9 sex-discordant libraries.

## Questions for the authors

1. Do the main gene-expression findings hold in a sex-adjusted or female-only
   model, what explains the 9 sex-discordant libraries, and why does GEO refer
   to "93 matched controls" and two signatures while the paper reports three?
2. What collection, enrollment, or laboratory processing order corresponds to
   the numeric values inside sample names (median 597.0 vs 439.0, p = 1.87e-7)?
3. Do the three reported patient subgroups track library scaling or blood-cell
   mix, and what persists after raw-count normalization plus blood-count and
   batch control?

## Reproduce

Runs live in ~20 s (58 MB GEO workbook), printing zero raw sample IDs. All 13
covariate models, sex-marker thresholds, and pathway checks are in
[DETAILS.md](DETAILS.md).

```bash
python gse221921-fm-blood-rnaseq/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --xlsx /path/to/GSE221921_FM_ProcessedData.xlsx
```
