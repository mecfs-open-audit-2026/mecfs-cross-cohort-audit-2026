# Detailed Verification Notes: Han et al. (*Communications Medicine*, 2026)

This document records the complete numerical tables recomputed live by
[reproduce.py](reproduce.py) from Springer Nature supplementary workbooks
`43856_2026_1854_MOESM4_ESM.xlsx` (326 KB) and
`43856_2026_1854_MOESM5_ESM.xlsx` (28 KB) for Han et al., *Communications
Medicine* (Aug 20, 2026; `PMC13824411`, DOI `10.1038/s43856-026-01854-6`). Zero
individual sample identifiers are printed or stored. Research use only; not
clinical advice.

---

## 1. Discovery RNA-Seq Quality Control (`MOESM4`, 20 LC vs 20 Healthy)

- **Feature count:** 1,869 microRNAs (`376` expressed at mean TMM-CPM >= 5;
  `19` pass Welch BH-FDR < 0.05 and `20` pass Mann-Whitney BH-FDR < 0.05).
- **Library size balance:** Healthy mean 3,908,995 reads (median 3,779,114) vs
  Long COVID mean 3,489,903 reads (median 3,223,036); Welch `p = 0.2540`,
  Mann-Whitney `p = 0.1075`.
- **Hemolysis proxy `log2((miR-451a + 1)/(miR-23a-3p + 1))`:** Healthy median
  `5.351` vs Long COVID median `5.190` (Mann-Whitney `p = 0.3369`).

### Reference and Denominator MicroRNAs in Discovery RNA-Seq

| MicroRNA | Healthy mean TMM-CPM | LC mean TMM-CPM | TMM log2FC (LC - HC) | Welch p | Welch BH-FDR (376) |
|---|---:|---:|---:|---:|---:|
| `hsa-miR-126-3p` | 7,577.1 | 5,809.7 | -0.4000 | 2.18e-03 | 0.0431 |
| `hsa-miR-126-5p` | 4,898.1 | 3,365.9 | -0.5838 | 1.77e-04 | 0.0066 |
| `hsa-miR-223-3p` | 4,115.4 | 4,097.5 | -0.0401 | 0.8305 | 0.9434 |
| `hsa-miR-451a` | 414,398.5 | 377,231.2 | -0.2844 | 0.3339 | 0.6655 |
| `hsa-miR-23a-3p` | 7,758.3 | 7,896.2 | +0.0092 | 0.9229 | 0.9645 |
| `hsa-miR-122-5p` | 102.7 | 164.5 | +0.4568 | 0.3404 | 0.6655 |

---

## 2. Discovery RNA-Seq (`MOESM4`) vs RT-qPCR Training (`MOESM5 Fig 3A`) Sign Reversal

In `MOESM5` (`Fig 3A`), the legend states that RT-qPCR Ct values were inversed
and global-mean normalized so higher values reflect higher abundance (consistent
with high positive medians for abundant blood markers and strongly negative
medians for low-abundance miRNAs). All four microRNAs carried from discovery to
validation invert direction 180 degrees:

| MicroRNA | RNA-seq TMM log2FC (LC - HC) | RNA-seq Welch p (FDR) | RNA-seq direction | qPCR delta median (LC - HC, n = 85 vs 19) | qPCR MWU p | qPCR direction | Concordance |
|---|---:|---:|---|---:|---:|---|---|
| `hsa-miR-484` | +0.5638 | 3.14e-04 (0.0107) | UP in LC | -0.4100 | 0.0107 | DOWN in LC | Reversed 180 deg |
| `hsa-miR-345-5p` | +0.4534 | 8.83e-04 (0.0277) | UP in LC | -0.4606 | 0.0134 | DOWN in LC | Reversed 180 deg |
| `hsa-miR-210-3p` | +0.4134 | 0.0656 (0.3136) | UP in LC | -0.5513 | 0.0058 | DOWN in LC | Reversed 180 deg |
| `hsa-miR-9-5p` | -0.2743 | 0.1888 (0.4964) | DOWN in LC | +1.0544 | 0.0169 | UP in LC | Reversed 180 deg |

---

## 3. Headline MicroRNA Ratios Across All Three Cohorts

Log2 ratios in discovery RNA-seq are computed directly from raw counts
`log2((num + 0.5)/(den + 0.5))` and are invariant to library-size scaling.

| Ratio | Cohort | n (LC vs HC) | Mean delta (LC - HC) | Direction in LC | MWU p | AUROC (lower in LC) | AUROC (higher in LC) | Hemolysis Spearman rho (p) |
|---|---|---|---:|---|---:|---:|---:|---|
| `hsa-miR-484/hsa-miR-126-3p` | Discovery RNA-seq | 20 vs 20 | +0.9641 | HIGHER | 5.90e-05 | 0.1275 | 0.8725 | +0.339 (0.0325) |
| `hsa-miR-484/hsa-miR-126-3p` | RT-qPCR Batch 1 (Train) | 85 vs 19 | -0.5797 | LOWER | 2.04e-04 | 0.7737 | 0.2263 | — |
| `hsa-miR-484/hsa-miR-126-3p` | RT-qPCR Batch 2 (Test) | 96 vs 31 | -0.3400 | LOWER | 0.0318 | 0.6287 | 0.3713 | — |
| `hsa-miR-345-5p/hsa-miR-223-3p` | Discovery RNA-seq | 20 vs 20 | +0.4950 | HIGHER | 0.0565 | 0.3225 | 0.6775 | +0.407 (0.0091) |
| `hsa-miR-345-5p/hsa-miR-223-3p` | RT-qPCR Batch 1 (Train) | 85 vs 19 | -0.7090 | LOWER | 0.0089 | 0.6929 | 0.3071 | — |
| `hsa-miR-345-5p/hsa-miR-223-3p` | RT-qPCR Batch 2 (Test) | 96 vs 31 | -0.7140 | LOWER | 5.38e-05 | 0.7419 | 0.2581 | — |
| `hsa-miR-210-3p/hsa-miR-126-3p` | Discovery RNA-seq | 20 vs 20 | +0.8155 | HIGHER | 0.0275 | 0.2950 | 0.7050 | +0.613 (<0.0001) |

---

## 4. Inter-Batch RT-qPCR Drift (`Fig 4E` & `Fig 4F`) vs Disease Signal

| Ratio | Disease gap Batch 1 | Disease gap Batch 2 | Batch 2 - Batch 1 drift (Controls) | Batch 2 - Batch 1 drift (Long COVID) | Drift / Gap (Batch 1) | Drift / Gap (Batch 2) |
|---|---:|---:|---:|---:|---:|---:|
| `hsa-miR-484/hsa-miR-126-3p` | -0.5797 | -0.3400 | -1.3580 (p = 2.25e-07) | -1.1184 (p = 4.48e-18) | 2.34x | 3.99x |
| `hsa-miR-345-5p/hsa-miR-223-3p` | -0.7090 | -0.7140 | -0.9484 (p = 5.42e-04) | -0.9533 (p = 5.07e-12) | 1.34x | 1.33x |

---

## 5. Published Multivariable Logistic Models and Cohort Disclosures (`PMC13824411`)

- **Published Table 2 multivariable logistic regression:** Neither ratio reaches
  p < 0.05 in Model 1 (`hsa-miR-484/hsa-miR-126-3p` OR = 0.516, 95% CI
  0.214–1.162, p = 0.121; `hsa-miR-345-5p/hsa-miR-223-3p` OR = 0.600, 95% CI
  0.295–1.147, p = 0.136) or age- and sex-adjusted Model 2 (`OR = 0.487`,
  0.120–1.102, `p = 0.085`; `OR = 0.619`, 0.298–1.210, `p = 0.164`).
- **External miscalibration (disclosed by authors):** At the locked 0.80
  probability threshold on Batch 2, calibration intercept = -1.88, slope = 0.77,
  sensitivity = 97.9%, specificity = 3.2% (1 of 31 controls correctly
  classified).
- **Control recruitment window (disclosed by authors):** All 71 healthy
  controls were COVID-naive and unvaccinated, recruited in May–June 2020,
  whereas Long COVID patients were enrolled March 2021–April 2023 (stored 1–3
  years less at -80 °C and largely vaccinated).
