# Eaton-Fitch et al. (2024, *JCI Insight*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Sections 1–4 are recomputed live by `reproduce.py` directly from `PMC11529985` XML (`DOI 10.1172/jci.insight.183810`) and NCBI GEO `GSE275334` (`series_matrix`, `File_1_Normalised.xlsx`, `File_2_GSA.xlsx`, `File_3_Cell_type.xlsx`). Section 5 summarizes independent external RNA-seq cohort cross-checks (separate from `reproduce.py`). No small counts or range ends are printed.

## 1. Asymmetric Threshold Audit of `File_2_GSA.xlsx` (Rosalind DE Tables, 635 Genes)

| Contrast | Total genes | Unadj p < 0.05 | Unadj p < 0.05 & `|FC| >= 1.5` | 5% BH-FDR (`padj < 0.05`) | 5% BH-FDR & `|FC| >= 1.5` | 10% BH-FDR | Smallest `padj` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `LC vs HC` (Table 3: 29 printed) | 635 | 99 | **29** (exact Table 3 match) | **0** | **0** | 9 | 0.0636 |
| `ME/CFS vs HC` (Table 4: 14 printed) | 635 | 110 | 46 | **23** | **14** (exact Table 4 match) | 33 | 0.0111 |

Exact BH-FDR recomputation on `File_2`'s `pvalue` column reproduces `padj` to 0.000000 across all 635 genes. Main text also prints a decimal typo for `IGHG1` (P = 0.000008 versus 0.000079 in `File_2`).

## 2. Fresh Log2 Differential Expression (`File_1`, 635 Genes × 5 Methods)

| Contrast | Method | Nominal p < 0.05 | 5% BH-FDR (`q < 0.05`) | 10% BH-FDR (`q < 0.10`) | Smallest q |
|---|---|---:|---:|---:|---:|
| `LC vs HC` | Student t | 86 | 0 | 4 | 0.073 |
| `LC vs HC` | Welch t | 89 | 0 | 4 | 0.063 |
| `LC vs HC` | Empirical-Bayes (`limma`) | 85 | 0 | 3 | 0.066 |
| `LC vs HC` | OLS + Age + Sex | 81 | 0 | 0 | 0.126 |
| `LC vs HC` | OLS + Age + Sex + QC | 62 | 0 | 0 | 0.183 |
| `ME vs HC` | Student t | 98 | 0 | 24 | 0.055 |
| `ME vs HC` | Welch t | 94 | 0 | 23 | 0.059 |
| `ME vs HC` | Empirical-Bayes (`limma`) | 93 | 1 (`PIK3R1`) | 25 | 0.050 |
| `ME vs HC` | OLS + Age + Sex | 92 | 1 (`PIK3R1`) | 20 | 0.028 |
| `ME vs HC` | OLS + Age + Sex + QC | 61 | 2 (`PIK3R1`, `EHHADH`) | 5 | 0.048 |
| `ME vs LC` | All 5 methods | 14–40 | 0 | 0 | 0.462–0.993 |

**QC-outlier sensitivity (what holds up):** Excluding the NanoString QC-flagged samples (which inflated control and Long COVID variance) raises log2-scale `ME vs HC` 5% BH-FDR hits to 7 (Welch), 13 (empirical-Bayes), and 15 (Student), while `LC vs HC` stays at 0 in empirical-Bayes (min q = 0.078).

## 3. Cohort-Level Technical QC Imbalance & Repeated 5-Fold Cross-Validation

- **QC metric shifts (`File_1` `Sample QC`, cohort-level only):**
  - `housekeepingGeneScalingFactor`: ME median 0.905 (mean 0.904) vs HC median 1.413 (mean 1.652), Mann–Whitney p = 0.0159, Kruskal–Wallis p = 0.0342. Correlates globally with 188 of 635 genes (29.6%) at p < 0.05 and 103 of 635 at 5% BH-FDR.
  - `Binding density`: ME median 0.675 (mean 0.785) vs HC median 0.550 (mean 0.595), Mann–Whitney p = 0.0275. Correlates with 112 of 635 genes (17.6%) at p < 0.05 and 47 of 635 at 5% BH-FDR.
  - `housekeepingGenesAbove50`: ME mean 100.0% vs HC mean 96.3%, Mann–Whitney p = 0.0204.
- **Repeated 5-fold stratified CV (20 repeats, L2 logistic regression `C = 0.1`, QC residualization nested strictly inside training folds):**

| Contrast | All 635 genes AUROC (BalAcc) | 2 Technical QC metrics ONLY AUROC (BalAcc) | All 635 genes after nested QC residualization AUROC (BalAcc) |
|---|---:|---:|---:|
| `ME vs HC` | 0.796 ± 0.024 (0.752) | **0.707 ± 0.024** (0.559) | 0.705 ± 0.040 (0.693) |
| `LC vs HC` | 0.777 ± 0.055 (0.708) | 0.421 ± 0.057 (0.467) | 0.764 ± 0.054 (0.703) |
| `ME vs LC` | 0.535 ± 0.047 (0.522) | 0.633 ± 0.026 (0.568) | 0.427 ± 0.064 (0.467) |

## 4. Cell-Type Gene Counts & Statistical Power (`MDE80`)

- `File_1` `Summary` & `Annotations` confirm that the highlighted `Treg` score derives from 1 gene (`FOXP3`), `Th1 cells` from 1 gene, `NK cells` from 2 genes, and `CD8 T cells` from 2 genes.
- Exact two-sided nominal `MDE80` (80% power, alpha = 0.05): `ME vs HC` (14 vs 18) = 1.03 SD; `LC vs HC` (15 vs 18) = 1.01 SD; `ME vs LC` (14 vs 15) = 1.08 SD.

## 5. Independent External Replication Across 5 Public ME/CFS Blood RNA-Seq Cohorts (Context Only)

Cross-check of Eaton-Fitch's 14 Rosalind ME/CFS FDR genes across five independent open ME/CFS blood/PBMC RNA-seq cohorts (`Walitt PBMC`, `Gamer PBMC`, `Raijmakers Monocyte`, `GSE130353 Blood`, and `GSE227375 PBMC T0` baseline):

- **Overall sign agreement (14 ME/CFS genes):** 40 of 60 gene-cohort tests share direction (66.7%, two-sided exact binomial p = 0.0135), led by consistent downregulation of `IGHG1` (5/5 cohorts down: Gamer p = 7.6e-6, `GSE227375` p = 0.0026), `IGHG2` (4/5 down: Gamer p = 0.012, `GSE227375` p = 0.0020), `IGHG3` (3/5 down, 3 nominal p < 0.05), `IGHG4` (4/4 down: `GSE227375` p = 0.018), `CD200R1` (5/5 down), `XCL1/2` (5/5 down), and `EHHADH` (4/4 down).
- **Non-replicating upregulated ME/CFS and top LC genes:** Top upregulated ME/CFS hits (`PIK3R1`, `SLC7A5`, `YES1`) reverse direction in 4 of 5 external cohorts, and the top Long COVID gene (`HLA-DQA1`, alongside `HLA-DQB1`) reverses direction in 5 of 5 external cohorts.
- **Author disclosures credited:** Small sample size, omitted sex covariate, significant BMI differences (LC > HC, p = 0.016), and full public release of `GSE275334`.
