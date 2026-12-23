# Gardella, De Vlaminck, Hanson et al. (2025, *PNAS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12377778` XML (`DOI 10.1073/pnas.2507345122`), NCBI GEO `GSE293840`, and the authors' public GitHub repository (`aegardella/cfRNA_MECFS`). No small counts or range ends are printed.

## 1. Cohort Structure & Experimental Confounding (`GSE293840`, N = 168)

- **Overall cohort:** 168 samples (93 ME/CFS cases, 75 sedentary healthy controls; 126 female, 42 male; raw count matrix: 60,708 genes).
- **Site × Diagnosis confounding (chi-square = 11.23, p = 0.0036):**
  - Ithaca, NY: n = 108 (51 cases, 57 controls; 47.2% cases).
  - New York City, NY: n = 32 (19 cases, 13 controls; 59.4% cases).
  - Los Angeles, CA: n = 28 (23 cases, 5 controls; 82.1% cases; LA vs Ithaca Fisher exact OR = 5.14, p = 0.0012).
- **Site × Sequencing Batch confounding (chi-square = 35.59, p = 3.51e-7):** Batch 2024.06.28 contains exclusively Ithaca samples (n = 46).
- **Batch × Diagnosis confounding within Ithaca (n = 108; chi-square = 8.53, p = 0.0141):** Case share rises across the three batches from 26.7% (2023.08.25, 8/30) to 46.9% (2024.03.05, 15/32) to 60.9% (2024.06.28, 28/46).
- **Wet-lab library-preparation date (`sample_metadata.tsv`, 20 dates):** Strongly associated with diagnosis (chi-square = 59.81, df = 19, p = 4.14e-6); 5 of 20 dates (40 of 168 samples, 23.8%) contain only one diagnostic group.
- **Technical and cell-composition shifts:** Library size differs across sequencing batches (Kruskal–Wallis p = 1.75e-22) and between cases and controls within Ithaca (Mann–Whitney p = 0.0017); red-blood-cell marker fraction varies by site (p = 5.82e-5) and batch (p = 2.50e-4); platelet marker fraction varies by site (p = 0.0430) and batch (p = 0.0169).

## 2. Classification Benchmark: Authors' 1,500-Model Grid vs Independent CV & RNA-Free Metadata

Independent 100× repeated 70/30 stratified cross-validation strictly fits gene filtering (mean raw > 50, Welch p < 0.001), standardization, and inner 5-fold regularization inside each training split:

| Predictor / validation scheme | Mean AUROC | Median AUROC | SD | Max AUROC | Mean accuracy |
|---|---:|---:|---:|---:|---:|
| Author `GLMNETLasso` (`ml_outputs_all.tsv`, 100 splits) | 0.625 | 0.626 | 0.068 | 0.810* | 58.8% |
| Author best 100-split mean (`NB`, across 15 models: 0.529–0.650) | 0.650 | — | — | — | — |
| Independent cfRNA L1 Logistic (100× pheno-strat) | 0.594 | 0.593 | 0.064 | 0.748 | 57.0% |
| Independent cfRNA L2 Logistic (100× pheno-strat) | 0.614 | 0.614 | 0.063 | 0.755 | 59.3% |
| Independent cfRNA Random Forest (100× pheno-strat) | 0.615 | 0.616 | 0.061 | 0.745 | 60.0% |
| Independent cfRNA L1 / RF (100× pheno+site-strat) | 0.594 / 0.606 | — | — | 0.761 / 0.786 | — |
| **Metadata: Site alone (zero RNA)** | 0.610 | — | — | 0.724 | 57.1% |
| **Metadata: Site + Batch alone (zero RNA)** | **0.656** | **0.658** | — | **0.825** | **62.6%** |
| Technical proxies alone (`Lib + Plt + RBC + mtRNA`) | 0.629 | — | — | 0.790 | 58.8% |
| **Site + Batch + Sex + Tech proxies** | **0.687** | **0.682** | — | **0.831** | **64.9%** |
| Within Ithaca (n = 108, 50 splits): Batch alone vs cfRNA L1 vs Batch-adj L1 | 0.638 vs 0.631 vs 0.574 | — | — | 0.800 (Batch) | — |

*The Abstract's 0.810 AUROC / 76.7% accuracy is `seed_22_all` (+0.185 / +2.73 SD above the 100-split mean; second highest split = 0.761; `seed_22_all` also has a `val` row in `ml_outputs_all.tsv` at AUROC 0.621, accuracy 57.1%). Majority-class accuracy baseline is 55.4% (93/168). In `ml_shuffle_outputs_all.tsv`, shuffled `GLMNETLasso` averages 0.556 AUROC (max 0.734) despite 45.8% accuracy, consistent with `pROC::roc` default `direction="auto"` folding `AUROC < 0.5` to `1 - AUROC` (replicated in our 20-split permutation check: signed mean 0.514 vs folded mean 0.570).

## 3. Strict Leave-One-Site-Out (LOSO) & Leave-One-Batch-Out (LOBO) CV

| Validation & learner | Ithaca AUROC | Los Angeles AUROC | NYC AUROC | Macro mean AUROC | Pooled OOF AUROC (95% CI) |
|---|---:|---:|---:|---:|---:|
| LOSO L1 Logistic | 0.521 | 0.513 | 0.486 | 0.507 | 0.420 (0.336–0.507) |
| LOSO L2 Logistic | 0.535 | 0.417 | 0.607 | 0.520 | 0.453 (0.369–0.537) |
| LOSO Linear SVM | 0.551 | 0.357 | 0.538 | 0.482 | 0.492 (0.405–0.575) |
| LOSO Random Forest | 0.519 | 0.504 | 0.510 | 0.511 | 0.428 (0.343–0.519) |
| Per-site z-scored LOSO L1 | 0.585 | 0.487 | 0.506 | 0.526 | — |
| Per-site z-scored LOSO L2 | 0.594 | 0.409 | 0.591 | 0.531 | — |
| LOBO L1 / L2 (across 3 batches) | — | — | — | 0.562 / 0.585 | 0.565 / 0.590 |

## 4. Differential Expression, Cross-Site Concordance, & BayesPrism Deconvolution

| Differential-expression model (12,658 expressed genes, mean raw >= 10) | 5% BH-FDR hits | Min q-value | Mean >= 50 (8,191 genes): 5% FDR (min q) |
|---|---:|---:|---|
| Unadjusted (r = 0.931 vs author DESeq2 log2FC) | 5,088 | 0.014 | 3,672 (0.013) |
| Adjusted for Site | 4,883 | 0.015 | 3,614 (0.014) |
| Adjusted for Batch | 4,336 | 0.022 | 3,367 (0.020) |
| **Adjusted for Site + Batch** | **0** | **0.085** | **0 (0.063)** |
| **Adjusted for Site + Batch + Sex + log(LibSize)** | **0** | **0.095** | **0 (0.084)** |
| Adjusted for Site × Batch + Sex + log(LibSize) | 0 | 0.074 | 0 (0.066) |
| Adjusted for Site + Batch + Sex + log(LibSize) + Platelet proxy | 0 | 0.130 | 0 (0.119) |
| Within Ithaca only (n = 108): Unadjusted → Batch + Sex + log(LibSize) | 5,784 → **0** | 0.109 | — |
| Ithaca + NYC pooled (n = 140), Site + Batch + Sex + log(LibSize) | **0** | 0.100 | — |

- **Author 743 published DEGs:** 436 pass mean raw >= 10; 0 of 436 survive 5% BH-FDR after `Site + Batch + Sex + log(LibSize)`.
- **Cross-site log2FC concordance (`Batch + Sex + log(LibSize)` adjusted):**
  - Ithaca vs Los Angeles: all 12,658 genes r = -0.431, rho = -0.453, 32.4% sign agreement (unadjusted r = -0.368, 33.5% sign); 436 author DEGs r = -0.202, rho = -0.344, 24.5% sign agreement.
  - Ithaca vs NYC: all 12,658 genes r = +0.113, 67.6% sign agreement; 436 author DEGs r = +0.493 (p = 4.1e-28), 83.3% sign agreement.
- **BayesPrism cell-type deconvolution (28 cell types):** Adjusting for GEO `Site + Batch (3 pools) + Sex + log(LibSize)` leaves 2 of 28 passing 5% BH-FDR: `Plasmacytoid.dendritic.cells` (p = 0.00021, q = 0.0060) and `Monocytes-3` (p = 0.00195, q = 0.0273); `T.cells-1` (q = 0.131), `Classical_Monocytes` (q = 0.131), `MAIT.cells` (q = 0.131), and `Platelets` (q = 0.131) fall above 5% FDR. Also adjusting for the 20 wet-lab `lib_prep_date` batches leaves 0 of 28 passing 5% BH-FDR (min q = 0.0681).
- **Power:** At 93 versus 75 participants, two-sided MDE80 (alpha = 0.05) is 0.44 SD nominally and 0.73 SD under Bonferroni adjustment across 12,658 genes.
