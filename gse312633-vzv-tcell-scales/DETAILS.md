# Carroll, Raman, Visvabharathy et al. (2026, `GSE312633`) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed by `reproduce.py` directly from `GSE312633_salmon_counts.csv.gz` (NCBI GEO, 60,728 Ensembl gene rows × 32 matched Pre/Post VZV CD4+ memory T-cell libraries from 16 donors) mapped to official HGNC symbols. Zero individual sample, pair-number, or `GSM` identifiers are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13441075`) states | Independent verification on `GSE312633` | Assessment |
|---|---|---|---|
| Donor pairing and depth | 16 matched donors sampled before and after COVID-19 | Primary biological sex matches 16/16 pairs (8 female, 8 male; 5 libraries show low-level opposite-sex index-hop bleed); paired `GSTM1` r = 0.950, `ERAP2` r = 0.952, `XIST` r = 0.973; 26-gene HLA self-#1 match 11/16 Pre→Post and 12/16 Post→Pre; depth balanced (7.68M vs 7.18M, paired p = 0.3973). | Verified clean pairing |
| Dominant PCs reflect age/batch | Disclosed in Results/Methods: dominant PCs captured age and batch rather than COVID status | Verified: `PC1–15` are 75.0% between-donor variation (25.0% within-donor), forcing within-donor variation into `PC16–31` (76.6% within-donor). Standard paired modeling (`~ donor + condition`) already removes all 15 donor baselines without label leakage. | Credit + context |
| Standard paired DE on raw counts | Not reported for Fig 2 (2,048 DEGs called on `SCALES` `PC25–31` projected counts) | Zero BH-FDR < 0.05 genes in paired t-test (min q = 0.9998, lambda = 0.656), paired Wilcoxon (min q = 1.0000), unpaired Welch (min q = 0.9999), and delta-library-size OLS (min q = 0.9998). | Critical new finding |
| Contaminated post-COVID RNA-seq signal | Undisclosed | Contaminated post-COVID sequencing data show elevated cross-sex `RPS4Y1` expression and 36 non-T-cell genes spiked > 500 counts (top 15 at 4,127–66,365 vs median < 20 across other libraries). Drives 1 false `limma-voom` hit (FDR = 0.021 on 15,556 genes) and 8 false unpaired `edgeR` hits; excluding the contaminated pair restores 0/17,655 in `edgeR` QL paired (min FDR = 0.9999) and `limma-voom` (min FDR = 0.411). | High new finding |
| `SCALES` circular projection (`PC25–31`) | Describes data-driven search across PCs for phenotype alignment, reconstructing projected counts and calling 2,048 DEGs (Bonferroni < 0.05, \|log2MeanDiff\| > 1) | Fixed `PC25–31` (6.10%–6.29% variance) yields 0 Bonferroni DEGs on `log2(CPM+1)` and lower R² than the sign-flip null average (0.3639 vs 0.4087, emp p = 0.6705). Label-selected top-6 PCs manufacture 822 Bonferroni DEGs (5,905 FDR) on real data, median 65 (mean 90, IQR 22–133) across 200 within-pair sign-flip nulls, and mean 84 (range 0–239) on 20 pure Gaussian noise matrices. | Critical new finding |
| `PC22–23` steelman check | Not discussed | All-gene `PC22–23` loadings are dominated by `_PAR_Y` duplicates, PAR1/PAR2 pseudoautosomal genes, `RNU1` snRNAs, `RNA5-8SN4` rRNA, and the contaminated post-COVID sample signal. Restricting to 12,586 protein-coding genes on the uncontaminated pairs gives max single-PC emp p = 0.0521 and Top-6 R² emp p = 0.0892; global multivariate paired shift `\|\|mean(Post - Pre)\|\|²` is 225.3 vs null 340.0 (emp p = 0.9927; Z-scored emp p = 0.9869). | Pre-empts counterargument |
| Scope outside `GSE312633` | Figs 3, 4A–K, 5A–C, S10 use flow cytometry, TMRM/MitoSOX, n = 6 plasma metabolomics, Met-Flow, and ELISA; Figs 4L–M and 5D–E use `Boltzmann Brain` | Not deposited in `GSE312633` and not audited here; independent experimental claims remain outside this module's scope. | Scope boundary |

## 2. Standard Paired & Unpaired Differential Expression (Pure Python and R `edgeR`/`limma`)

| Subset | Gene filter | Method | Genes tested | FDR < 0.05 | FDR < 0.10 | Min FDR / q | Frac p < 0.05 |
|---|---|---|---:|---:|---:|---:|---:|
| All 16 pairs | `Count >= 10 in >= 8` | Paired t-test (`log2(CPM+1)`) | 15,556 | 0 | 0 | 0.9998 | 0.0218 |
| All 16 pairs | `Count >= 10 in >= 8` | Paired Wilcoxon | 15,556 | 0 | 0 | 1.0000 | — |
| All 16 pairs | `Count >= 10 in >= 8` | Unpaired Welch t-test | 15,556 | 0 | 0 | 0.9999 | — |
| All 16 pairs | `CPM >= 1 in >= 8` | Delta-libsize-adjusted paired OLS | 16,319 | 0 | 0 | 0.9998 | — |
| All 16 pairs | `filterByExpr` | R `edgeR` QL paired | 17,942 | 0 | 0 | 0.2283 | 0.0286 |
| All 16 pairs | `filterByExpr` | R `edgeR` QL unpaired | 17,942 | 8 | 12 | 5.7e-5 | 0.0219 |
| All 16 pairs | `filterByExpr` | R `limma-voom` paired (`robust = TRUE`) | 17,942 | 0 | 5 | 0.0504 | 0.0223 |
| All 16 pairs | `Count >= 10 in >= 8` | R `limma-voom` paired (`robust = TRUE`) | 15,556 | 1 | 1 | 0.0210 | 0.0188 |
| All 16 pairs | `filterByExpr` | R `limma-trend` paired | 17,942 | 0 | 0 | 1.0000 | 0.0201 |
| **Uncontaminated pairs** | `filterByExpr` | **R `edgeR` QL paired** | **17,655** | **0** | **0** | **0.9999** | 0.0268 |
| **Uncontaminated pairs** | `filterByExpr` | **R `edgeR` QL unpaired** | **17,655** | **0** | **0** | **1.0000** | 0.0170 |
| **Uncontaminated pairs** | `filterByExpr` | **R `limma-voom` paired (`robust = TRUE`)** | **17,655** | **0** | **0** | **0.4111** | 0.0214 |
| **Uncontaminated pairs** | `Count >= 10 in >= 8` | **R `edgeR` QL / LRT / `voom` / `trend`** | **15,487** | **0 / 0 / 0 / 0** | **0** | **0.9997–0.9999** | 0.0155–0.0214 |

*(Note: on the sparse `filterByExpr` universe of uncontaminated pairs, non-quasi-likelihood `edgeR` LRT flags 3 sparse low-count rows; all 3 vanish on `Count >= 10 in >= 8`, where `edgeR` LRT min FDR = 0.9999.)*

## 3. Named Headline Genes & 13 Mitochondrial OXPHOS Genes (Raw Paired `log2(CPM+1)`, All 16 Pairs)

| Gene | Paper claim | Paired mean diff (`log2(CPM+1)`) | Pairs Post > Pre | Paired t p | BH q (16,319 genes) | Direction vs. paper |
|---|---|---:|---:|---:|---:|---|
| `SLC5A3` | Down | -0.112 | 5 / 16 | 0.0301 | 0.9999 | Same (NS after FDR) |
| `TCF7` | Down | -0.037 | 8 / 16 | 0.7884 | 0.9999 | Same (null) |
| `LY6E` | Down | -0.081 | 7 / 16 | 0.6750 | 0.9999 | Same (null) |
| `ERAP2` | Down | +0.126 | 9 / 16 | 0.2081 | 0.9999 | **Opposite** |
| `IL2RA` | Down | +0.033 | 9 / 16 | 0.8519 | 0.9999 | **Opposite** |
| `IL2RB` | Down (Discussion) | +0.066 | 9 / 16 | 0.4996 | 0.9999 | **Opposite** |
| `MX1` | Up | +0.114 | 10 / 16 | 0.5779 | 0.9999 | Same (null) |
| `CISH` | Up | -0.081 | 7 / 16 | 0.7887 | 0.9999 | **Opposite** |
| `MT-ND5` | Up | -0.063 | 8 / 16 | 0.8575 | 0.9999 | **Opposite** |
| `MAN1C1` | Up (Discussion) | +0.076 | 9 / 16 | 0.6304 | 0.9999 | Same (null) |

Across all 13 mitochondrial-encoded OXPHOS genes (`MT-ND1`–`6`, `MT-ND4L`, `MT-CYB`, `MT-CO1`–`3`, `MT-ATP6`, `MT-ATP8`), 9 of 13 show slightly negative mean paired shifts (-0.150 to -0.012) and all 13 have BH q = 0.9999 (smallest raw p = 0.285 for `MT-ND6`).

## 4. `SCALES` Projection, Sign-Flip Permutations, and Gaussian Noise Simulations

| Test (16,319 expressed genes unless noted) | Observed statistic | Null benchmark | Empirical p / False DEGs |
|---|---|---|---|
| Variance in `PC25–31` (`CPM >= 1` / `Count >= 10`) | 6.29% / 6.10% | — | Minor tail of spectrum |
| Fixed `PC25–31` R² with Pre/Post (10,000 sign flips) | 0.3639 | Null mean 0.4087 | emp p = 0.6705 (protein-coding 0.7763) |
| Fixed `PC25–31` projected DEGs on `log2(CPM+1)` | 0 Bonferroni (0 FDR) | — | Zero hits |
| Top-6 label-selected PCs (`[22,23,25,28,30,31]`) real | 822 Bonferroni (5,905 FDR) | — | Circular label reuse |
| 200 within-pair sign-flip nulls (Top-6 PCs) | Median 65 (mean 90, IQR 22–133) Bonf | Mean 2,485 BH-FDR | Severe false-positive inflation |
| 20 pure Gaussian noise matrices (Top-6 PCs) | Mean 84 (range 0–239) Bonf | Mean 2,773 BH-FDR | Manufactures DEGs from i.i.d. noise |
| Uncontaminated pairs, protein-coding (`n = 12,586`, excl. `_PAR_Y`) | Max 1-PC R² = 0.3377; Top-6 R² = 0.7787 | Null Top-6 mean 0.6798 | emp p = 0.0521 (1-PC) / 0.0892 (Top-6) |
| Global multivariate paired shift `\|\|mean(Post - Pre)\|\|²` | 225.3 (16,319 genes) | Sign-flip null mean 340.0 | emp p = 0.9927 (Z-scored emp p = 0.9869) |
