# Sardell et al. (2026) PrecisionLife / DecodeME — Technical Details

Supporting technical documentation for [README.md](README.md). All results are
computed live in ~8 s by [`reproduce.py`](reproduce.py) from Springer Nature
supplements (`MOESM1_ESM.docx`: Tables S6, S9, S10, Supplementary Results;
`MOESM2_ESM.xlsx`: `Ext T1`, `Ext T3`, `Ext T6`, `Ext T10`, `Ext T11`,
`Ext T12`), NCBI RefSeq GRCh38.p14 (`GCF_000001405.40_GRCh38.p14_feature_table.txt.gz`,
18,970 autosomal protein-coding genes), and Gene Ontology Consortium files
(`goa_human.gaf.gz`, `go-basic.obo`). Research use only; not medical advice.

## 1. Genomic-Span Inflation Across Gene Lists (GRCh38.p14, n = 18,970)

| Gene Set (Parsed Live from Supplements) | Mapped n | Median Span | Mean Span | > 250 kb | > 500 kb | Fold vs Genome Median (MWU p) |
|---|---:|---:|---:|---:|---:|---|
| Autosomal protein-coding (all) | 18,970 | 24.9 kb | 65.3 kb | 5.0% | 1.6% | 1.00x |
| Non-ME genes | 16,722 | 21.4 kb | 47.7 kb | 2.5% | 0.5% | 0.86x |
| PrecisionLife ME (2,311 in `Ext T1`) | 2,248 | 100.7 kb | 196.4 kb | 24.0% | 9.6% | 4.05x (p < 1e-300) |
| PrecisionLife Core (259 in `Ext T3`) | 253 | 132.8 kb | 285.1 kb | 36.0% | 15.4% | 5.34x (p = 2.33e-52) |
| Long COVID x ME Overlap (102 in `Table S9`) | 102 | 371.3 kb | 483.6 kb | 56.9% | 39.2% | 14.94x (p = 1.35e-43) |
| All of Us LC x ME Overlap (76 in `Table S9`) | 76 | 407.3 kb | 494.3 kb | 57.9% | 42.1% | 16.38x (p = 5.65e-35) |

Decile gradient: ME gene hit rate rises monotonically from 1.63% in Decile 1
(0.1–3.2 kb) to 44.02% in Decile 10 (153.5–2,473.6 kb), a 26.95-fold ratio
(Core: 0.16% to 6.38%; LC x ME: 0.00% to 3.80%).

## 2. Residual Length Bias Inside PrecisionLife's 3-Bin Permutation (`Table S10`)

PrecisionLife ran a 3-bin length-matched permutation (<= 50 kb, 50–250 kb,
> 250 kb, reporting p = 0.0002–0.0004 in `Table S10`) for the Long COVID
overlap, without applying it to the 259-core-gene GO enrichment (`gseapy`),
HPA/GTEx tissue enrichment (`Ext T13`), or `Ext T12` functional groups. Inside
every bin, residual gene-length differences remain:

| `Table S10` Length Bin | n (GRCh38.p14) | Non-ME Median | ME Median (MWU p) | LC x ME Median (MWU p) |
|---|---:|---:|---|---|
| <= 50 kb | 12,966 | 12.9 kb | 22.1 kb (p = 1.94e-39) | 27.6 kb (p = 0.0237) |
| 50–250 kb | 5,050 | 88.1 kb | 114.3 kb (p = 2.86e-34) | 142.0 kb (p = 1.51e-03) |
| > 250 kb | 954 | 342.9 kb | 440.0 kb (p = 6.73e-16) | 630.6 kb (p = 4.26e-11) |

## 3. 259-Core-Gene GO Enrichments Before and After Cubic Length Adjustment

Logistic regression adjusting for a cubic polynomial of `log10(span_bp)` on
both PrecisionLife's `Ext T10` GO seeds (plus `go-basic.obo` descendants) and
broad official GOA categories (n = 253 mapped core genes):

| Gene Set (259 Core Genes, n = 253 Mapped) | Raw Fisher OR (p) | Cubic `log10(length)`-Adjusted OR (p) |
|---|---:|---:|
| `Ext T10`: Neurological processes (bg med 45.1 kb) | 1.81 (p = 6.76e-04) | 0.90 (p = 0.5632) |
| `Ext T10`: Energy metabolism (bg med 28.5 kb) | 0.97 (p = 0.843) | 1.05 (p = 0.7378) |
| `Ext T10`: Inflammation & autoimmunity (21.0 kb) | 0.79 (p = 0.302) | 1.00 (p = 0.9942) |
| `Ext T10`: Mitochondrial dysfunction (23.1 kb) | 0.83 (p = 0.473) | 1.02 (p = 0.9295) |
| `Ext T10`: Innate immunity (18.0 kb) | 0.99 (p = 1.000) | 1.42 (p = 0.1849) |
| Broad GOA: Neurological / synapse / axon / neuron | 1.59 (p = 1.90e-03) | 0.84 (p = 0.2578) |
| Broad GOA: Cell adhesion / cadherin | 1.77 (p = 1.28e-02) | 0.96 (p = 0.8777) |
| Broad GOA: Calcium / ion channel | 1.42 (p = 0.0755) | 0.88 (p = 0.5423) |
| Broad GOA: Immune / inflammatory | 0.82 (p = 0.467) | 1.04 (p = 0.8531) |

In the paper's own `Ext T12`, 4 of 5 functional groups were already null or
depleted (Energy p = 0.273, padj = 0.682; Inflammation FE = 0.79, p = 0.905;
Mitochondrial FE = 0.88, p = 0.784; Innate immunity FE = 0.75, p = 0.921). The
sole nominal group (Neurological processes: FE = 1.53, padj = 0.041) has an
`Ext T11` median gene length of 417.9 kb (16.8x genome median), and `Ext T12`
fold-enrichment rank order matches median gene span (417.9 > 119.9 > 41.0 ~
39.0 > 29.2 kb).

## 4. Batch Reproducibility, Length-Weighted Overlap Null, and Clinical Subtyping

- **Analysis 1 vs Analysis 2 (`Table S6`):** Swapping Discovery and Refinement
  between DecodeME Batch 1 (12,463 signatures, 1,001 genes) and Batches 2+3
  (9,963 signatures, 1,647 genes) shares 15 of 22,411 (0.067%) identical
  signatures, 201 of 7,555 (2.66%) SNPs, and 337 genes (14.58%). `Table S6`
  lists 2,915 A1 SNPs versus 2,748 in Supplementary Results text.
- **Length-weighted Poisson null (`p_i = 1 - exp(-lambda * L_i)`):**
  - Expected A1 (1,001) intersect A2 (1,647) gene overlap rises from 86.9
    (uniform) to 288.8 under gene length alone (vs 337 observed, 1.17x).
  - Expected Sano GOLD LC (235) intersect ME (2,311) overlap rises from 28.6
    (uniform, Fisher p < 1e-30) to 96.2 under gene length alone (vs 102
    observed, 1.06x), with a predicted median overlap span of 399.5 kb (vs
    371.3 kb observed).
  - Precision caveat on public 2023 PrecisionLife lists: matching directly on
    gene length or variant count yields 34 of 70 shared genes vs 25.9 expected
    (1.31x, p = 0.013; 1.23x, p = 0.04 matched on variant count), with the
    residual excess confined to 8 short (< 100 kb) genes from the Fatigue
    Dominant cohort.
- **Clinical subtyping (`Ext T6`):** 0 of 22 phenotypes in the highlighted
  TLR3 / rintatolimod subgroup reach uncorrected p < 0.05 (min raw p = 0.1400;
  all 22 Bonferroni p = 1.0000). Across all 259 x 39 = 10,101 gene-phenotype
  tests, the paper reports 0 FDR-significant pairs, and its XGBoost classifier
  dropped from Train AUROC 0.96 to Test AUROC 0.57.
- **Surviving signals and study confounding:** `6p22.1`/`6p22.2` MHC and
  DecodeME GWAS-1 lead loci (`BTN2A2`, `CSE1L`, `SUDS3`, `DARS2`, `OLFM4`,
  `CA10`) appear in Table 3, and the test-set non-6p22.1 signature count score
  reached OR = 1.23/SD (p = 4e-21, sex + 10 PCs), while DecodeME saliva cases
  and UKB blood controls remain 100% study-confounded (`PC1` p = 0.006).
