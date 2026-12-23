# Shahbaz, Osman & Elahi (2026, *Frontiers in Immunology*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from ENA Portal API, NCBI E-utilities (SRA, BioSample, GDS) for `PRJNA1257454`, `PMC12975919` JATS XML (`DOI 10.3389/fimmu.2026.1745933`), and `GEO:GSE270045` (`GSE270045_LC_counts.tsv.gz`). The `123.03 GB` raw FASTQ files are not downloaded because they cannot be externally demultiplexed. Zero raw sequencing-run, BioSample, GEO sample, or participant IDs are hardcoded or printed, and no per-group zero-read shares or per-group mean read counts are printed for individual genes.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC12975919`) statement or disclosure | Live deposit & text verification | Assessment |
|---|---|---|---|
| Public data deposit (`PRJNA1257454`) | Raw single-cell RNA-seq reads deposited in NCBI BioProject `PRJNA1257454` | `8` paired-end runs (`994.50M` read pairs, `298.35 Gb`, `123.03 GB`), `0` GEO records, `0` count matrix, `0` Round-1 well-to-donor barcode keys across all `8` pooled BioSamples | Externally non-demultiplexable (`Not testable from the deposit`) |
| Single-cell subset size & covariate modeling | Recruited 10 female patients and 10 controls overall (`n = 5 vs 5` scRNA-seq subset); explicitly discloses female-only cohort, small sample size, and that *"Based on this cohort design and the limited sample size, additional covariate regression using a DESeq2 design formula was not performed"* | `n = 5 vs 5` exact noncentral-t `MDE80`: `2.02 SD` (`alpha = 0.05`), `2.74 SD` (`0.01`), `4.60 SD` (`3.33e-4`), `8.50 SD` (`Bonf-15k`); exact two-sided MWU min `p = 0.00794` | Single-cell donor-level power restricted to very large effects; rank tests cannot pass `BH < 0.05` across > 6 tests |
| Sequencing depth & QC retention | *"approximately 322,000 cells were used from 10 donors... at a sequencing depth of approximately 35,000 reads per cell"*; `50,856` QC cells retained | `11.27B` claimed vs `994.50M` deposited pairs (`11.33x` below); `84.21%` attrition leaves `19,555.3` pairs (`39,110.5` individual R1+R2 reads) per retained cell | Benign explanation available if `35,000` referred to individual R1+R2 reads per retained cell |
| Differential-expression pipelines | Three Methods sections + Fig. 2A caption (assigns pseudobulk `edgeR-QL` to pathway ranking and cell-level `Seurat::FindAllMarkers` to gene lists) | Mentions `Seurat::FindAllMarkers` (`227` DEGs, cell-level), pseudobulk `edgeR-QL` (`padj < 0.25`), and `DESeq2` (`R v4.2.0`, `|log2FC| > 1`, matching `PMC12711683`) alongside `R v4.4.2` and Fig. 2A `log2FC > 0.25` | Unclear which pipeline produced each figure |
| Bulk whole-blood vs PBMC scRNA-seq | Authors' own Results report `0 / 25` OR genes detected and 5 genes *"paradoxically upregulated"*, interpreting differences as *"complementary rather than discordant"*; discloses whole blood includes granulocytes, platelets, and cell-free RNA absent from PBMCs | Checking `GSE270045` shows `12 / 20` top bulk genes have no reads in most libraries of the lower-expressed group (`6 / 10` bulk-up in controls; `6 / 10` bulk-down in patients); authors' `13` detected top-20 genes show `7 / 13 = 53.8%` same direction (binomial `p = 1.00`) | Comparison is the authors' own Results; `GSE270045` sparsity adds context |

## 2. `PRJNA1257454` Deposit & Read-Depth Summary

| Metric | Value verified live |
|---|---|
| Deposited SRA runs / pooled BioSamples | `8` paired-end runs / `8` pooled BioSamples |
| Total read pairs / bases | `994,502,846` pairs (`994.50M`) / `298.35 Gb` |
| Total compressed FASTQ size | `123.03 GB` (`114.58 GiB`) |
| Linked NCBI GEO / GDS records | `0` |
| BioSample pooling description (all 8 sublibraries) | `"Sublibrary_X_Containing 10 samples, 5 recovered SARS COV2 and 5 with LC"` |
| Round-1 well-to-donor barcode key hits (BioSample, SRA XML, article text) | `0` (`github: 0`, `zenodo: 0`, `figshare: 0`, `round 1: 0`, `demultiplex: 0`) |
| Claimed input cells × depth (`322,000 × 35,000`) | `11.27 billion` reads (`11.33x` deposited read pairs; `3,088.5` pairs/input cell) |
| QC-retained cells (`50,856 / 322,000`) | `15.79%` retained (`84.21%` attrition) |
| Sequencing depth per QC-retained cell | `19,555.3` read pairs (`39,110.5` individual R1+R2 reads) |

## 3. Exact Noncentral-t Donor-Level Power (`n = 5` vs `n = 5`, `df = 8`)

Computed via exact noncentral-t tail probabilities (`nct.sf(tc, df, nc) + finite_neg_tail`, avoiding normal-approximation fallbacks at small degrees of freedom):

| Significance threshold | Two-sided `alpha` | Exact `MDE80` (`Cohen's d`) | Notes |
|---|---:|---:|---|
| Nominal single test | `0.05` | `2.02 SD` | Requires > 2 SD donor separation |
| Moderate screen | `0.01` | `2.74 SD` | — |
| `BH` top-100 of 15,000 genes | `3.33e-4` | `4.60 SD` | — |
| Bonferroni across 15,000 genes | `3.33e-6` | `8.50 SD` | — |
| Exact two-sided Mann–Whitney U | Minimum `p = 2 / C(10, 5)` | `p_min = 0.00794` | Cannot survive `BH < 0.05` across `> 6` tests |

## 4. Companion Bulk RNA-seq (`GSE270045`, `36` Whole-Blood Libraries) Carryover Genes vs. `PMC12975919` PBMCs

To avoid printing per-group zero-read shares or per-group mean counts alongside small arm sizes, `GSE270045` sparsity is summarized qualitatively by gene and as gene counts. Across the 20 top carried-over bulk genes, `6 / 10` bulk-upregulated genes have no reads in most control libraries and `6 / 10` bulk-downregulated genes have no reads in most patient libraries (`12 / 20` sparse in the lower-expressed group).

| Gene | Bulk direction (`PMC12711683`) | `GSE270045` bulk sparsity note | `PMC12975919` PBMC scRNA-seq outcome |
|---|---|---|---|
| `RELN` | Up | Detected in most libraries | Up (concordant) |
| `RPL17-C18orf32` | Up | Most control libraries have no reads | Up (concordant) |
| `ZFHX3` | Up | Detected in most libraries | Up (concordant) |
| `ZNF469` | Up | Most control libraries have no reads | Up (concordant) |
| `MEIS2` | Up | Detected in most libraries | **Down (reversed)** |
| `FEZF2` | Up | Most control libraries have no reads | Undetected |
| `BRINP2` | Up | Most control libraries have no reads | Undetected |
| `HOXC12` | Up | Most control libraries have no reads | Undetected |
| `SKOR2` | Up | Most control libraries have no reads | Undetected |
| `EGR3` | Up | Detected in most libraries | Undetected |
| `PTPRU` | Down | Most patient libraries have no reads | **Up (reversed)** |
| `GMPR` | Down | Detected in most libraries | **Up (reversed)** |
| `WDR62` | Down | Most patient libraries have no reads | **Up (reversed)** |
| `MUC12` | Down | Most patient libraries have no reads | **Up (reversed)** |
| `AIRE` | Down | Detected in most libraries | **Up (reversed)** |
| `TMEM191B` | Down | Most patient libraries have no reads | Down (concordant) |
| `PLEKHN1` | Down | Most patient libraries have no reads | Down (concordant) |
| `PCDHGC5` | Down | Most patient libraries have no reads | Down (concordant) |
| `OLFM1` | Down | Detected in most libraries | Undetected |
| `OLFM2` | Down | Detected in most libraries | Undetected |

Summary: `0 / 25` bulk olfactory receptors detected; `7 / 13` detected top-20 bulk genes match direction (`53.8%`, exact two-sided binomial `p = 1.0000` versus `50%`); `12 / 20` carried-over bulk genes have no reads in most libraries of the lower-expressed group (`6 / 10` bulk-up in controls; `6 / 10` bulk-down in patients).
