# Madrid et al. (2026, *JCI Insight*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from *JCI Insight* supplementary workbooks (`sdd2`, `sdd3`, `sdd6`, `sdd7`, `sdd8`, `sdval`), GitHub [`andymadrid/PASC_WGMS_Analysis`](https://github.com/andymadrid/PASC_WGMS_Analysis), UCSC hg38 reference tracks (`genomicSuperDups`, `centromeres`, `gap`, `chromInfo`), and aggregate `GSE270454` metadata (`PMC13826181`). Raw bulk sequencing files sit under controlled access (`phs003658` / `GSE341094`) and were not accessed. Zero raw participant, sample, or `GSM` IDs, individual min–max ranges, or `< 5` personal subgroup counts are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC13826181`) discloses or implements | Independent verification on public files | Assessment |
|---|---|---|---|
| Bulk alignment & conversion chemistry | Methods state `PASC-2` used `EM-seq` + `DRAGEN`, whereas external Colorado/Israeli controls used `WGBS` + `gemBS` (also used in prior `PASC-1`/Albany work) | `Figure 3A` global methylation drops -1.13 pp in Colorado (`p = 3.47e-12`) and -1.72 pp in Israeli (`p = 7.48e-12`); bulk DMRs are 94.4%–99.1% one-sided | Documented aligner and chemistry split across bulk contrasts |
| Segmental duplication concentration | Bulk DMRs reported across `sdd3.xlsx` (`Overlapping all` = 16, Albany replicated = 27, PPPF overlap = 5) | 16/16 (100.0%, 100% bp, `p = 1.46e-21`), 27/27 (`6.90e-36`), 5/5 (`3.08e-7`), and 87.8% of `PASC-2 vs PPPF` lie in UCSC hg38 SegDups vs 7.3%–9.9% in same-platform scDNAm | Headline bulk DMRs sit entirely in high-identity (`92.1%–98.0%`) duplicated segments |
| Colorado control cohort (`GSE270454`) | Methods state only `N = 25` cognitively unimpaired controls were used (excluding MCI and AD) | `Figure 3A` (`sdval.xlsx`) plots `N = 45` Colorado rows, matching the full 45-sample `GSE270454` Bisulfite-Seq series total (`diff = 20` above Methods `N = 25`) | `Figure 3A` row count matches full `GSE270454` total; `dmrseq` inclusion requires author clarification |
| Bulk patient count (Abstract vs Results) | Abstract states 203 bulk PASC patients; Results states 103 (`PASC-1`) + 94 (`PASC-2`) | `sdd2.xlsx` has 103 + 94 = 197 rows (diff = 6) | Six-patient discrepancy between Abstract and Results/`sdd2` |
| `WGMS_Analysis.R` covariate workflow | Requests `adjustCovariate = c("Age", "Sex", ..., "PC1", "PC2")` in `dmrseq` | Line 71 attaches `PC1..PC10` to `bs.sub` only; lines 105–127 pass `bs` or overwrite `bs.sub` from `bs`; line 102 folds prepandemic PPPF into `"Control"` | Public script cannot attach computed `PC1`/`PC2` as written |
| scDNAm pseudobulk `limma` & GO null | Fair credit: `scdnam_analysis_updated.R` uses donor-level pseudobulk `limma` (`n = 3 vs 3`), a 10,000-draw length-matched GO null, and an immune cCRE positive control | `0/1,239` CD4 T FDR (`min 1.000`), `1/9,559` total (`Granulocyte 0.0459`, differing from L667 comment `"none"`), `0/4,672` subsets, `0/16` bulk overlap, `0` GO `emp_fdr < 0.05`, CD4 T cCRE depleted (`OR = 0.482`) | Proper donor-level design; confirms no FDR-supported CD4 T signature at `n = 3 vs 3` |
| `Figure 5F` CD4 T enrichment (`14 / 16`) | Two-sided binomial test vs 50% with 6-lineage BH adjustment (`BH = 0.0251`); text prints `9/16` Monocytes and `5/16` NK | Tracks `sdd6` lineage hypermethylation (`r = 0.916, p = 0.010`); vs CD4 T 71.5% background `p = 0.265 (BH = 1.000)`; 6-cluster bound `BH = 0.188`; `sdval` denominators are `9/12` and `5/7` | Significance depends on flat 50% null and treating 6 clusters as 16 independent loci |

## 2. Segmental Duplication & Pericentromeric/Subtelomeric Audit (UCSC hg38)

Autosomal reference backgrounds: UCSC `genomicSuperDups` covers 4.986% of total autosomal bp (5.200% of non-gap autosomal bp); regions within 5 Mb of centromeres or telomeres cover 17.339% of autosomal bp.

| Region set | `N` | Overlap SegDup (`>= 1 bp`) | Fold vs 4.99% bg (exact binom `p`) | `%` bp in SegDup | Within 5 Mb cen/telo | SegDup OR ≤5 Mb cen/telo | Direction (`% > 0`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| **Headline 16 conserved (`Overlapping all`)** | 16 | **16 (100.0%)** | **20.06× (`1.46e-21`)** | **100.0%** | 7 (43.8%) | **16 (100.0%)** | 100.0% hyper |
| **Albany 27 replicated (`overlap orig 39`)** | 27 | **27 (100.0%)** | **20.06× (`6.90e-36`)** | **100.0%** | 15 (55.6%) | **27 (100.0%)** | 100.0% hyper |
| **PPPF 5 overlapping 16 DMRs** | 5 | **5 (100.0%)** | **20.06× (`3.08e-07`)** | **100.0%** | 1 (20.0%) | **5 (100.0%)** | 0.0% (`beta < 0`) |
| `PASC-2 vs PPPF` (all `q < 0.05`) | 376 | 330 (87.8%) | 17.60× (`< 1e-300`) | 88.5% | 302 (80.3%) | 362 (96.3%) | 5.3% (94.7% `< 0`) |
| `PASC-2 vs Albany` (all `q < 0.05`) | 800 | 352 (44.0%) | 8.83× (`2.82e-232`) | 60.6% | 457 (57.1%) | 564 (70.5%) | 99.1% hyper |
| `PASC-2 vs Colorado` (all `q < 0.05`) | 1,484 | 405 (27.3%) | 5.47× (`6.37e-176`) | 41.0% | 695 (46.8%) | 843 (56.8%) | 94.4% hyper |
| `PASC-2 vs Israeli` (all `q < 0.05`) | 3,694 | 965 (26.1%) | 5.24× (`< 1e-300`) | 34.7% | 1,757 (47.6%) | 2,056 (55.7%) | 98.9% hyper |
| *Same-platform scDNAm:* `CD4 T` (autosomal) | 1,064 | 105 (9.9%) | 1.98× (`5.33e-11`) | 11.6% | 187 (17.6%) | 225 (21.1%) | 69.5% hyper |
| *Same-platform scDNAm:* `Granulocyte` (autosomal) | 2,048 | 184 (9.0%) | 1.80× (`3.62e-14`) | 10.6% | 314 (15.3%) | 399 (19.5%) | 68.8% hyper |
| *Same-platform scDNAm:* `CD8 T` (autosomal) | 634 | 55 (8.7%) | 1.74× (`6.42e-05`) | 10.0% | 112 (17.7%) | 134 (21.1%) | 44.6% hyper |
| *Same-platform scDNAm:* `B cell` (autosomal) | 1,000 | 81 (8.1%) | 1.62× (`1.86e-05`) | 9.0% | 223 (22.3%) | 263 (26.3%) | 38.9% hyper |
| *Same-platform scDNAm:* `NK` (autosomal) | 991 | 76 (7.7%) | 1.54× (`1.81e-04`) | 8.2% | 227 (22.9%) | 265 (26.7%) | 55.6% hyper |
| *Same-platform scDNAm:* `Monocyte` (autosomal) | 2,618 | 191 (7.3%) | 1.46× (`2.01e-07`) | 8.5% | 486 (18.6%) | 563 (21.5%) | 62.2% hyper |

## 3. Paralogous Cluster Structure of the 16 Conserved Headline Bulk DMRs

The 16 rows in `Overlapping all` derive from 14 unique Albany DMR intervals (`chr2:88777586-88784732` `ANKRD36BP2` and `chr3:75789408-75796063` each split into two sub-intervals). Connecting intervals sharing UCSC `genomicSuperDups` paralog partners merges all 16 rows into 6 independent clusters (max segmental-duplication identity 92.1%–98.0%):

| Paralog cluster | Rows | Contributing loci (`Overlapping all`) | Notes |
|---|---:|---|---|
| Cluster 1 | 4 | `chr1` (`LOC105376686`), `chr3` (`LINC00960`), `chr20` (2 intergenic) | Shared inter-chromosomal SegDup family (92.1%–97.1% identity); includes 1 PPPF overlap |
| Cluster 2 | 4 | `chr10q26` (`DHX32` + 3 `FANK1` windows) | Tandem `chr10q26` duplication block (96.6%–97.2% identity); accounts for 3 of 5 PPPF overlaps |
| Cluster 3 | 3 | `chr3` (`ZNF717` + 2 intergenic sub-intervals from 1 Albany DMR) | 94.7% SegDup identity; includes 1 PPPF overlap |
| Cluster 4 | 2 | `chr17` (`LOC124900389`, 2 windows) | 96.5% SegDup identity; pericentromeric |
| Cluster 5 | 2 | `chr2` (`ANKRD36BP2`, 2 sub-intervals from 1 Albany DMR) | 95.6% SegDup identity; pericentromeric |
| Cluster 6 | 1 | `chr2` (`FAM95A`) | 98.0% SegDup identity; pericentromeric |

## 4. Global Methylation (`Figure 3A` & `6A`) and `GSE270454` Composition

| Group (`sdval.xlsx`) | `N` | Mean ± SD (`%`) | Median (`IQR`, `%`) | Delta vs `PASC 2` (pp) | Two-sided Mann-Whitney `p` |
|---|---:|---:|---:|---:|---:|
| `PASC 2` (`EM-seq` + `DRAGEN`) | 94 | 86.207 ± 0.604 | 86.209 (85.894–86.551) | — | — |
| `A` (Albany Healthy) | 27 | 86.086 ± 1.237 | 86.262 (85.797–86.799) | -0.121 | 0.767 |
| `C` (Colorado, `WGBS` + `gemBS`) | **45** | 85.074 ± 0.870 | 85.053 (84.521–85.794) | **-1.133** | **3.47e-12** |
| `I` (Israeli, `WGBS` + `gemBS`) | 23 | 84.485 ± 0.863 | 84.725 (83.665–85.143) | **-1.722** | **7.48e-12** |
| `PPPF` (`Figure 6A`) | 68 | 86.397 ± 1.124 | — | +0.190 | 0.0048 |

The `GSE270454` series metadata list a total of 45 Bisulfite-Seq entries (spanning cognitively unimpaired, MCI, and AD groups as described in the `GSE270454` series summary), matching `Figure 3A`'s 45 Colorado rows rather than the 25 healthy controls described in Methods (`diff = 20`; per-sample titles, ages, and sexes are omitted).

## 5. Single-Cell DNA Methylation (`n = 3 vs 3`), `S. Figure 3` cCRE, and `Figure 5F` Background Audit

At `n = 3 vs 3` (`df = 4`, two-sample `t`), exact `MDE80` is **3.071 SD** at `alpha = 0.05` and **19.584 SD** at `alpha = 0.05 / 1,239`.

| Cell type | `sdd6` cand. DMRs | `sdd6` FDR `< 0.05` (`min FDR`) | `sdd6` hyper `%` | `Fig 5F` ratio (`sdval`) | Published `p` (BH vs 50%) | Exact vs `sdd6` bg (2-sided `p` / BH) | `S. Fig 3` PASC cCRE OR (`Fisher p`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `CD4 T` | 1,239 | 0 (`1.0000`) | 71.51% | **14 / 16** (87.5%) | 0.02509 | **0.2652** (1-sided 0.1235 / **1.0000**) | 0.482 (`3.62e-25`, depleted) |
| `Monocyte` | 3,035 | 0 (`0.6020`) | 63.43% | **9 / 12** (75.0%)* | 0.42020 | 0.5540 (1.0000) | 0.774 (`6.06e-11`, depleted) |
| `NK` | 1,149 | 0 (`0.5079`) | 56.22% | **5 / 7** (71.4%)* | 0.67970 | 0.4781 (1.0000) | 1.187 (`5.28e-03`, emp 0.708) |
| `Granulocyte` | 2,258 | **1** (`0.0459`) | 69.80% | 11 / 16 (68.8%) | 0.42020 | 1.0000 (1.0000) | 0.363 (`1.07e-72`, depleted) |
| `CD8 T` | 734 | 0 (`1.0000`) | 45.91% | 7 / 14 (50.0%) | 1.00000 | 0.7940 (1.0000) | 0.690 (`5.83e-06`, depleted) |
| `B cell` | 1,144 | 0 (`0.9998`) | 38.99% | 3 / 7 (42.9%) | 1.00000 | 1.0000 (1.0000) | 1.155 (`1.84e-02`, emp 0.773) |

*\*Results prose prints `9/16` (Monocytes) and `5/16` (NK) instead of `sdval.xlsx`'s tested denominators `9/12` and `5/7`. Across all 6 lineages, `Figure 5F` hypermethylation correlates `r = 0.9158` (`p = 0.0103`, Spearman `rho = 0.8286`, `p = 0.0416`) with `sdd6` genome-wide hypermethylation. Across all 5 immune subsets in `sdd8.xlsx`, 0 of 4,672 regions pass FDR `< 0.05` (`Neutrophil` 0/2,364 min 0.0529; `Eosinophil` 0/76 min 0.9349; `CD4 memory` 0/1,921 min 1.0000; `CD4 naive` 0/267 min 0.9288; `CD4 Treg` 0/44 min 0.9560). In `sdd7.xlsx` (`Surviving Length Bias`), 0 GO terms pass `emp_fdr_length_matched < 0.05` (all 30 listed terms lie at `0.1833–0.1955` in `NK`; 0 in `CD4 T`).*
