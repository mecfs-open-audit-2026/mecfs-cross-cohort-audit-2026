# Giménez-Orenga, Oltra et al. (2025): HERV Microarray Classifier & Co-Diagnosis Audit

Paper: Karen Giménez-Orenga, Eva Martín-Martínez, Lubov Nathanson, and Elisa Oltra, *eLife* (May 8, 2025; vol. 14, RP104441), [DOI 10.7554/eLife.104441](https://doi.org/10.7554/eLife.104441) (`PMC12061480`, PMID 40338225; GEO `GSE269047`).  
Public data: `PMC12061480` XML and eLife Supplementary File 1 (`elife-104441-supp1-v1.xlsx`, Sheets `A`, `C`, `F`, `H`). Raw microarray files are on `GSE269047`, while updated bioMérieux HERV-V3 probe annotations are restricted under a material transfer agreement (an earlier 2016 `GPL22462` file is public).  
Research use only; not clinical advice.

**Verdict:** **Partial** — the claimed "perfect participant assignment" into four groups and "novel nosologic entity" for co-diagnosis are unsupported because circular selection yields 100% clustering on pure noise, though real ME/CFS probeset differences do pass 5% false-discovery adjustment.

## Summary

Giménez-Orenga and colleagues profiled peripheral blood mononuclear cells from 43 women (9 healthy controls, 8 ME/CFS, 10 fibromyalgia, and 16 co-diagnosed) on custom Affymetrix HERV-V3 microarrays (1,397,352 probesets, including 1,290,800 human endogenous retrovirus probesets). They reported that clustering 502 differentially expressed HERV probesets yielded *"perfect participant assignment into four distinct groups"* and defined co-diagnosis as a *"novel nosologic entity."* Auditing Supplementary File 1 shows that 75.0% of Sheet C rows (441 of 588 rows; 364 of 497 unique probesets, versus 502 cited in text) fail a standard 5% Benjamini–Hochberg false-discovery rate (FDR) and pass only a relaxed 10% threshold. Co-diagnosed patients show just 1 HERV probeset at 5% FDR versus controls (3 at 10%) and 0 versus fibromyalgia (1 at 10%). Running the paper's pre-selection and clustering workflow on pure independent Gaussian noise (N = 43 across 350,000 noise variables) reproduces 100.0% clustering purity and Adjusted Rand Index (ARI) = 1.000 in every replicate.

## Main findings

| Check (`PMC12061480` XML & `elife-104441-supp1.xlsx`) | Paper reported | Public-file audit |
|---|---|---|
| 5% vs 10% FDR in Sheet C (DE HERVs) | 502 probesets / 489 HERVs at FDR < 0.10 and `|log2FC| > 1` | Sheet C lists 588 rows across 497 unique probesets; 75.0% of rows (441/588) and 73.2% of probesets (364/497) fail 5% FDR (`adj.P.Val >= 0.05`); 133 unique HERV probesets pass 5% FDR |
| "Novel nosologic entity" (co-diagnosis, n = 16) | Co-diagnosed group defined as a distinct nosologic entity | Co-diagnosed vs controls has only 1 HERV at 5% FDR (3 at 10%, min q = 0.033) and 1 host gene at 5% FDR; co-diagnosed vs fibromyalgia has 0 HERVs at 5% FDR (1 at 10%, q = 0.060) |
| Circular clustering ("double dipping") on pure noise | *"Perfect participant assignment into four distinct groups"* on selected HERVs | In pure Gaussian noise (N = 43 [9/8/10/16], p = 350,000 and 1,300,000), selecting top probesets by ANOVA, pairwise min-p, or exact Sheet C contrast quotas yields 100.0% purity and ARI = 1.000 in 100% of replicates under both Ward and `pheatmap` (Pearson + complete) |
| ME/CFS signal that does pass 5% FDR & technical verification | ME/CFS separates from controls and fibromyalgia; RT-qPCR verification of 7 targets | `GSE269047` is not pure white noise: 133 HERV probesets (60 `ME vs C`, 67 `ME vs FM`, min q = 0.0059) and 402 host-gene probesets (min q = 0.0005) pass 5% FDR across the full array; 7 HERVs were technically verified by RT-qPCR on the same cohort RNA (n = 37) |

## What holds up and limits

Two core pieces of the study hold up and keep this audit scoped strictly to `Partial`. First, unlike pure random noise (which yields zero 5% FDR hits across 1.3 million probes), the array data do contain 133 HERV probesets and 402 host-gene probesets passing 5% FDR across ~1.39 million tests, concentrated in ME/CFS versus controls (60 HERVs, 194 host genes) and ME/CFS versus fibromyalgia (67 HERVs, 178 host genes). Second, the authors technically verified seven HERV targets by RT-qPCR on the same cohort RNA (n = 37) — confirming assay measurement, though not independent cohort replication. The authors also candidly noted the small sample size (requiring external validation) and acknowledged that bulk blood mononuclear cells cannot separate HERV activation from shifts in immune cell-type proportions. Because updated bioMérieux probe annotations are restricted under a material transfer agreement, independent full-array re-mapping from raw `GSE269047` files requires those mappings. With 8 ME/CFS patients versus 9 controls, the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 1.46 standard deviations (SD) nominally (1.22 SD for 16 co-diagnosed versus 9 controls), and splitting the 8 ME/CFS patients into two post-hoc subgroups cannot be interpreted reliably at this sample size.

## Questions for the authors

1. What is the four-group classification accuracy when HERV probeset selection is nested strictly inside cross-validation folds so held-out participants never influence feature selection?
2. Given that co-diagnosed patients differ from controls by 1 HERV at 5% FDR and from fibromyalgia by 0 HERVs at 5% FDR, what evidence beyond circular clustering separates co-diagnosis as a distinct nosologic entity?
3. Why does the main text cite 502 differentially expressed probesets whereas Sheet C contains 497 unique probesets across 588 rows?
4. Could the exact bioMérieux probeset-to-locus annotation table and analysis scripts used for `GSE269047` be shared under controlled access?

## Reproduce

Runs cold in about 3 seconds (~267 MiB peak memory), downloading `PMC12061480` XML and `elife-104441-supp1-v1.xlsx` live and running 5 fixed-seed null replicates at 350,000 features (pass `--reps 20 --p-total 1300000` for the full 30-replicate sweep in [DETAILS.md](DETAILS.md)). No small counts or range ends are printed.

```bash
OMP_NUM_THREADS=1 python gimenez-orenga-2025-elife-herv-classifier/reproduce.py
# Optional flags: --cache-dir /path/to/cache --reps 20 --p-total 1300000
```
