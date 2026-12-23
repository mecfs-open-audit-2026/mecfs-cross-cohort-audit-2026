# Gardella, De Vlaminck, Hanson et al. (2025): ME/CFS Plasma Cell-Free RNA Classifier Audit

Paper: Anne E. Gardella, Daniel Eweis-LaBolle, Conor J. Loy, Emma D. Belcher, Joan S. Lenz, Carl J. Franconi, Sally Y. Scofield, Andrew Grimson, Maureen R. Hanson, and Iwijn De Vlaminck, *Proceedings of the National Academy of Sciences of the United States of America* (Aug 19, 2025; vol. 122, issue 33, e2507345122), [DOI 10.1073/pnas.2507345122](https://doi.org/10.1073/pnas.2507345122) (`PMC12377778`, PMID 40789036; GEO `GSE293840`).  
Public data: NCBI GEO `GSE293840` (series matrix and raw count matrix; N = 168: 93 ME/CFS, 75 sedentary healthy controls), authors' public GitHub repository (`aegardella/cfRNA_MECFS`), and `PMC12377778` XML.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — the Abstract's 0.81 score comes from the single best split of 100 (mean 0.625), site and batch alone reach 0.656 without RNA, Leave-One-Site-Out sits at chance (0.48–0.52), and adjusted differential expression leaves 0 of 12,658 genes.

## Summary

Gardella, De Vlaminck, Hanson, and colleagues profiled plasma cell-free RNA (cfRNA) in 93 ME/CFS patients and 75 sedentary controls across Ithaca, New York City, and Los Angeles, reporting a blood classifier with 0.81 classification score (area under the receiver operating characteristic curve) and 77% accuracy alongside 743 differentially expressed genes. Inspecting the authors' deposited 1,500-model grid (`ml_outputs_all.tsv`) shows `GLMNETLasso` averages 0.625 test score (median 0.626, SD 0.068) and 58.8% accuracy (vs 55.4% majority baseline) across 100 splits, while the Abstract's 0.810 score and 76.7% accuracy come from the single highest split (`seed_22_all`, +0.185 / +2.73 SD above the mean; highest 100-split mean across all 15 models is 0.650). Diagnosis is strongly linked to collection site (Los Angeles 82.1% vs Ithaca 47.2% cases, p = 0.0036), sequencing batch within Ithaca (p = 0.014), and library-prep date (p = 4.14e-6), so site and batch alone — with zero RNA — score 0.656 mean (max 0.825). Strict Leave-One-Site-Out validation sits near chance (0.482–0.520 macro mean, 0.420–0.492 pooled), and adjusting differential expression for site and batch cuts 5,088 unadjusted hits to 0 of 12,658 genes at a 5% false-discovery rate (FDR), while two immune cell-type signals remain under pool-level adjustment.

## Main findings

| Check (`GSE293840` & `aegardella/cfRNA_MECFS`) | Paper reported | Public-file audit |
|---|---|---|
| Headline classifier (`ml_outputs_all.tsv`, 100 splits) | Abstract: 0.81 AUROC, 77% accuracy (Figure 2D also plots mean bars) | `GLMNETLasso` 100-split mean test AUROC = 0.625 (median 0.626, SD 0.068), accuracy 58.8% (baseline 55.4%); `seed_22_all` (0.810, 76.7%) is the single best split (+2.73 SD; `val` row 0.621); best mean across 15 models is 0.650; independent 100× 70/30 CV replicates (L1 0.594, L2 0.614, RF 0.615; max 0.745–0.786) |
| Experimental confounding vs RNA-free models | Multi-site cohort across 3 GEO batches and 20 library-prep dates | Site × Diagnosis p = 0.0036, Site × Batch p = 3.51e-7 (batch 2024.06.28 holds only Ithaca samples), Ithaca Batch × Diagnosis p = 0.014, prep-date × Diagnosis p = 4.14e-6; `Site + Batch` alone (zero RNA) reaches 0.656 mean AUROC (max 0.825), and adding sex plus technical proxies reaches 0.687 (max 0.831) |
| Strict Leave-One-Site-Out (LOSO) CV | Random train/test splits mixing all three sites | Macro-mean AUROC sits at chance across all four learners: L1 0.507 (pooled 0.420), L2 0.520 (0.453), SVM 0.482 (0.492), RF 0.511 (0.428); per-site z-scoring yields 0.526–0.531 |
| Differential expression & cross-site concordance | 743 DEGs (`padj < 0.05`, `|log2FC| > 0.5`) from unadjusted DESeq2 | Unadjusted OLS (r = 0.931 vs author DESeq2) drops from 5,088 to 0 of 12,658 genes at 5% FDR after `Site + Batch` (min q = 0.085) or `Site + Batch + Sex + LibSize` (min q = 0.095; 0 of 436 tested author DEGs); Ithaca vs Los Angeles fold changes invert (r = -0.431, 32.4% sign match), while Ithaca vs NYC agrees (r = +0.493 on author DEGs) |

## What holds up and limits

The authors deserve credit for depositing raw counts on GEO (`GSE293840`), posting all 1,500 cross-validation outputs and deconvolution tables on GitHub, plotting mean bars beside top-seed dots in Figure 2D, recruiting sedentary VO2-peak-matched controls, and reporting an honest null viral metagenomics result. In BayesPrism deconvolution across 28 cell types, two of six reported populations — plasmacytoid dendritic cells (p = 0.00021, q = 0.0060) and Monocytes-3 (p = 0.0019, q = 0.027) — survive 5% FDR after adjusting for site, three sequencing pools, sex, and library size, though 0 of 28 pass if also controlling for all 20 wet-lab library-prep dates (min q = 0.068). At 93 versus 75 participants, two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 0.44 standard deviations (SD) nominally and 0.73 SD under Bonferroni adjustment across 12,658 genes, leaving modest cross-site cfRNA differences open.

## Questions for the authors

1. Because `GLMNETLasso` averages 0.625 test AUROC (58.8% accuracy) across all 100 splits while `seed_22_all` (0.810) is the single highest split, does classification exceed chance under Leave-One-Site-Out validation?
2. Since `Site + Batch` alone reaches 0.656 mean AUROC without RNA and adjusted differential expression leaves 0 of 12,658 genes at 5% FDR, what drives the transcriptome-wide inversion between Ithaca and Los Angeles (r = -0.431)?
3. Do the plasmacytoid dendritic cell and Monocytes-3 signals replicate when cases and controls are balanced within the same library-prep dates and recruitment sites?
4. Could the clinical-covariate table used for VO2-peak sedentary matching be shared under controlled access?

## Reproduce

Runs cold in about 55 seconds (~524 MiB peak memory), downloading `PMC12377778` XML, NCBI GEO `GSE293840`, and the authors' public GitHub tables live. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python gardella-2025-pnas-cfrna-classifier/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
