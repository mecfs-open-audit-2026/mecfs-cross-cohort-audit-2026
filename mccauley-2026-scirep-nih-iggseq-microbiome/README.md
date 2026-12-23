# McCauley, Vizioli, Nath, Walitt & Barb / NIH (2026): Gut Microbiota IgG-Seq Functional Enrichment Audit

Paper: Kathryn E. McCauley, Carlotta Vizioli, Ayaan Ahmed, Shreni Mistry, Andrew S. Burns, Mariam Quiñones, Avindra Nath, Brian Walitt, and Jennifer J. Barb, *Scientific Reports* (Aug 19, 2026; vol. 16, 39398), [DOI 10.1038/s41598-026-64807-y](https://doi.org/10.1038/s41598-026-64807-y) (`PMC13796053`, PMID 43116692; registry `NCT02669212`).  
Public data: `PMC13796053` XML, the authors' public GitHub repository (`niaid/pi-mecfs-iggseq`), and Springer supplementary workbook (`41598_2026_64807_MOESM2_ESM.xlsx`).  
Research use only; not clinical advice.

**Verdict:** **Not supported** — for the claim of functional pathway and gene enrichment in immunoglobulin-G-targeted gut bacteria, the published script computes normalized relative abundances then subsets raw unnormalized counts instead, turning a 24.1% lower IgG-negative read depth in patients into 169 pathway and 965 gene hits that all drop to 0 across 11 standard normalizations (amplicon sequence variants already have 0 adjusted hits).

## Summary

McCauley and colleagues at the National Institutes of Health (NIH) applied immunoglobulin-G sequencing (IgG-Seq) and Phylogenetic Investigation of Communities by Reconstruction of Unobserved States 2 (PICRUSt2) to stool from 16 post-infectious myalgic encephalomyelitis/chronic fatigue syndrome (PI-ME/CFS) patients and 19 healthy volunteers (35 paired participants), reporting 169 enriched metabolic pathways and 965 enriched Kyoto Encyclopedia of Genes and Genomes orthologs (KOs) in patients. Inspecting the authors' public analysis script (`figs_tables/Figure3_SuppTable3_4_code.R`) shows why those numbers appear. For pathways, line 33 computes relative abundances (`mymat_relabund`), yet line 39 subsets the raw unnormalized matrix (`mymat`) instead; for KOs, line 125 comments out `#mymat_relabund` and also runs on raw unnormalized counts. Because patient IgG-negative libraries had 24.1% fewer raw sequencing reads than controls (65,076 versus 85,767, p = 0.00059) while IgG-positive depth was balanced (p = 0.78), raw log ratios shifted uniformly upward by +0.33 in patients — matching the published median pathway beta (+0.334) and KO beta (+0.322) to three decimals. Across all 11 standard normalizations and depth adjustments, patient-enriched hits drop from 169 to 0 pathways and from 965 to 0 KOs.

## Main findings

| Check (`niaid/pi-mecfs-iggseq` & `MOESM2_ESM.xlsx`) | Paper reported | Public-file audit |
|---|---|---|
| Published script (`Figure3_SuppTable3_4_code.R`) | Relative-abundance IgG-Seq enrichment | Line 33 creates `mymat_relabund` then line 39 subsets raw `mymat`; line 125 comments out `#mymat_relabund`; reproduces all 365 pathways (`max |Δβ| = 6.0e-15`) and 4,526 KOs (`6.2e-15`) in `MOESM2_ESM.xlsx` |
| Raw library sequencing depth (35 paired participants) | Libraries pooled at equimolar concentrations | IgG-positive reads balanced (82,093 vs 81,112, p = 0.78); patient IgG-negative reads 24.1% lower (65,076 vs 85,767, p = 0.00059), shifting `ln(Total_Pos/Total_Neg)` by +0.335 (pathways, p = 0.0012) and +0.324 (KOs, p = 0.0016) |
| All 11 normalizations & depth adjustments | 169 PI-ME/CFS pathways & 965 PI-ME/CFS KOs (`q < 0.05`) | Pathways drop from 169 to 0 across all 11 methods (smallest Benjamini–Hochberg false-discovery rate, BH-FDR, q = 0.066–0.733); PI-ME/CFS KOs drop from 965 to 0 across all 11 (only 1 control-enriched KO, `K21307`, survives under counts-per-million plus 1, q = 0.011) |
| Amplicon sequence variants (`SuppTable1`) & methods | 20 nominally significant amplicon sequence variants (ASVs); Bray–Curtis/UniFrac; Wilcoxon test | 0 of 268 ASVs pass 5% BH-FDR (min q = 0.255; 20 of 268 nominal p < 0.05, binomial p = 0.050); `Figure2_SuppTable1_code.R` filters `n() > 10` (11+ present) vs Methods' *"more than 10 missing"* (64 ASVs); code runs Canberra and `t_test` |

## What holds up and limits

The authors deserve clear credit for releasing full code and processed matrices on GitHub, which made exact verification possible. They also state candidly that ASV IgG-score tests were exploratory without multiple-testing correction (*"false positives in these findings are possible"*), that PICRUSt2 *"does not reflect true function of the microbiota under study"*, and that dietary fiber and medication differences were not adjusted. Because Methods specifies equimolar library pooling prior to sequencing and total serum IgG did not differ between groups (p = 0.89), lower IgG-negative read counts reflect technical sequencing depth rather than biology. With 16 patients versus 19 controls, the minimum detectable effect at 80% power (MDE80, two-sided alpha = 0.05) is 0.979 standard deviations (SD) nominally and 1.775 SD with Bonferroni adjustment across 365 pathways, so smaller biological differences remain open.

## Questions for the authors

1. Were lines 39 and 125 in `Figure3_SuppTable3_4_code.R` intended to index `mymat_relabund` rather than raw `mymat`, and do any PI-ME/CFS pathway or KO enrichments remain after correcting for sequencing depth?
2. Why did patient IgG-negative libraries average 24.1% fewer raw reads despite equimolar pooling, and how do the ASV results change when filtering by *"more than 10 missing samples"* (at least 25 present) rather than `filter(n() > 10)`?
3. Can the Methods text and supplementary legends be aligned with the posted scripts regarding Canberra versus Bray–Curtis/UniFrac distances and `t_test` versus Wilcoxon tests?

## Reproduce

Runs cold in about 30–35 seconds (~288 MiB peak resident set size, RSS), downloading `PMC13796053` XML, the GitHub analysis scripts and matrices, and Springer `MOESM2_ESM.xlsx` live. Participant metadata files are not downloaded, and zero raw participant identifiers or small demographic cells are printed. Full sensitivity tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python mccauley-2026-scirep-nih-iggseq-microbiome/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
