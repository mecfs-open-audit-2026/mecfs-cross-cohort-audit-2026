# Maya, Unger, Lin & Rajeevan / CDC (2026): Complement pQTLs in ME/CFS Audit

Paper: Jessica Maya, Elizabeth R. Unger, Jin-Mann S. Lin, and Mangalathu S. Rajeevan, *International Journal of Molecular Sciences* (Feb 5, 2026; vol. 27, issue 3, 1574), [DOI 10.3390/ijms27031574](https://doi.org/10.3390/ijms27031574) (`PMC12898610`, PMID 41683992).  
Public data: `PMC12898610` XML and MDPI supplementary workbook (`Supplementary_Tables_IJMS_Complement.xlsx`, Sheets `S2–S11`, `S13`). Optional external check (`--decodeme-dir`) tests DecodeME summary statistics (15,579 cases / 259,909 controls).  
Research use only; not clinical advice.

**Verdict:** **Not supported** — outside the known `C5 rs17611` positive control on `C5a`, 0 of 82,314 protein quantitative trait locus (pQTL) tests and 0 of 16 Table 3 variants pass adjustment; Figure 4's `C3` slope (R² = 0.859) arises from same-cohort case-control coupling (0.031 in DecodeME), 0 of 11 complement variants replicate, UK Biobank overlap sits below chance, and Table 4 diagnostic curves are unvalidated in-sample screens.

## Summary

Maya and colleagues at the Centers for Disease Control and Prevention (CDC) tested 9,146 immune-chip single-nucleotide polymorphisms (SNPs) against ten circulating complement traits in 50 myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) patients and 121 non-fatigued controls (NF, N = 171), reporting complement risk alleles driving `C3` and `Bb` imbalance, UK Biobank (UKB) overlap, and stratified diagnostic accuracy above 0.80. Outside the known `C5` positive control on `C5a`, nominal hits across all 91,460 supplementary tests match chance and zero pass adjustment. Because `C3` is elevated in cases and pQTL models omitted disease status in the same 171 people, case-control allele gaps mathematically induce Figure 4B's slope even under zero genetic effect (R² = 0.869); using independent DecodeME odds ratios (ORs) drops Figure 4B–4D R² to 0.005–0.031 and replicates 0 of 11 complement-cascade variants.

## Main findings

| Check (`PMC12898610`, `S2–S11`, `S13`, optional DecodeME) | Paper reported | Public-file audit |
|---|---|---|
| Full pQTL scan (10 traits × 9,146 SNPs = 91,460 tests) | Complement pQTL regulation (Table 3: 16 SNPs) | Nominal counts match chance (4,661 p < 0.05 vs 4,573.0 null; 914 p < 0.01 vs 914.6 null); 0 of 82,314 non-`C5a` tests and 0 of 16 Table 3 SNPs pass Bonferroni or 5% Benjamini–Hochberg false-discovery rate (BH-FDR; smallest Table 3 within-trait q = 0.353, study-wide q = 0.609) |
| Figure 4B–4D coupling & DecodeME (`--decodeme-dir`) | R² = 0.859 (4B `C3`), 0.328 (4C `Bb`), 0.965 (4D `Bb` comp) | Null coupling (zero genetic effect) matches 26 of 27 `C3` signs (r = +0.932, R² = 0.869, p = 1.61e-12); in DecodeME, R² drops to 0.031 (4B, p = 0.389), 0.024 (4C, p = 0.424), and 0.0052 (4D, p = 0.908) |
| Direct DecodeME lookup of Table 3 (`--decodeme-dir`) | 11 complement & 5 non-complement risk variants | 16 of 16 matched: 7 of 16 share direction (binomial p = 0.804); 0 of 11 complement variants replicate (`C2`, `CFB`, `MASP1`, `SERPINA5` null p = 0.25–0.82; all 5 `CFH` opposite, p = 0.010–0.033); non-complement `GRK4 rs1801058` shows OR = 1.044 (p = 9.51e-4, null `C3` pQTL q = 0.946) |
| Table 5 UKB overlap & direction | 6 fatigue SNPs with *"consistent"* directions | Top-50 per trait × 4 UKB endpoints yields 1,640–1,748 lookups (16.4–17.5 expected at p <= 0.01 vs 6 observed across 5 independent loci); `CFH rs800292` UKB OR = 0.754 (p = 0.010) is protective, opposite to Table 3; 0 of 6 replicate in claimed risk direction in DecodeME |
| Table 4 & Fig 5A receiver operating characteristic (ROC) | Stratified `C3` (area under curve, AUC = 0.84) & C-reactive protein (`CRP`, 0.85) | In-sample screening (AUC > 0.75) with no cross-validation; in `CFShet` (n = 26) vs `NFhet` (n = 45), the sex distribution differs between the strata (p < 0.05) alongside a +3.11 kg/m² body mass index (BMI) gap; Fig 5A prints sex counts for `NFhet` summing to 50 rather than 45 |

## What holds up and limits

The known `C5 rs17611` to `C5a` positive control (p = 1.61e-27, plus seven chr9 linkage disequilibrium proxies) and Table 1's BMI–complement correlations (`C3` adjusted R² = 0.269, p = 2.7e-13) reproduce cleanly. The authors also disclose the small ME/CFS sample (50), limited diversity, cross-sectional design, and subgroup demographic imbalances, and explicitly recommend testing DecodeME. Non-complement `GRK4 rs1801058` shows nominal same-direction signal in DecodeME (OR = 1.044, p = 9.51e-4), though its `C3` pQTL is null (q = 0.946). At 80% power (two-sided alpha = 0.05), 50 versus 121 detects 0.474 standard deviations (SD) nominally (0.621 Bonferroni-10), and 26 versus 45 detects 0.700 SD; smaller or non-genetic complement effects remain open.

## Questions for the authors

1. Do the Figure 4B–4D correlations persist when disease status is added as a covariate to the `C3` and `Bb` pQTL regressions in Section 4.3.6?
2. Why do none of Table 3's 11 complement-cascade variants replicate in DecodeME (with all five `CFH` variants opposite), and how does `CFH rs800292`'s protective UKB OR (0.754) fit Section 2.7's statement of consistent directions?
3. What is the cross-validated area under the curve (AUC) of Table 4's `C3` and `CRP` models separating sex and BMI from protein levels, and which version is right for Figure 5A's `NFhet` sex counts (summing to 50 vs n = 45)?
4. Could the de-identified complement, genotype, and covariate dataset be shared under controlled access?

## Reproduce

Default live mode runs cold in about 2 seconds (~186 MiB peak memory), downloading `PMC12898610` XML and the MDPI workbook live. Passing `--decodeme-dir` adds DecodeME replication (~3 seconds, ~554 MiB peak memory). Zero small subgroup counts, minor-homozygote counts, or raw IDs are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python maya-2026-ijms-cdc-complement-pqtl/reproduce.py
# Optional flags: --cache-dir /path/to/cache --decodeme-dir /path/to/sumstats
```
