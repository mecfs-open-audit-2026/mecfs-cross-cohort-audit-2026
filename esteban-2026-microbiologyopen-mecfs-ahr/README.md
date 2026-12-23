# Esteban et al. (2026): Gut Microbiota Tryptophan Metabolism & Aryl-Hydrocarbon Receptor Agonists in ME/CFS Audit

Paper: David J. Esteban, Brynn Conrad, Autumn Cullinan, Sharon Luong, Jason Albaum, and Victoria Wilk, *MicrobiologyOpen* (Jun 22, 2026; vol. 15, issue 3, e70333), [DOI 10.1002/mbo3.70333](https://doi.org/10.1002/mbo3.70333) (`PMC13284739`, PMID 42325052; SRA `PRJNA1332076`).  
Public data: `PMC13284739` XML (Table 1 and full text). Figshare (`10.6084/m9.figshare.30278434`) and Wiley/PMC supplementary files (`Tables A1–A7`) returned HTTP 403 and were not bypassed.  
Research use only; not clinical advice.

**Verdict:** **Partial** — for the aryl-hydrocarbon receptor (AhR) and tryptophan-subcommunity findings, all 3 primary ME/CFS-versus-control AhR assays are null and uncultured stool showed no activity, the post-hoc neurocognitive grouping nests diagnosis inside symptomatic participants, 8 F-tests mismatch exact p-values (including a 10-fold decimal shift), Table 1 prints row-sum sex percentages, and storage time shifts diversity (raw files are gated and untested here).

## Summary

Esteban and colleagues examined stool 16S microbiota, tryptophan metabolites, and aryl-hydrocarbon receptor (AhR) agonist activity in 32 myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) participants and 35 controls (67 enrolled; 61 sequenced), reporting higher AhR activation with neurocognitive symptoms and an altered tryptophan-correlated subcommunity. Primary ME/CFS-versus-control AhR comparisons are null across all 3 assays (luciferase p = 0.42; Caco-2 quantitative polymerase chain reaction, qPCR, `AHRR` p = 0.43; `CYP1A1` p = 0.34), and native stool showed zero detectable activity until cultured aerobically for 24 hours in 1% glucose plus 1 mM tryptophan. Because nearly all or all ME/CFS participants fell into the post-hoc neurocognitive subgroup, diagnosis nests inside that indicator: models adjusting for diagnosis estimate the neurocognitive effect almost entirely within controls (10 vs 17 in luciferase; 9 vs 16 in qPCR), where stool metabolomics had 0 adjusted hits and microbiome diversity was null. Independently, 8 F-tests mismatch exact p-values (including a 10-fold shift on `F(9, 44) = 3.161`: exact p = 0.00501 printed 0.0005), Table 1 prints row-sum sex percentages (47.8% + 52.2% = 100.0%), and unpreserved stool storage time shifts diversity.

## Main findings

| Check (`PMC13284739` XML; Figshare/Wiley HTTP 403) | Paper reported | Public-file audit |
|---|---|---|
| Primary AhR & ex vivo culture | Higher AhR activation with neurocognitive symptoms | All 3 primary ME/CFS-vs-control AhR tests are null (p = 0.42, 0.43, 0.34); zero native-stool activity (signal requires 24 h aerobic culture in 1% glucose + 1 mM tryptophan); post-hoc neurocognitive grouping structurally nests diagnosis inside symptomatic participants (0 FDR stool metabolites; null microbiome shift) |
| Statcheck of F-tests (8 discrepancies) | `Trp-sub Shannon F(9, 44) = 3.161, p = 0.0005`; AhR `F(3, 46/42)`; `betadisper F(1, 61)` | Exact 10× decimal shift on `Trp-sub Shannon` (exact p = 0.00501 vs 0.0005); 5 AhR tests print model `df1 = 3` beside 1-df p-values; `CYP1A1` neurocog prints `df2 = 44` vs 42; impossible `F(1, 61)` for 61 sequenced samples (`df2 = 59`); dead-cell exact p = 0.313 vs 0.27 |
| Table 1 arithmetic (32 vs 35) | `Female (%)`: 47.8% ME/CFS, 52.2% Control (p = 0.749); race & ethnicity | 47.8% + 52.2% = 100.0% are row percentages across groups (impossible as within-group integers for 32 or 35; cohort split is 32/67 = 47.8%, 35/67 = 52.2%); Control race rows divide by 37 rather than 35; ME/CFS Non-Hispanic (79.4%) divides by 34 (27 of 34) |
| Circular amplicon sequence variant (ASV) selection & storage time | 373 tryptophan-correlated ASVs; unpreserved 48 h shipping | Picks 7 metabolites by uncorrected case–control `p < 0.05`, selects 373 correlated ASVs, then tests case–control separation on the same sample; Methods states `>= 0.01%` vs Fig 4 `>= 0.1%`, and 65 vs 67 detected metabolites; unpreserved storage time shifts Shannon and all 4 beta-diversity metrics (p = 0.003–0.016) |

## What holds up and limits

The authors candidly report null primary AhR results (*"AHR activation did not differ between people with ME/CFS and controls"*) and disclose self-reported diagnosis without physician evaluation, unadjusted diet and medications, and unpreserved stool shipping (*"storage time had an effect on the community"*). Twelve other printed microbiome and metabolomics F-tests verify cleanly. Because Figshare (`10.6084/m9.figshare.30278434`) and Wiley/PMC tables returned HTTP 403 and were not bypassed, raw microbiome and metabolomics files remain untested. At 80% power (two-sided alpha = 0.05), minimum detectable effects (MDE80) are 0.696 standard deviations (SD) for 32 vs 35 enrolled, 0.811 SD (23 vs 27) and 0.848 SD (21 vs 25) for AhR assays, and 1.162 SD for within-control neurocognitive tests (10 vs 17).

## Questions for the authors

1. Because nearly all or all ME/CFS participants fell in the neurocognitive subgroup, does the AhR neurocognitive difference reflect controls alone, and does it persist without supplemental glucose and tryptophan culture?
2. Could the 10-fold p-value shift on `Trp-sub Shannon` (0.00501 vs 0.0005), the `df1 = 3` versus 1-df AhR labels, `F(1, 61)`, and Table 1's sex row percentages (47.8% vs 52.2%) and denominators be clarified?
3. Do tryptophan-subcommunity differences persist under nested cross-validation avoiding in-sample ASV selection, and could the de-identified Figshare dataset and supplementary tables be shared under controlled access?

## Reproduce

Runs cold in about 11 seconds (~207 MiB peak resident set size, RSS), downloading `PMC13284739` XML live and logging Figshare HTTP 403 without bypassing. Zero Table 1 small cells (`< 5`), `0/N` subgroup counts, or individual illness-duration ranges are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python esteban-2026-microbiologyopen-mecfs-ahr/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
