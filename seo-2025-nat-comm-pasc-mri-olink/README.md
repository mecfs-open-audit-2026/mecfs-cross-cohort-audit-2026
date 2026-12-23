# Seo, Choi et al. (2025): Brain MRI and Olink Serum Proteomics in Cognitive Long COVID Audit

Paper: Seo, Choi, Jeong, Bang, Lee, Jang et al. (senior author Kim), *Nature Communications* (Nov 26, 2025; Vol. 16, `10552`), [DOI 10.1038/s41467-025-65597-z](https://doi.org/10.1038/s41467-025-65597-z) (`PMC12658107`, PMID `41298414`).  
Public data: Springer Nature Source Data [`41467_2025_65597_MOESM4_ESM.xlsx`](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-65597-z/MediaObjects/41467_2025_65597_MOESM4_ESM.xlsx) (2,878 Olink protein comparisons), `PMC12658107` Tables 1–6, and reviewed human UniProt annotations.  
Research use only; not clinical advice.

**Verdict:** Confounded (Olink intracellular/RBC depletion, unmatched Validation age/diabetes gap, in-sample LASSO, and table discrepancies; matched MRI null) — the 43 downregulated blood proteins interpreted as brain neurodegeneration carry 0 of 42 UniProt secretion signal peptides (vs 47.3% background, p = 2.36e-12), are 90.5% strictly intracellular, and are strongly enriched for red-cell/heme enzymes (12 of 44 hits, p = 4.16e-17, plus 10 of 11 out-of-list red-cell enzymes shifting down); matched exploration MRI (`Table 4`, n = 82) shows 0 of 39 `Cog-PASC vs NS-PASC` differences and 0 of 4 Simoa hits; unmatched Validation (`Tables 5–6`, n = 109) spans a 20.5-year age gap, a 4-year education gap, a 34.9-percentage-point sex shift, and a higher unadjusted diabetes rate while printing uncorrected omnibus p-values as false-discovery-adjusted; the 0.889 LASSO model was evaluated in-sample; and Tables 3–6 carry verbatim copy-paste and row-shift errors.

## Summary

Seo et al. compared adults with cognitive Long COVID (`Cog-PASC`) against patients with other Long COVID symptoms (`Other-PASC`) and symptom-free controls (`NS-PASC`) using brain MRI, four blood nerve-injury tests, and a 3,072-protein blood panel, reporting a neurodegenerative signature and a three-protein diagnostic model scoring 0.889. Re-checking the open Source Data and published tables shows that the 43 depleted blood proteins are overwhelmingly intracellular and red-blood-cell enzymes rather than secreted brain proteins, reflecting a broad downward shift in the 28 `Cog-PASC` samples whose exact cause is not recorded without sample-level quality records. When age, sex, and education are matched (`Table 4`), none of the 39 brain-scan measures differs between `Cog-PASC` and symptom-free controls and none survives false-discovery adjustment. The validation cohort was left unmatched across large age, education, sex, and diabetes gaps, its table mislabels uncorrected p-values as false-discovery-adjusted, and four published tables contain copy-paste or row-shift errors.

## Main findings

Among the 2,845 Olink proteins mapped to reviewed human UniProt entries, 47.3% carry a classical secretion signal peptide and 41.4% are strictly intracellular. In contrast, 0 of 42 mapped downregulated hits in `Cog-PASC vs NS-PASC` carry a signal peptide (p = 2.36e-12), 0 of 42 carry a transmembrane domain (p = 1.92e-6), and 38 of 42 (90.5%, odds ratio 13.88, p = 2.85e-11) are strictly intracellular (`BOLA2_BOLA2B` is also cytosolic; only the lone upregulated hit `CASQ2` has a signal peptide). Twelve of 44 hits match a 23-gene canonical red-cell and heme panel (`OR = 95.62, p = 4.16e-17`), and 10 of the 11 remaining out-of-list red-cell/heme proteins also shift downward in `Cog-PASC` versus both `NS-PASC` (6 at p < 0.05) and `Other-PASC`. Across the panel, 98.5% of proteins at p < 0.01 shift down versus `NS-PASC` and 100.0% versus `Other-PASC` (proteome-wide r = 0.802), while `Other-PASC vs NS-PASC` has 0 of 43 hits nominally (min p = 0.080).

| Audit check (`MOESM4_ESM.xlsx`, `PMC12658107` Tables 2–6, UniProt) | Observed result | Context |
|---|---|---|
| Downregulated DEPs with signal peptide / strictly intracellular | **0 / 42** signal (`p = 2.36e-12`); **38 / 42** intracellular (`90.5%`, `p = 2.85e-11`) | Background 47.3% signal, 41.4% intracellular; 98.5%–100% of `p < 0.01` shift down |
| Canonical RBC/heme panel (23 in Olink background) | **12 / 44** DEPs (`OR = 95.62, p = 4.16e-17`) | **10 / 11** independent out-of-list RBC/heme proteins also shift down |
| Matched exploration MRI (`Table 4`, n = 82) | **0 / 39** `Cog vs NS` nominal; **0 / 39** BH-FDR (`min q = 0.403`) | Within-domain BH-FDR `0 / 39` (`min q = 0.1705`); `0 / 4` Simoa hits |
| Validation confounding (`Table 5`, n = 109) & `Table 6` p-values | **+20.5 yr** age, **-4.0 yr** edu, **34.9 pp** sex, higher diabetes (`p = 0.047`) | **5 / 5** `"FDR-adjusted P*"` match `MOESM4` raw ANCOVA omnibus `p` verbatim |
| LASSO `AUC = 0.889` & verbatim table corruptions | **0** CV mentions; **8 / 8** `Table 4` `Cog` volumes = `Table 2` `NS` | `Table 4` `RD == FA`; `Tables 3/5` WHO Score 1 + 3 > 180%; `Table 6` blank cell |

In the matched exploration cohort (`Table 4`, 28 `Cog-PASC`, 27 `Other-PASC`, 27 `NS-PASC`), 0 of 4 Simoa blood markers differ (`Supp. Fig. 4`), and the 3 nominal MRI rows all contrast `Other-PASC` rather than `Cog-PASC vs NS-PASC` (`0 / 39` BH-FDR pooled, min q = 0.403; `0 / 39` within-domain, min q = 0.1705). In the unmatched validation cohort (`Tables 5–6`, `Cog-PASC` n = 16), `Cog-PASC` is 20.5 years older than `Other-PASC` (median 64.5 vs 44.0 yr, p < 0.001), has 4.0 fewer years of education (12.0 vs 16.0 yr, directly affecting fixed MoCA cutoffs), shifts 34.9 percentage points in sex (43.8% vs 78.7% female, p = 0.024), and has a higher unadjusted diabetes rate (`Table 5`, p = 0.047). Five `Table 6` `"FDR-adjusted P*"` values (`0.031, 0.004, 0.045, 0.020, 0.047`) equal `MOESM4`'s raw ANCOVA omnibus p-values verbatim; actual BH-FDR drops 7 of 18 printed rows. Meanwhile, the 0.889 LASSO model selected 54 DEPs on the full cohort and evaluated in-sample (0 cross-validation mentions in `PMC12658107` or a separate check of Peer Review `MOESM2_ESM.pdf`), and Tables 3–6 contain verbatim copy-paste and row-shift errors (`Table 4` copies 8 of 8 regional volumes from `Table 2` `NS-PASC` and duplicates `FA` into `RD`; `Tables 3 & 5` WHO Score 1 and Score 3 sum above 180% in every arm; `Table 6` leaves `Other-PASC` cingulate susceptibility blank; `MOESM4` Row 20 prints `"adjusted-p<0.001 (exact p=0.0200111)"`).

## What holds up and limits

The authors deserve credit for designing both a matched exploration subsample and an external validation cohort, releasing `MOESM4` and `MOESM2` openly, and noting cross-sectional design, demographic imbalance, and cohort-timing differences in Limitations. Because matching lowered sample size (`MDE80` = 0.77 SD unadjusted / 1.15 Bonferroni-39 for Table 4 thickness/volume, 1.23 / 1.94 for QSM; 0.83 / 1.23 in Validation), modest brain differences cannot be excluded, and without public per-sample NPX matrices, hemolysis QC flags, or tube/plate logs, the exact cause of the intracellular serum shift remains open.

## Questions for the authors

1. Were Olink hemolysis/cell-lysis QC flags, tube types (serum vs plasma), or plate/batch allocations balanced across groups, and could de-identified NPX matrices and QC logs be shared publicly or under controlled access?
2. Did `Table 6`'s `"FDR-adjusted P*"` column print uncorrected ANCOVA omnibus p-values from `MOESM4`, and do validation MRI differences persist after matching or adjusting for diabetes and post-COVID interval?
3. What out-of-sample AUC results when both DEP selection and LASSO fitting are nested inside cross-validation, and will an erratum correct the copy-paste and row-shift errors in Tables 3–6 and `MOESM4` Row 20?

## Reproduce

Runs cold in about 68 seconds (~241 MiB peak RSS), downloading `41467_2025_65597_MOESM4_ESM.xlsx` (526 KB), `PMC12658107` XML, and UniProt annotations live (zero raw IDs, individual min–max ranges, or `< 5` demographic cells printed). Full UniProt enrichment, MRI BH-FDR, separate `MOESM2` peer-review check, and table-corruption details are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python seo-2025-nat-comm-pasc-mri-olink/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
