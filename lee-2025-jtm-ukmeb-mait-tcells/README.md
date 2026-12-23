# Lee, Lacerda, Kingdon, Nacul, Cliff et al. / UKMEB (2025): T-Cell and MAIT Cytometry Audit

Paper: Ji-Sook Lee, Eliana Lacerda, Caroline Kingdon, Ella Abken, Giada Susannini, Hazel M. Dockrell, Luis Nacul, and Jacqueline M. Cliff, *Journal of Translational Medicine* (Dec 10, 2025; vol. 24, 68), [DOI 10.1186/s12967-025-07507-x](https://doi.org/10.1186/s12967-025-07507-x) (`PMC12801500`, PMID 41373029).  
Public data: `PMC12801500` XML and the supplementary workbook linked in the article's Data Availability statement.  
Research use only; not clinical advice.

**Verdict:** **Partial** — 21 of 70 main flow-cytometry features (27 of 137 total) survive age- and sex-adjusted rank regression with 5% false-discovery control and nested cross-validation reaches an area under the receiver operating characteristic curve (AUC) of 0.745, yet an unadjusted 5.1–6.2 kg/m² body mass index (BMI) gap is absent from the workbook alongside home-versus-clinic draws and unequal visit counts, half of nominal claims fail adjustment, Table 1 prints the Chi-square statistic for sex (0.235 vs 0.628), repeated visits inflate correlations, and Figure 8 duplicates `CD4+` data.

## Summary

Lee and colleagues compared longitudinal T-cell, mucosal-associated invariant T (MAIT), and natural killer (NK) cytometry markers in 43 mild/moderate (ME-MM) and 53 severely affected (ME-SA) myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) donors from the UK ME/CFS Biobank (UKMEB, N = 96). Re-analyzing all 137 donor-level features confirms a severity signal in this dataset: 21 of 70 main features survive age- and sex-adjusted rank regression and 5% Benjamini–Hochberg false-discovery rate (BH-FDR) control (led by MAIT tumor necrosis factor `TNF+`, `PD-1` median fluorescence intensity [MFI], perforin-positive double-negative MAIT, `CD4+` MAIT, and `T-bet` MFI), and nested 5-fold cross-validation (CV) reaches AUC = 0.745 ± 0.029 versus 0.471 for age and sex alone. Five caveats qualify this: an unadjusted 5.1–6.2 kg/m² BMI gap (p = 0.001) is absent from the workbook alongside home draws and zero healthy controls, half of nominal claims fail BH-FDR, Table 1 prints the Chi-square statistic for sex, longitudinal plots pool repeated visits, and Figure 8 has paste and ratio mismatches.

## Main findings

| Check (`PMC12801500` XML & supplementary workbook) | Paper reported | Public-file audit |
|---|---|---|
| Donor-level signal & nested CV | Unadjusted tests; apparent Fig 8f AUC = 0.784 | **Holds in part:** 21 of 70 main (27 of 137 all) survive age- and sex-adjusted rank BH-FDR at 5% (top q = 0.0055–0.0154); nested 5-fold CV (20 repeats, N = 96) gives AUC = 0.745 ± 0.029 (in-fold Top-8/15: 0.706–0.714) vs 0.471 for age and sex alone |
| Unadjusted confounders & Data Availability | Table 1 BMI p = 0.001; *"Additional File 14"* | Severe donors have 5.1–6.2 kg/m² lower BMI (a known MAIT regulator), yet BMI is missing from the workbook; Data Availability cites non-existent `Additional File 14` (only 12 files exist); severe donors had home draws and more visits (52.8% vs 14.0% with 5 visits, p = 8.9e-5) |
| Multiple-testing attrition (137 features) | *"Multiple testing corrections were not applied"* | 16 of 42 (unadjusted) to 21 of 42 (adjusted main; 23 across all 137) nominal claims fail 5% BH-FDR, weakening the mild/moderate senescence and cytotoxicity half (`CD8+ EM/TEMRA`, granzyme B/perforin MFI, `HLA-DR+CD38+`, ex vivo `CD69+`) |
| Table 1 Sex & longitudinal pooling | Sex P = 0.235; Fig 2d/4/5a pooled n = 298–335 | 0.235 is the Pearson Chi-square statistic (0.2346), not the p-value (true p = 0.628; Fisher 0.801); pooled visits give design effects of 1.9–3.3× (`Fig 4d ME-SA` drops to donor p = 0.086; `Fig 5a` and `Fig 4a` hold at p <= 8.2e-8); Fig 4 caption says n = 335 yet calls points donor averages |
| Figure 8b & 8f spreadsheet mismatches | `CD8+` ratio (`Fig 8b`) & product (`Fig 8f`) | `Fig 8b` col D (`CD8+` ex vivo `CD69+`) matches `Fig 5b` `CD4+ CD69+` for 87 of 87 donors (0 match `CD8+`); `Fig 8f` col C differs from `Fig 8b` col L for all 87 donors (`Fig 8f` CD8 AUC = 0.700 vs `Fig 8b` 0.714; product 0.784 vs 0.785) |

## What holds up and limits

Core MAIT activation, cytokine (`TNF+`, interferon-gamma `IFN-γ+`), `T-bet`, and `PD-1` differences survive age, sex, and BH-FDR adjustment and classify severity well above chance in nested CV (0.706–0.745), and Figure 4a and 5a donor-level correlations hold strongly (p <= 8.2e-8). The authors deposited donor-level cytometry tables and disclosed missing healthy controls, lack of multiple-testing adjustment, need for external validation, over-the-counter drugs, COVID-19 disruptions, and phorbol 12-myristate 13-acetate and ionomycin (PMA/ionomycin) limits. Without donor BMI or draw-setting metadata in the workbook, how much of the surviving MAIT shift tracks BMI or home phlebotomy stays open. At 80% power (two-sided alpha = 0.05), 43 versus 53 detects 0.581 standard deviations (SD) nominally (0.895 Bonferroni-70) and donor correlations of |r| = 0.283.

## Questions for the authors

1. Do the surviving MAIT (`TNF+`, `PD-1` MFI, `Prf+` double-negative, `CD4+`, `T-bet` MFI, `CD69+`, `CD38+CD69+`, `IFN-γ+`) and NK `PD-1` differences persist after adjusting for BMI, home-versus-clinic collection, and visit count?
2. Which values are right for `Fig 8b` column D (currently matching `CD4+ CD69+` across all 87 donors) and `Fig 8f` column C, and what is the resulting ratio AUC?
3. Which versions are right for Table 1's Sex P = 0.235, the Figure 4 caption contradiction, and the Data Availability citation of `Additional File 14`, and could de-identified donor BMI and clinical scores be shared under controlled access?

## Reproduce

Runs cold in about 40 seconds (~264 MiB peak memory), downloading `PMC12801500` XML and the supplementary cytometry workbook live. Zero raw IDs, small demographic/visit cells, or per-feature missingness counts are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python lee-2025-jtm-ukmeb-mait-tcells/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
