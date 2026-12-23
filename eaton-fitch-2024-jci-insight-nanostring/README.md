# Eaton-Fitch et al. (2024): NanoString Immune-Exhaustion Panel in ME/CFS & Long COVID Audit

Paper: Natalie Eaton-Fitch, Penny Rudd, Teagan Er, Livia Hool, Lara Herrero, and Sonya Marshall-Gradisnik, *JCI Insight* (Oct 22, 2024; vol. 9, issue 20, e183810), [DOI 10.1172/jci.insight.183810](https://doi.org/10.1172/jci.insight.183810) (`PMC11529985`, PMID 39435656; GEO `GSE275334`).  
Public data: `PMC11529985` XML and NCBI GEO `GSE275334` (`series_matrix`, `File_1_Normalised.xlsx`, `File_2_GSA.xlsx`, and `File_3_Cell_type.xlsx`).  
Research use only; not clinical advice.

**Verdict:** **Partial** — none of the 29 published Long COVID genes passes a 5% false-discovery rate and ME/CFS comparisons are partly coupled to two shifted NanoString quality-control metrics, yet ME/CFS immunoglobulin downregulation replicates directionally across independent blood RNA-seq cohorts.

## Summary

Eaton-Fitch and colleagues profiled 635 expressed immune-exhaustion genes in peripheral blood mononuclear cells from 47 participants (18 healthy controls, 14 ME/CFS, and 15 Long COVID) on NanoString nCounter, reporting 29 differentially expressed genes in Long COVID (Table 3) and 14 in ME/CFS (Table 4). Auditing the authors' own `File_2_GSA.xlsx` table reveals an unstated reporting asymmetry: 0 of 635 Long COVID genes pass a 5% Benjamini–Hochberg false-discovery rate (FDR; smallest q = 0.0636, so all 29 relied on unadjusted p < 0.05 and fold change >= 1.5), whereas 23 ME/CFS genes pass Rosalind's 5% FDR (14 at fold change >= 1.5, compared with 46 under the unadjusted rule used for Long COVID). Fresh log2 differential expression on `File_1` finds 0 of 635 5% FDR hits for Long COVID versus controls or ME/CFS versus Long COVID across all five statistical methods, and 0 to 2 hits for ME/CFS versus controls. Two NanoString technical quality-control (QC) metrics differ between ME/CFS and controls — housekeeping scaling factor (median 0.905 vs 1.413, p = 0.016) and binding density (0.675 vs 0.550, p = 0.028) — correlate with 188 of 635 genes (29.6%; 103 at 5% FDR), and alone classify ME/CFS versus controls at 5-fold cross-validated discrimination score (area under the receiver operating characteristic curve) 0.707.

## Main findings

| Check (`PMC11529985` XML & `GSE275334`) | Paper reported | Public-file audit |
|---|---|---|
| Asymmetric FDR cutoffs in `File_2_GSA.xlsx` | Methods states *"FC -1.5 to 1.5 and P value of 0.05"* for both Table 3 (29 LC) and Table 4 (14 ME/CFS) | For `LC vs HC`, 0 of 635 genes pass 5% BH-FDR (min q = 0.0636; all 29 are unadjusted p < 0.05 and fold change >= 1.5). For `ME vs HC`, 23 pass Rosalind 5% FDR and exact q < 0.05 with fold change >= 1.5 gives the 14 printed genes (vs 46 unadjusted). Minor typo: text prints `IGHG1` p = 0.000008 vs `File_2` 0.000079 |
| Fresh log2 differential expression (`File_1`, 5 methods) | Distinct immune-exhaustion profiles in LC and ME/CFS | `LC vs HC` and `ME vs LC` yield 0 of 635 5% FDR hits across all 5 methods (Student, Welch, empirical-Bayes, age+sex OLS, age+sex+QC OLS); `ME vs HC` yields 0 (Student/Welch) to 1–2 (eBayes/OLS; q < 0.10 drops from 24–25 to 5 after QC adjustment) |
| Technical QC imbalance & cross-validated AUROC | No QC-metric comparison or covariate adjustment reported | `housekeepingGeneScalingFactor` (p = 0.016) and `Binding density` (p = 0.028) differ in ME/CFS vs HC and correlate with 188/635 genes (103 at 5% FDR); those 2 QC metrics alone score 5-fold CV AUROC 0.707 for `ME vs HC`; fold-nested QC residualization shifts `ME vs HC` from 0.796 to 0.705, puts `ME vs LC` at chance (0.427), and leaves `LC vs HC` at 0.764 |
| Cell-type abundance score (`File_1` & `File_3`) | Highlighted lower regulatory T-cell (`Treg`) abundance in ME/CFS vs LC (Padj = 0.0375) | `File_1` `Summary` and `Annotations` confirm the `Treg` score is computed from 1 single gene (`FOXP3`; `Th1` = 1 gene, `NK cells` = 2 genes, `CD8 T cells` = 2 genes) |

## What holds up and limits

Three findings hold up clearly and warrant a `Partial` verdict rather than a null dismissal. First, the authors openly deposited full normalized counts, Rosalind tables, and sample QC metrics on `GSE275334`, and candidly noted their small sample size, omitted sex covariates, and higher patient body mass index (p = 0.016). Second, excluding the NanoString QC-flagged samples (which inflated control variance) increases log2-scale ME/CFS-versus-control 5% FDR hits to 7 (Welch), 13 (empirical-Bayes), and 15 (Student), while Long COVID versus controls remains at 0 in empirical-Bayes (min q = 0.078), and multivariate separation against controls remains modest after QC residualization (AUROC 0.705 for ME/CFS vs HC; 0.764 for LC vs HC; chance 0.427 for ME vs LC). Third, across five independent open ME/CFS blood and PBMC RNA-seq cohorts (detailed in [DETAILS.md](DETAILS.md)), the 14 Rosalind ME/CFS FDR genes show 40 of 60 (66.7%, two-sided binomial p = 0.014) same-direction agreement led by consistent immunoglobulin heavy-chain (`IGHG1–4`) downregulation plus `CD200R1` and `XCL1/2`, whereas top upregulated ME/CFS genes (`PIK3R1`, `SLC7A5`, `YES1`) and the top Long COVID gene (`HLA-DQA1`) reverse direction in 4 to 5 of 5 external cohorts. At N = 47 (14–18 per group), the two-sided nominal minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 1.01 to 1.08 standard deviations (SD), so moderate transcriptomic shifts remain open.

## Questions for the authors

1. Why were Long COVID genes in Table 3 filtered on unadjusted p < 0.05 (where 0 of 635 genes pass 5% FDR in `File_2_GSA.xlsx`) while ME/CFS genes in Table 4 were filtered on 5% FDR under the same Methods wording?
2. What explains the cohort-level shift in NanoString `housekeepingGeneScalingFactor` and `Binding density` between ME/CFS patients and controls, and were groups processed across separate cartridges or RNA-input batches?
3. Which ME/CFS and Long COVID genes remain significant after adjusting for body mass index, sex, age, and NanoString scaling factor/binding density?
4. Could cartridge/batch identifiers and de-identified body mass index values be shared under controlled access to support covariate-adjusted re-analysis?

## Reproduce

Runs cold in about 8 seconds (~229 MiB peak memory), downloading `PMC11529985` XML and all four `GSE275334` GEO files live. No small counts or range ends are printed. Full sensitivity, QC, cross-validation, and external RNA-seq tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python eaton-fitch-2024-jci-insight-nanostring/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
