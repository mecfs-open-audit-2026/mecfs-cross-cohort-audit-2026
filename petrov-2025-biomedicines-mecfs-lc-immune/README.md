# Petrov, Murdjeva, Maes et al. (2025): Immune and Cytokine Profiles in ME/CFS and Long COVID Audit

Paper: Steliyan Petrov, Martina Bozhkova, Mariya Ivanovska, Teodora Kalfova, Dobrina Dudova, Ralitsa Nikolova, Katya Vaseva, Yana Todorova, Milena Aleksova, Maria Nikolova, Hristo Taskov, Marianna Murdjeva, and Michael Maes, *Biomedicines* (Dec 8, 2025; vol. 13, issue 12, 3001), [DOI 10.3390/biomedicines13123001](https://doi.org/10.3390/biomedicines13123001) (`PMC12730569`, PMID `41463013`).  
Public data: `PMC12730569` XML (Tables 1–9) and MDPI supplementary PDF (`Table S1` BD CBA kit detection limits). No participant-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** Not supported — 6 of 7 serum cytokines have patient medians below the assay kit's limit of detection (with control levels omitted), Table 2 mean ages exceed both male and female averages in every group, GraphPad Prism binomial checks show 8 of 9 confidence intervals in Tables 3–5 mismatch stated group sizes (`70`, `65`, `54`), controls are 13.6–19.6 years younger with an unadjusted Long COVID sex gap, Section 3.2 contradicts itself on `IFN-γ`, `CD8+`–`IL-6` flips sign between illnesses (p = 0.0013), and 0 of 18 Table 7 correlations pass 5% false-discovery adjustment.

## Summary

Petrov and colleagues compared lymphocyte subsets, seven serum cytokines, and symptom scales across healthy controls (`n = 70`), ME/CFS (`n = 65`), and Long COVID (`n = 54`), reporting elevated cytokines and lymphopenia with *"no significant biomarker differences"* between patient groups. Checking the tables against `Table S1` reveals severe assay and arithmetic failures. Against the BD bead-array detection limits (with out-of-range values imputed at half the detection limit, `LOD/2`), six of seven cytokines have ME/CFS medians below detection, four have `Q1` exactly on `LOD/2`, two (`IL-10`, `IFN-γ`) have at least 75% of ME/CFS values at or below detection, and Long COVID `IL-10` sits exactly on `LOD/2`, while control levels are omitted. Independently, the three group totals do not sum to the stated cohort size, Table 2 overall mean ages exceed *both* male and female averages from Section 2.1 in every group, and 8 of 9 GraphPad Prism median confidence coverages in Tables 3–5 cannot arise from `70`, `65`, and `54`.

## Main findings

| Check (`PMC12730569` XML & `Table S1`) | Paper reported | Public-file audit |
|---|---|---|
| Cytokines vs `Table S1` kit LODs | Elevated serum cytokines (`LOD/2` imputation) | 6 of 7 CFS medians `< LOD`; 4 of 7 `Q1 == LOD/2`; `IL-10` & `IFN-γ` `Q3 <= LOD`; LC `IL-10` median `= LOD/2`; CFS `IL-10 Q1 < LOD/2`; only `IL-6` above LOD; HC pg/mL medians omitted |
| Group totals & Table 2 ages | Overall cohort size and Table 2 ages (`31.60`, `45.19`, `51.20` yr) | Group totals (`70`, `65`, `54`) do not sum to stated cohort size; Table 2 mean ages exceed *both* male and female Section 2.1 means in all 3 arms (`31.60 > 30.69`, `45.19 > 42.33`, `51.20 > 48.61`) |
| Prism `Actual Confidence Level` (Tables 3–5) | Median 95% CIs for `N = 70 / 65 / 54` | Exact binomial coverages for `70 / 65 / 54` are `95.86% / 95.36% / 95.98%`; 8 of 9 printed coverages mismatch (Table 3 prints identical `96.15%` for HC & CFS; Table 4 CFS `95.02%` and Table 5 LC `96.04%` require sizes strictly larger than `65` and `54`) |
| Age & sex confounding | CFS & LC age *"comparable"*; age-only ANCOVA | HC 13.6 yr younger than CFS (d = 1.17) and 19.6 yr younger than LC (d = 1.95); LC 6.0 yr older than CFS (Welch p = 0.0073); LC vs HC sex differs (79.6% vs 61.4% F, p = 0.0325), unadjusted |
| Contradictions & Table 7 FDR | `"No significant differences"` between CFS & LC; BH-FDR claimed | Section 3.2 says `IFN-γ` is lower in CFS than LC then says `"no significant differences"`; `CD8+`–`IL-6` flips sign (`+0.28` vs `-0.31`, Fisher p = 0.0013); Tables 6–9 omit p-values/FDR and 0 of 18 Table 7 links pass 5% BH-FDR (min q = 0.076) |

## What holds up and limits

The authors disclose younger controls, cross-sectional design, limited ME/CFS-versus-Long-COVID power, and assay variability. Table 4 builds composite cytokine z-scores from continuous fluorescence (`MFI`), avoiding discrete `LOD/2` ties, though fluorescence below the theoretical LOD (`mean + 2 SD` of `0 pg/mL` blank) still lies within assay noise. Without individual-level data or control pg/mL summaries, age- and sex-adjusted re-analysis is not possible here. At 80% power (two-sided alpha = 0.05), the cohort detects group differences of 0.486 to 0.520 standard deviations and correlations of |r| = 0.342 in ME/CFS (0.452 Bonf-18) or 0.373 in Long COVID.

## Questions for the authors

1. Because six of seven ME/CFS cytokine medians sit below `Table S1` detection limits, what were healthy-control pg/mL medians and below-LOD proportions in every group?
2. How can Table 2 mean ages exceed both male and female averages from Section 2.1 in every arm, why do the three group counts not sum to the stated cohort size, and what actual `N`s generated Tables 3–5?
3. Why does Section 3.2 state lower `IFN-γ` in ME/CFS than Long COVID right before claiming no differences, and do any Table 6–9 correlations survive false-discovery adjustment?
4. Could the de-identified immune, cytokine, clinical, and demographic dataset be shared under controlled access?

## Reproduce

Runs cold in about 4 seconds (~201 MiB peak RSS), downloading `PMC12730569` XML and `Table S1` live. Zero raw participant IDs, zero small subgroup counts, and zero group-total differences below five are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python petrov-2025-biomedicines-mecfs-lc-immune/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
