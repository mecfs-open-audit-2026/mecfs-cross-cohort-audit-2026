# Godlewska, Cowen et al. (2025): 7T Brain and Muscle MRS in ME/CFS and Long COVID Audit

Paper: Beata R. Godlewska, Amy L. Sylvester, Uzay E. Emir, Ann L. Sharpley, William T. Clarke, Stephen R. Williams, Ana Jorge Gonçalves, Betty Raman, Ladislav Valkovič, and Philip J. Cowen, *Molecular Psychiatry* (Jul 12, 2025; vol. 30, issue 11, 5215–5226), [DOI 10.1038/s41380-025-03108-8](https://doi.org/10.1038/s41380-025-03108-8) (`PMC12532701`, PMID 40652046).  
Public data: `PMC12532701` XML (Tables 1–3 and text) and Springer supplementary document `41380_2025_3108_MOESM1_ESM.docx` (Tables S1–S2). Individual spectra and participant-level matrices are not publicly deposited (*"available from the corresponding author on reasonable request"*).  
Research use only; not clinical advice.

**Verdict:** **Partial** — altered dorsal anterior cingulate choline in Long COVID survives multiple-testing adjustment (q = 0.014), yet neither headline brain lactate finding passes 5% false-discovery adjustment or separates ME/CFS from Long COVID directly.

## Summary

Godlewska, Cowen, and colleagues used 7-Tesla magnetic resonance spectroscopy (MRS) to measure 18 brain and calf-muscle metabolites in 24 ME/CFS patients, 25 Long COVID patients, and 24 healthy controls (N = 73), concluding in the Abstract that ME/CFS and Long COVID should not be studied as a single group. Across all 18 biological metabolites, only dorsal anterior cingulate cortex (`dACC`) total choline passes a 5% false-discovery rate (FDR) adjustment (p = 0.0008, q = 0.0144 across 18 / 0.0096 across 12 brain metabolites), driven by Long COVID versus controls (p = 0.0002) while ME/CFS versus controls is null (p = 0.210). Neither headline brain lactate finding passes 5% FDR across 18 metabolites (q = 0.084) or 12 brain metabolites (q = 0.056): unadjusted `dACC` lactate is null (F = 1.693, p = 0.194; raw means 1.14 ME/CFS, 1.11 Long COVID, 0.98 controls), shifts to p = 0.014 only after linear age adjustment across an 11.7-year ME/CFS-versus-Long COVID age gap (32.6 vs 44.3 years, p = 0.001), and direct ME/CFS-versus-Long COVID lactate contrasts are null in both brain voxels (p = 0.052 and p = 0.088). In Table 3, calf-muscle intramyocellular lipid (`IMCL`) prints a Long COVID standard error of 0.03 implying unadjusted F = 13.014 versus printed F = 1.442, pointing to a likely 10-fold decimal typo for 0.3.

## Main findings

| Check (`PMC12532701` XML & `MOESM1`) | Paper reported | Public-file audit |
|---|---|---|
| 5% FDR across 18 MRS metabolites (Tables 2–3) | Unadjusted p < 0.05 highlighted for `pgACC` and `dACC` lactate and `dACC` total choline | 1 of 18 passes 5% FDR: `dACC` total choline (p = 0.0008, q = 0.0144 across 18 / 0.0096 across 12; LC vs HC p = 0.0002, ME vs HC p = 0.210); both brain lactate results fail (q = 0.084 / 0.056); `pgACC` glutathione (p = 0.040, q = 0.180) and 0 of 6 muscle metabolites (p = 0.094–0.551) fail |
| Age gap & direct ME/CFS vs LC lactate | Recommends not studying ME/CFS and Long COVID together | Unadjusted `dACC` lactate is null (F = 1.693, p = 0.194; means 1.14, 1.11, 0.98) across an 11.7-year age gap (ME/CFS 32.6 vs LC 44.3 yr, p = 0.001); direct ME/CFS vs LC lactate contrasts are non-significant in both voxels (`pgACC` p = 0.052, `dACC` p = 0.088) |
| Table 3 Muscle `IMCL` typo & SEM check | `IMCL`: ME/CFS 0.5 (0.1), LC 1.1 (0.03), HC 0.9 (0.1); F = 1.442, p = 0.244 | Captions and QC rows confirm Mean (SEM) (`dACC` SNR F = 0.619 exact match); printed 0.03 gives unadjusted F = 13.014 (p = 1.86e-5), whereas 0.3 gives F = 2.477 (p = 0.092), indicating a likely decimal typo |
| Cognitive tests & medications (`MOESM1` S1–S2) | BACS cognitive battery and medications summarized | 0 of 7 BACS tests pass 5% FDR (min q = 0.105; nominal Tower of London p = 0.015 has ME/CFS higher than controls, +1.04 vs +0.27); Table 1 lists antidepressants in 5 of 24 ME/CFS and 6 of 25 Long COVID (controls listed as N/A) |

## What holds up and limits

Godlewska and colleagues were unusually transparent and deserve prominent credit: they stated clearly that their primary aim to replicate lower brain creatine failed, explicitly disclosed omitting multiple-testing correction in an exploratory study (flagging false-positive risk), cautioned that the 1.35 ppm brain lactate resonance overlaps a broad macromolecule peak, flagged `dACC` total choline as unpredicted and potentially chance, and openly listed medication and comorbidity limitations in `MOESM1`. The `dACC` total choline reduction in Long COVID genuinely passes 5% FDR across all 18 metabolites. At `dACC` lactate sample sizes (22 vs 17), the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 0.93 standard deviations (SD) nominally and 1.32 SD Bonferroni-adjusted across 18 metabolites, leaving smaller differences open.

## Questions for the authors

1. Since neither brain lactate contrast passes 5% FDR (q = 0.084) and direct ME/CFS-versus-Long COVID lactate tests are null in both voxels (p = 0.052, p = 0.088), does the recommendation against studying ME/CFS and Long COVID together rest mainly on `dACC` total choline?
2. How sensitive is age-adjusted `dACC` lactate (unadjusted p = 0.194 to adjusted p = 0.014) to restricting to age-overlapping participants or nonlinear age terms?
3. Which value is right for Table 3 Long COVID muscle `IMCL` standard error (0.03 vs 0.3), Table 3 trimethyl ammonium units (`nM` vs `mM`), and the prose description of `pgACC` glutathione (Table 2 p = 0.040)?
4. Could the de-identified participant-level spectroscopy table be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~194 MiB peak memory), downloading `PMC12532701` XML and Springer `MOESM1` live. No small counts or range ends are printed. Full 18-metabolite FDR and `MOESM1` tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python godlewska-2025-mol-psychiatry-7t-mrs/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
