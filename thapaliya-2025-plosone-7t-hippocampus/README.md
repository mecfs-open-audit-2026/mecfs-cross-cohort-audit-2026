# Thapaliya, Barnden et al. (2025): 7T Hippocampal Subfield MRI in ME/CFS and Long COVID Audit

Paper: Kiran Thapaliya, Sonya Marshall-Gradisnik, Natalie Eaton-Fitch, Markus Barth, Maira Inderyas, and Leighton Barnden, *PLOS ONE* (Jan 13, 2025; vol. 20, issue 1, e0316625), [DOI 10.1371/journal.pone.0316625](https://doi.org/10.1371/journal.pone.0316625) (`PMC11729965`, PMID 39804864).  
Public data: `PMC11729965` XML (Table 1, Figure 3, and text) and PLOS ONE `S1 Table` (`pone.0316625.s001.docx`, all 44 subfield means and standard deviations). No individual-level MRI tables are publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — despite describing *"15 age-matched HC"*, Long COVID patients are 13.4 years older than healthy controls (p = 0.0050), obscured by swapped `a`/`b` superscripts in Table 1, while unadjusted subfield volumes and 528 clinical correlations show no false-discovery-adjusted hits.

Adjusted generalized linear model (GLM) group hits depend on linear extrapolation across that age and head-size gap at n = 15 and on whether printed p-values were already multiplied by 3 before subfield-level adjustment.

## Summary

Thapaliya and colleagues measured 44 hippocampal subfield volumes by 7-Tesla magnetic resonance imaging (MRI) in 29 myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS) patients, 15 Long COVID patients, and 15 healthy controls (59 analyzed), reporting enlarged left anterior subfields and 14 symptom correlations. Recomputing Table 1 reveals that Long COVID participants (51.65 years) are 13.39 years older than healthy controls (38.26 years, Welch p = 0.0050) and 8.34 years older than ME/CFS (43.31 years, p = 0.027); superscripts `a` (Long COVID vs controls) and `b` (ME/CFS vs controls) are swapped on both Age and intracranial volume (ICV), and Duration prints p = 0.15c when Welch p is 1.34e-6. Across all 44 subfields in `S1 Table`, 0 of 44 unadjusted comparisons survive Benjamini–Hochberg false-discovery rate (FDR) adjustment, and across 528 clinical correlations, 14 nominal hits sit below the 26.4 expected by chance (0 of 528 survive FDR).

## Main findings

| Check (`PMC11729965` XML & `S1 Table`) | Paper reported | Public-file audit |
|---|---|---|
| Age mismatch, swapped `a`/`b` & Duration `p` | *"15 age-matched HC"*; Age `0.18a, 0.004b, 0.023c`; ICV `0.94a, 0.22b, 0.16c`; Duration `0.15c` | Long COVID is +13.39 yr older than controls (Welch p = 0.0050) and +8.34 yr older than ME/CFS (p = 0.027); ME–HC Age p = 0.184 and LC–HC ICV p = 0.224 show `a` and `b` are swapped on both rows; Duration gives Welch p = 1.34e-6; one group's sex counts mismatch its stated size |
| 44-subfield volumes (`S1 Table` & GLM) | 5 ME–HC (0.002–0.011) and 4 LC–HC (0.004–0.014) Age/Sex/ICV GLM hits (3-group Bonferroni only) | Unadjusted `S1 Table`: 2/44 ME–HC and 0/44 LC–HC p < 0.05 (0/44 pass 5% FDR, min q = 0.575 / 0.904; 0/132 overall, q = 0.997). Direct m = 44 FDR on printed GLM p retains 0/44 (min q = 0.088 / 0.147); un-Bonferronized `p/3` retains 5/5 ME and 3/4 LC within m = 44 (0/9 across m = 132, q = 0.060–0.068), resting on linear extrapolation across 13.4 yr |
| 528 clinical correlations (44 × 6 × 2) | 14 unadjusted correlations (7 LC, 7 ME; p = 0.008–0.045) | Fewer than the 26.4 expected by chance at alpha = 0.05; 0/528 pass FDR (q = 1.000; 0/44 within a single scale, min q = 0.337 LC Pain and 0.440 ME Sleep); Fig. 3 shows missingness, a 2-value LC Fatigue x-axis, and a mislabeled panel |
| SF-36 Pain polarity flip in Discussion | Positive ME/CFS correlation (r = +0.47: lower volume = more pain) | Discussion correctly notes lower volume tracks more pain, then cites two chronic-pain studies where *enlarged* hippocampus tracked more pain as *"Similarly"* supporting the opposite direction |

## What holds up and limits

The authors included Age, Sex, and ICV as linear covariates in their GLM and acknowledged limited sample size, cross-sectional design, and online self-report limitations. Under the most favorable interpretation that printed GLM p-values were multiplied by 3 for SPSS 3-group Bonferroni adjustment, recovering `p/3` allows 5 ME–HC and 3 LC–HC anterior subfields to pass within-contrast 44-subfield FDR (though 0 of 9 pass across all 132 pairwise tests). Because raw subfield volumes and GLM outputs are not deposited, nonlinear age effects and age-matched sensitivity analyses cannot be re-run here. At 80% power (two-sided alpha = 0.05), 80% minimum detectable effects (MDE80) are about 1.1 standard deviations (SD) for Long COVID (15) versus controls (15) and 0.9 SD for ME/CFS (29) versus controls (15).

## Questions for the authors

1. Were superscripts `a` and `b` swapped on Table 1's Age and ICV rows, and what produced the printed Duration `p = 0.15c`?
2. Which of the nine GLM subfield hits persist in an age-matched subsample without extrapolating across the 13.4-year Long COVID–control age gap, and how many survive false-discovery adjustment across all 44 subfields?
3. Do any of the 14 clinical severity correlations survive multiple-testing adjustment across the 528 subfield-by-symptom tests, and which version of the Figure 3 panel label and Discussion pain-direction citations is right?
4. Could the de-identified 44-subfield volume table and symptom scores be shared under controlled access?

## Reproduce

Runs in ~1 s (~107 MiB peak memory), downloading `PMC11729965` XML and PLOS ONE `S1 Table` directly. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python thapaliya-2025-plosone-7t-hippocampus/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
