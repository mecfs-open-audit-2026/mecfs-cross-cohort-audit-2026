# Baraniuk, Barnden et al. (2024): Stroop Reaction-Time & Reverse-Stroop Audit

Paper: James N. Baraniuk, Kiran Thapaliya, Maira Inderyas, Zack Y. Shan, and Leighton R. Barnden, *Scientific Reports* (Nov 5, 2024; vol. 14, 26796), [DOI 10.1038/s41598-024-75651-3](https://doi.org/10.1038/s41598-024-75651-3) (`PMC11538523`, PMID 39500939).  
Public data: `PMC11538523` XML (Tables 1–2 and text) and Springer raw trial workbook (`41598_2024_75651_MOESM1_ESM.xlsx`, 15,354 trials). Participant IDs, 2016/2023 cohort IDs, age, sex, and trial accuracy are omitted from `MOESM1`.  
Research use only; not clinical advice.

**Verdict:** **Partial** — slower overall Stroop reaction times in ME/CFS and Long COVID versus controls survive cluster adjustment, yet the Long COVID-versus-ME/CFS gap, steeper practice slopes, and "reverse Stroop" effect disappear once repeated trials and fixed timing are accounted for.

## Summary

Baraniuk, Barnden, and colleagues pooled 15,354 Stroop task trials from 135 participants across two recruitment waves (43 healthy controls, 73 ME/CFS, and 19 Long COVID; averaging 113.7 trials per person), reporting that Long COVID patients were slower than ME/CFS patients (+0.085 s, p = 6.9e-7), improved faster with practice (p = 0.00020), and showed a "reverse Stroop" effect (faster responses on incongruent than congruent trials). Reproducing their linear model from `MOESM1` confirms 15,326 residual degrees of freedom: every repeated trial from the same person was treated as an independent participant, and Table 2 practice-slope p-values came from a paired t-test across 9 trial-type pairings (df = 8) rather than across participants. Under standard cluster-variance inflation (design effect 23.5× to 57.4× for within-person intraclass correlation 0.20 to 0.50), the Long COVID versus ME/CFS mean gap (p = 0.30 to 0.50) and steeper practice slopes (p = 0.16 to 0.43) become non-significant. Meanwhile, incongruent trials occurred systematically later in every time bin (+20.7 s overall; +14.1 s in Bin 1, p = 2.1e-11) with imbalanced preceding trial types; adjusting for the nonlinear practice curve removes the reverse Stroop effect even before clustering adjustment (p = 0.114 overall; Bin 1 p = 0.92).

## Main findings

| Check (`PMC11538523` XML & `MOESM1`) | Paper reported | Public-file audit |
|---|---|---|
| Repeated-trials nesting & `LC vs ME` gap | `LC` 1.68 s > `ME` 1.60 s (p = 6.9e-7) > `HC` 1.37 s | Exact GLM reproduction confirms `df_resid = 15,326` (`MSE = 0.4537`), treating 15,354 trials as independent; with cluster design effects (23.5×–57.4×, ICC 0.20–0.50), `LC vs ME` (+0.085 s) shifts to p = 0.30–0.50 (`ME vs HC` +0.227 s stays p = 0.00024–0.017; `LC vs HC` +0.313 s stays p = 0.00064–0.024) |
| Table 2 practice-slope p-values | `LC > ME` p = 0.00020; `LC > HC` p = 0.010 | Reproduced exactly as a paired t-test across the 9 `prestimulus × Stimulus` pairings (`df = 8`: p = 0.00021 and 0.0097), not across participants; cluster-adjusted power-curve slopes drop to p = 0.16–0.43 (`LC vs ME`) and p = 0.22–0.50 (`LC vs HC`) at ICC = 0.10–0.35 |
| "Reverse Stroop" (`Congruent > Incongruent`) | Reverse Stroop in Bin 1 and Bins 3–5; Bin 2 standard Stroop | Quasi-fixed stimulus schedule places `Incongruent` trials systematically later in all 6 bins (+20.7 s overall; +14.1 s in Bin 1, p = 2.1e-11) with imbalanced slow preceding trials (46.3% vs 29.2% in Bin 1; reversing to 12.2% vs 37.0% in Bin 2); nonlinear practice adjustment shifts overall `I - C` from -0.039 s (p = 0.0052) to -0.022 s (naive p = 0.114; Bin 1 -0.110 s to -0.004 s, p = 0.92) |
| Unadjusted 2016/2023 protocol & age pooling | Pooled 2016 and 2023 cohorts without cohort or age covariates | 2016 ran one continuous 900 s task (0 LC; 27 HC, 42 ME) while 2023 ran two 450 s tasks separated by a 90 s break (all 19 LC; 16 HC, 31 ME); LC patients are +9.0 years older than 2023 controls (47.9 vs 38.9 yr, p = 0.048); 18 trials are faster than 0.3 s (0.12%, negligible impact on means) |

## What holds up and limits

Overall slower Stroop reaction times in both ME/CFS (+0.227 s, p = 0.00024 to 0.017 across ICC 0.20 to 0.50) and Long COVID (+0.313 s, p = 0.00064 to 0.024) relative to healthy controls survive conservative cluster-variance correction. However, because `MOESM1` omits participant identifiers, cohort wave (2016 vs 2023), age, and sex, those surviving patient-versus-control differences still cannot be adjusted here for the +9.0-year Long COVID age gap or the change from a continuous 900-second run to a split two-run task with a 90-second rest break. The authors briefly noted incomplete stimulus randomization as a limitation and flagged an early timing anomaly. Because subject-level clustering cannot be estimated directly without participant IDs, our variance corrections span plausible reaction-time intraclass correlations (0.20 to 0.50 for mean speed and 0.10 to 0.35 for slopes). At the participant level, the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 0.73 standard deviations (SD) for Long COVID versus ME/CFS (19 vs 73), 0.54 SD for ME/CFS versus controls (73 vs 43), and 0.78 SD for Long COVID versus controls (19 vs 43), so moderate Long COVID versus ME/CFS differences remain open.

## Questions for the authors

1. Do the Long COVID versus ME/CFS reaction-time difference and steeper Long COVID practice slope remain statistically significant in a participant-level mixed-effects model with random intercepts and random time slopes, adjusting for age, sex, and 2016-versus-2023 protocol wave?
2. Does the reported reverse Stroop effect persist after adjusting for exact trial timestamp (nonlinear practice curve), preceding trial type, and random participant intercepts?
3. When analysis is restricted to the 2023 cohort alone (where all three groups completed the identical split two-run protocol), how do the age-adjusted reaction-time and practice-slope contrasts compare?
4. Could `MOESM1` be supplemented under controlled access with de-identified participant IDs, cohort wave, age, sex, and trial accuracy?

## Reproduce

Runs cold in about 2 seconds (~238 MiB peak memory), downloading `PMC11538523` XML and Springer `MOESM1` live. No small counts or range ends are printed. Full bin-by-bin confounding and cluster-correction tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python barnden-2024-scirep-stroop-rt/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
