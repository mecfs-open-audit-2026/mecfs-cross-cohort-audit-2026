# Kabir et al. (2026): Hospital-Based Rehabilitation vs Telerehabilitation in Long COVID RCT Audit

Paper: Feroz Kabir, Khin Nyein Yin, Mohammad Saffree Jeffree, Fatimah Binti Ahmedy, Sharmila Jahan, Ehsanur Rahman, Ahamadullah Hil Galeb, Sohel Ahmed, Tofajjal Hossain, Raju Ahmed, and Mohammad Anwar Hossain, *Trials* (Jun 17, 2026; vol. 27, 549), [DOI 10.1186/s13063-026-09769-2](https://doi.org/10.1186/s13063-026-09769-2) (`PMC13508266`, PMID 42310705).  
Public data: `PMC13508266` XML (Tables 1–6). Mendeley Data (`10.17632/5hsb3fvmvk.1`) metadata is reachable via public API, while direct `.sav` downloads return HTTP 403 and were not bypassed.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — all 27 between-group p-values across Tables 3–6 match SPSS Levene's variance-equality F-test instead of the two-sample t-test (flipping 9 of 27 significance calls), three Table 2 baseline means fall outside all three arm means, the randomized and analyzed baseline means differ by more than the loss of a few participants per arm can explain, the handheld flow spirometer cannot measure reported lung volumes, excluded heart and lung diseases were enrolled, and trial-registry numbers conflict.

## Summary

Kabir and colleagues ran a three-arm randomized controlled trial (RCT) in 145 adults with Long COVID in Bangladesh comparing hospital-based rehabilitation (HBR), telerehabilitation (TR), and home programmes (HP) across fatigue (Chalder Fatigue Scale, CFS), cardiorespiratory measures, physical functioning (36-Item Short Form Survey physical functioning, SF-36 PF), and disability-adjusted life years (DALYs). Every printed between-group p-value in Tables 3–6 (27 of 27) matches SPSS Levene's equality-of-variances F-test rather than the adjacent t-test p-value, flipping 9 of 27 significance calls at p < 0.05 and creating direct contradictions across Abstract, Results, Discussion, and Conclusions. Independently, three Table 2 overall baseline means fall strictly outside all three arm means, the randomized and analyzed baseline means differ by more than the loss of a few participants per arm can explain, and the stated handheld forced-flow spirometer (`Contec SP80B`) cannot physically measure functional residual capacity (FRC) or total lung capacity (TLC), whose reported adult variation is roughly ten to fifteen times narrower than human biology.

## Main findings

| Check (`PMC13508266` XML Tables 1–6) | Paper reported | Public-file audit |
|---|---|---|
| Between-group p-values (Tables 3–6) | 27 pairwise independent t-test p-values | 27 of 27 match SPSS Levene's F-test; 9 of 27 calls flip: 8 false negatives (e.g., CFS HBR vs TR t = -4.97 printed p = 0.246 vs 3.01e-6; SF-36 PF t = 20.83 printed p = 0.178 vs 5.79e-36; DALYs t = -4.51 printed p = 0.793 vs 1.39e-5) and 1 false positive (FRC HBR vs TR t = -0.39 printed p = 0.004 vs 0.699) |
| Baseline arithmetic (Table 2 vs Tables 3–5) | Overall means for 145 randomized participants | 3 overall means lie outside all three arms: pulse rate 78.8 (arms 82.7, 81.0, 82.3; exact 82.00), FRC 2,193.0 (exact 2,203.62), SF-36 PF 27.6 (exact 24.74); the randomized and analyzed baseline means differ by more than the loss of a few participants per arm can explain |
| Lung volumes (`Contec SP80B`) | FRC and TLC from handheld flow spirometer | Forced-flow spirometers cannot measure residual volume, FRC, or TLC; post-intervention coefficients of variation (CV) are 0.89%–1.36% (TLC) and 1.92%–2.70% (FRC), ~10–15× narrower than typical adult variation |
| Exclusions, registry & reporting | Excludes heart/lung disease; `CTRI/2023/03/050808`; age >= 18 yr | Table 2 lists chronic obstructive pulmonary disease (COPD, 26), ischemic heart disease (IHD, 24), diabetes (69), and hypertension (69) on an implied denominator of 121; Methods cites `CTRI/2020/09/028165`; Figure 1 cites age < 15 yr; Abstract swaps HP p-values and Results swaps arm labels |

## What holds up and limits

The authors state that *"This study did not employ an intention-to-treat analysis"* and disclose follow-up challenges, *"some selection bias"*, and that digital cardiorespiratory meters *"may have had variable reliability and validity."* Reading SPSS's Levene `Sig.` column instead of the t-test `Sig.` column is a recognizable mechanical reporting error, not evidence of intent. Even fixing all 27 p-values, however, leaves unresolved the three impossible Table 2 overall means, the randomized-versus-analyzed baseline discrepancies, spirometer physics, enrollment of excluded COPD and IHD, conflicting Clinical Trials Registry–India (CTRI) records, and population-mortality DALYs applied to 8-week individual changes. Because the Mendeley `.sav` files are HTTP 403, individual-level re-analysis was not run. At 80% power (two-sided alpha = 0.05) based on randomized arm sizes (48 versus 48), two-arm pairwise comparisons detect about 0.6 standard deviations (SD) nominally (0.7 SD Bonferroni-3 pairs; 0.8 SD Bonferroni-27 tests).

## Questions for the authors

1. Were all 27 between-group p-values in Tables 3–6 copied from SPSS's Levene column, and how do the Results, Discussion, and Conclusions change using the actual t-test p-values?
2. Why do Table 2's overall baseline means for pulse rate, FRC, and SF-36 PF fall outside all three arm means, and why do the randomized and analyzed baseline means differ by more than the loss of a few participants per arm can explain?
3. How were FRC and TLC measured with a `Contec SP80B` flow spirometer, why were COPD and IHD enrolled despite exclusion criteria, and which CTRI identifier (`CTRI/2023/03/050808` or `CTRI/2020/09/028165`) governs the trial?
4. Could the de-identified trial dataset and analysis syntax be shared under controlled access?

## Reproduce

Runs cold in about 2 seconds (~106 MiB peak memory), downloading `PMC13508266` XML live and pinging the Mendeley Data public API without bypassing HTTP 403 gates. Zero small per-arm attrition counts or small Table 1–2 cells are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python kabir-2026-trials-longcovid-rehab-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
