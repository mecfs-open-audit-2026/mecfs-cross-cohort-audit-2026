# Novak, Systrom et al. (2026): Autonomic Testing & Invasive CPET in Long COVID, ME/CFS, and hEDS Audit

Paper: Peter Novak, David M. Systrom, Alexandra Witte, Sadie P. Marciano, Donna Felsenstein, Jeff M. Milunsky, Aubrey Milunsky, Joel Krier, and Mark C. Fishman, *PLOS ONE* (Jan 23, 2026; vol. 21, issue 1, e0341278), [DOI 10.1371/journal.pone.0341278](https://doi.org/10.1371/journal.pone.0341278) (`PMC12829881`, PMID 41576003).  
Public data: `PMC12829881` XML (Tables 1–6, text, and embedded open peer-review history `pone.0341278.r001`–`r008`). Individual-level datasets are gated behind an institutional Data Use Agreement.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — patient-versus-control autonomic rates compare tertiary orthostatic-intolerance referrals against historical tilt-screened asymptomatic controls, while unadjusted invasive exercise differences vanish after body-size scaling and data tables contain uncleaned outliers, duplicated p-values, and prose column swaps.

## Summary

Novak, Systrom, and colleagues compared 143 Long COVID, 170 ME/CFS, and 290 hypermobile Ehlers–Danlos syndrome (`hEDS`) patients referred to a tertiary autonomic clinic for orthostatic intolerance against 73 historical healthy controls (N = 676; 91 with invasive cardiopulmonary exercise testing, `iCPET`: 25 Long COVID, 66 ME/CFS). Because patients were selected for orthostatic symptoms while controls were pre-screened as asymptomatic with normal tilt heart-rate, blood-pressure, cerebral blood-flow, and respiratory responses (`SAS` Total 0.08 ± 0.28 vs 22.50–29.72; `QASAT-AF` 0.00 ± 0.00 vs 3.41–4.55), patient-versus-control rates reflect two-sided spectrum bias; yet Table 1 lists 0.76 ± 1.83 years of symptom duration for controls, and peer-review question `r002` Q7 on control selection was left blank. Across published tables, Valsalva ratio prints an impossible unit (beats/minute) with uncleaned outliers (`hEDS` 2.17 ± 7.98; confirmed in `r002` Q3), four adjacent Table 3 row pairs share identical pairwise p-values, Results prose has six column swaps versus Table 4, and `r002` Q5 (no random effects) contradicts Methods. In Table 5 `iCPET`, only three raw body-size volumes pass 5% false-discovery rate (FDR) across sex and BMI gaps while 0 of 10 BMI-adjusted, percent-predicted, or derived rows are nominal; in Table 6, 0 of 14 clinical comparisons pass 5% FDR (min q = 0.224).

## Main findings

| Check (`PMC12829881` XML & open peer review) | Paper reported | Public-file audit |
|---|---|---|
| Two-sided spectrum bias & peer review (`r002` Q7) | 88%–95% autonomic/CBFv abnormalities vs 73 historical controls; large N argued representative | Tertiary orthostatic-intolerance referrals vs historical tilt-screened asymptomatic controls (`SAS` 0.08 ± 0.28 vs 22.50–29.72; `QASAT-AF` 0.00 ± 0.00 vs 3.41–4.55); Table 1 lists 0.76 ± 1.83 yr symptom duration for controls; `r002` Q7 left blank |
| Table 3 Valsalva outliers, copied p-values & prose swaps | Valsalva ratio (beats/minute): `hEDS` 2.17 ± 7.98, LC 1.74 ± 1.79; Table 4 in prose | Unit error (dimensionless) plus uncleaned outliers (>= 136.1 in `hEDS`, >= 16.9 in LC if one outlier lies outside 1–3; `r002` Q3 confirms outliers kept); 4 adjacent Table 3 pairs copy identical pairwise p-values; 6 Results prose swaps vs Table 4; `r002` Q5 contradicts Methods on random effects |
| Table 5 `iCPET` 5% FDR (25 LC vs 66 ME/CFS) | Higher raw cardiac output and VO2 in LC; preload failure >90% in both groups | Only 3 of 21 physiological rows survive 5% FDR (Exercise CO q = 0.021, Rest VO2 0.011, Exercise VO2 0.011) — raw size-dependent volumes confounded by sex (64% vs 86% female, p = 0.036) and BMI (29.16 vs 26.06, p = 0.006); 0 of 5 BMI-adjusted / % predicted rows (p = 0.21–0.95) and 0 of 10 normalized/derived rows (p = 0.092–0.974) are nominal |
| Table 6 & Table 1 lab missingness | 14 LC-vs-ME/CFS clinical tests; grand-mean lab imputation | 0 of 14 Table 6 rows pass 5% FDR (min q = 0.224); all 39 Table 1 lab rows are missing in 51.9%–84.9% of 676 participants (46.1%–83.1% of 603 patients), where grand-mean imputation biases tests toward the null |

## What holds up and limits

Novak and colleagues deserve credit for explicitly disclosing tertiary dysautonomia referral bias, historical controls without lab data, retrospective `hEDS` confirmation, BMI-adjusted `iCPET` nulls (p = 0.752 and 0.381) alongside percent-predicted nulls, and overlap across `hEDS`, Long COVID, and ME/CFS showing autonomic findings are not exclusive to post-infectious illness. Because individual data require an institutional Data Use Agreement, outlier-cleaned Valsalva analyses and multiple-imputation checks cannot be run here. At nominal two-sided alpha = 0.05, minimum detectable effect at 80% power (MDE80) for Long COVID versus ME/CFS is 0.67 standard deviations (SD) in `iCPET` (25 vs 66) and 0.32 SD in the full cohort (143 vs 170).

## Questions for the authors

1. How were the 73 historical healthy controls chosen before tilt testing (left blank in `r002` Q7), and why does Table 1 report 0.76 ± 1.83 years of symptom duration for controls described as asymptomatic?
2. Which model produced Table 3 p-values — the random-intercept repeated-measures mixed model in Methods or the fixed-effects model in `r002` Q5 — and why do four adjacent Table 3 row pairs share identical pairwise p-value triplets?
3. What values produced the `hEDS` Valsalva ratio standard deviation of 7.98 (and LC 1.79), and which percentages are right where Results prose conflicts with Table 4 on six clinical outcomes?
4. Could the de-identified autonomic and `iCPET` dataset be shared under controlled access with an institutional Data Use Agreement?

## Reproduce

Runs cold in about 1 second (~192 MiB peak memory), downloading `PMC12829881` XML (including embedded peer-review documents) live. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python novak-2026-plosone-autonomic-icpet/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
