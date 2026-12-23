# Wang et al. (2026): Tuina Massage RCT in Chronic Fatigue Syndrome Audit

Paper: Shoujian Wang, Jun Ren, Xin Zhou, Sitong Fang, Tianxiang He, Zhiwei Wu, Shanda Xu, Lingjun Kong, and Min Fang, *Journal of Translational Medicine* (Jan 8, 2026; vol. 24, 301), [DOI 10.1186/s12967-025-07624-7](https://doi.org/10.1186/s12967-025-07624-7) (`PMC12952015`, PMID 41507906; registry `ITMCTR2025000002`).  
Public data: `PMC12952015` XML (Tables 1–3) and `MOESM2` (`12967_2025_7624_MOESM2_ESM.docx`, Appendices S1–S6). No individual-level data are deposited.  
Research use only; not clinical advice.

**Verdict:** **Confounded** — for reported 4-week fatigue and sleep gains from Tuina massage, registration occurred 266 days after recruitment opened (96.7% elapsed), Table 1 omits worse baseline Tuina fatigue, control attrition (25.5%) was several-fold higher and selectively lost more fatigued controls while imputation assigned worse collapsed scores (inflating intention-to-treat gains and creating a baseline variance impossibility), and all outcomes were unblinded self-reports in a high-functioning cohort.

## Summary

Wang and colleagues ran a 4-week open-label randomized controlled trial (RCT) of 12 Tuina massage sessions versus usual care in 110 adults with Fukuda chronic fatigue syndrome (CFS; 55 per arm), reporting improved 4-week Chalder Fatigue Questionnaire (`CFQ-11`, -2.90, p = 0.002) and Pittsburgh Sleep Quality Index (`PSQI`) scores. Four issues confound attribution: `ITMCTR2025000002` was registered 9 days before recruitment closed; Table 1 omits worse baseline Tuina outcomes (and prints identical Hospital Anxiety and Depression Scale Depression, `HADS-D`, values); subtracting `MOESM2` Appendix S3 per-protocol (PP) tables from intention-to-treat (ITT) Tables 2–3 exposes differential informative control attrition (14 of 55, 25.5%) with harsh, collapsed imputation and a baseline variance impossibility; and unblinded self-reports in a near-normal physical-functioning cohort showed null function, pain, and depression effects.

## Main findings

| Check (`PMC12952015` XML & `MOESM2` Appendix S3) | Paper reported | Public-file audit |
|---|---|---|
| Registration & omitted baseline tests | *"Retrospectively registered"*; *"comparable baseline profiles"* | Registered Jan 1, 2025 (266 days after opening, 9 days before closing, 96.7% elapsed); omitted ITT baseline tests show worse Tuina `CFQ-11` (+2.29, p = 0.0143), `CFQ_PF` (+1.66, p = 0.0075), and `PSQI` Daytime Dysfunction (+0.34, p = 0.0025); `HADS-D` prints identical 7.49 (3.82) in both arms |
| Informative control dropout & multiple imputation (MICE) | Arm-specific MICE predictive mean matching (m = 5) excluding baseline outcomes; `CFQ-11` -2.90 (p = 0.002) | Control attrition (14 of 55, 25.5%) was several-fold higher than Tuina (p < 0.01), losing more fatigued controls (baseline `CFQ-11` 22.79 vs 19.41 in 41 completers, p = 0.034, d = 0.67); those 14 dropouts were imputed at 4-week `CFQ-11` 18.51 (+4.83 worse than completers, max SD <= 1.62) and near-constant integer `PSQI` subscales (1, 2, 3, 2, 1, 0, 0; sum 9.0, max SD <= 0.16–0.45), inflating `CFQ-11` from -2.20 (p = 0.034 PP) to -2.90 (p = 0.002 ITT) |
| Baseline impossibility, Bonferroni & tipping point | PP *"largely mirrored"* ITT including sleep duration; Bonferroni alpha = 0.00714 | Tuina baseline `PSQI` Sleep Efficiency ITT (0.62 ± 0.76, max SS 31.60) is impossible given its PP subset (0.65 ± 0.89, SS > 39); 0 of 7 `PSQI` subscales pass Bonferroni in PP (`Sleep Duration` p = 0.010); holding Tuina ITT fixed, `CFQ-11` crosses p >= 0.05 if the 14 control dropouts averaged <= 14.13 (p ~ 0.066 at completer mean 13.68) |
| Open-label design & cohort construct | 12 hands-on sessions vs usual care | Unblinded self-reports only; baseline `SF-36` Physical Functioning 80.7 / 84.6; 69.1% (38 of 55) control 4-week minimal clinically important difference (MCID) response; null `SF-36` PF (p = 0.334), Bodily Pain (p = 0.856), and `HADS-D` (p = 0.347); Appendix S1.2 advised *"jogging or swimming"* |

## What holds up and limits

Authors note *"Retrospectively registered"*, share Appendix S3 (PP) and Appendix S4 (covariate-adjusted ITT, -2.63, p = 0.005) openly, and disclose *"participants and practitioners were not blinded"*, *"all endpoints were patient-reported"*, *"dropout was higher in the control group"*, and an `SF-36` *"ceiling effect"*. Observed PP (-2.20, p = 0.034) and covariate-adjusted ITT (-2.63, p = 0.005) remain below p = 0.05, though sensitive to realistic missing-not-at-random (MNAR) departures in the 14 control dropouts. Without raw data, the MICE code behind collapsed variances and baseline `PSQI` Sleep Efficiency cannot be inspected, and this audit checks methodology rather than efficacy. At 80% power (two-sided alpha = 0.05) on randomized sizes (55 vs 55), minimum detectable effect (MDE80) is about 0.5 standard deviations (SD).

## Questions for the authors

1. How did MICE predictive mean matching (excluding baseline outcomes) impute the 14 control dropouts at 4-week `CFQ-11` 18.51 and near-constant integer `PSQI` subscales?
2. Why is baseline Tuina `PSQI` Sleep Efficiency sum of squared deviations smaller in ITT (max SS 31.60) than in PP (SS > 39), and why do both arms print identical baseline `HADS-D` (7.49 ± 3.82)?
3. Given 0 of 7 `PSQI` subscales pass Bonferroni (0.00714) in PP (`Sleep Duration` p = 0.010), should Results stating PP *"largely mirrored"* ITT sleep duration be corrected?
4. Could the de-identified dataset and R `mice` / ANCOVA script be shared under controlled access?

## Reproduce

Runs cold in ~1 s (~110 MiB peak memory), downloading `PMC12952015` XML and `MOESM2` live. Zero Tuina dropouts below five, Tuina PP counts, back-solvable attrition p-values, implied Tuina dropout values, small Table 1 cells, small adverse events, or emails are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python wang-2026-jtm-tuina-cfs-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
