# Melián-Ortíz et al. (2025): Long COVID NESA Neuromodulation Pilot Audit

Paper: Alberto Melián-Ortíz, Eduardo Zurdo-Sayalero, Sara Perpiñá-Martínez, Antonio Delgado-Lacosta, Carmen Jiménez-Antona, Josué Fernández-Carnero, and Sofía Laguarta-Val, *Brain Sciences* (May 16, 2025; vol. 15, issue 5, 510), [DOI 10.3390/brainsci15050510](https://doi.org/10.3390/brainsci15050510) (`PMC12110344`, PMID 40426680; ClinicalTrials.gov `NCT05681455`).  
Public data: `PMC12110344` XML (full text and Tables 1–3) and ClinicalTrials.gov v2 JSON (`NCT05681455`). Individual-level trial data are not publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — both Abstract headline outcomes cite means absent from Table 2, the only claimed between-group p < 0.05 (SDNN F = 0.302, p = 0.021) is mathematically impossible (true p = 0.591), and all ten clinical symptom scales are null.

## Summary

Melián-Ortíz and colleagues ran a triple-blind sham-controlled pilot trial of non-invasive superficial neuromodulation (NESA) in women with Post-COVID-19 Condition (16 women completed and were analyzed: 9 active, 7 sham, or 26.7% of the 60-participant target). Although the Abstract highlights significant active-arm improvements in heart-rate variability (SDNN, rising from 30.42 to 39.11 ms versus 31.88 to 28.73 ms in controls, p < 0.05) and cervical pressure pain threshold (PPT C5–C6, 2.1 to 3.5 kg/cm² with controls *"stable"*, p = 0.032), neither set of numbers appears anywhere in the paper: Table 2 shows SDNN tripling mid-trial in both arms (49.06 to 149.52 to 69.68 ms vs 84.65 to 185.78 to 42.26 ms) and PPT C5–C6 rising almost identically in active and sham arms (+0.44 vs +0.40 kg; Time × Group p = 0.916, Inter Group p = 0.844). Checking all 51 repeated-measures ANOVA F-tests across Tables 2 and 3 shows that the sole printed between-group p < 0.05 (`SDNN` Inter Groups F = 0.302, p = 0.021) is mathematically impossible (exact F(1, 14) gives p = 0.591; minimum possible p = 0.583 for any error degrees of freedom). Zero of 10 clinical symptom scales show any treatment effect, and zero of 17 group-by-time tests pass a 5% false-discovery rate (FDR), while the Conclusions section candidly notes that active benefit over sham was not confirmed.

## Main findings

| Check (`PMC12110344` XML & `NCT05681455`) | Paper reported | Public-file audit |
|---|---|---|
| Abstract vs Table 2 (`SDNN` and `PPT C5–C6`) | Abstract: `SDNN` 30.42 → 39.11 vs 31.88 → 28.73 ms (p < 0.05); `PPT C5–C6` 2.1 → 3.5 kg/cm², controls stable (p = 0.032) | Abstract numbers appear nowhere in the paper; Table 2 shows `SDNN` 49.06 → 149.52 → 69.68 vs 84.65 → 185.78 → 42.26 ms (~3× mid-trial spikes in both arms) and `PPT C5–C6` 1.43 → 1.87 vs 1.52 → 1.92 kg (p = 0.032 is pooled Time; Time × Group p = 0.916, Inter Group p = 0.844) |
| Exhaustive 51-cell RM-ANOVA verification | Tables 2–3 print 51 F/p pairs and 34 partial eta-squared values (`SDNN` Inter Group p = 0.021) | 46 of 51 match exact p at df = (1, 14) / (2, 28) (44 of 51 match both p and eta-squared); `SDNN` Inter Group F = 0.302, p = 0.021 is mathematically impossible (true p = 0.591, min possible 0.583) and `PPT tibial` Inter Group F = 0.344, p = 0.064 is impossible (true p = 0.567), plus 5 further F, p, or eta-squared mismatches |
| Clinical symptom scales & 5% FDR | Fatigue (`MFIS`), sleep (`PSQI`), and 8 `SF-36` subscales across 17 outcomes | 0 of 17 Inter Group tests pass p < 0.05 after fixing `SDNN`; 0 of 10 clinical symptom scales show Time × Group (MFIS p = 0.846, PSQI p = 0.128, SF-36 p = 0.089–0.839) or Inter Group benefit (p = 0.129–0.978); 0 of 17 Time × Group tests pass 5% FDR (min q = 0.068; nominal Cortisol p = 0.008 favors sham at T2) |
| Recruitment, text errors & registry | Target N = 60 (*"33 per group"* = 66); 2-month follow-up; `NCT05681455` | 16 analyzed (26.7% of target); `NCT05681455` lists status `UNKNOWN`, estimated N = 24, 1-year timeframe, and `EuroQol-5D` (absent from paper); body text misstates `PPT D5–D6` Time × Group (Table 2 p = 0.580) and quotes HR p = 0.193 as `rMSSD` (Table 2 p = 0.411) |

## What holds up and limits

The authors deserve credit for implementing a triple-blind sham-controlled design using manufacturer-coded devices, acknowledging that target enrollment (N = 60) was not reached and that multiple-testing adjustments were omitted, and writing a candid Conclusions section stating that *"the findings do not confirm that non-invasive neuromodulation ... had a specific positive influence on these changes"* and noting possible placebo effects. At 9 versus 7 participants, the two-sided minimum detectable effect at 80% power (MDE80, alpha = 0.05) is 1.52 standard deviations (SD) nominally and 2.29 SD under Bonferroni adjustment across 17 outcomes, so this pilot leaves small or moderate treatment effects open.

## Questions for the authors

1. Where did the Abstract's `SDNN` (30.42 → 39.11 vs 31.88 → 28.73 ms) and `PPT C5–C6` (2.1 → 3.5 kg/cm²) means originate given that they do not match Table 2?
2. Can the authors verify the raw ANOVA output for `SDNN` Inter Groups (F = 0.302, printed p = 0.021 vs exact F(1, 14) p = 0.591) and `PPT tibial` Inter Groups (F = 0.344, printed p = 0.064 vs exact p = 0.567), as well as the five other F, p, and partial eta-squared discrepancies in Tables 2 and 3?
3. Were the roughly threefold mid-intervention (`T1`) spikes in `SDNN` (150–186 ms) and `rMSSD` (188–244 ms) screened for portable-ECG artifact, and were the registered `EuroQol-5D` and 1-year follow-up outcomes collected?
4. Could the de-identified individual-level trial dataset and analysis syntax be shared under controlled access?

## Reproduce

Runs cold in about 1 second (~192 MiB peak memory), downloading `PMC12110344` XML and ClinicalTrials.gov `NCT05681455` JSON live and auditing all 51 RM-ANOVA cells. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python melian-ortiz-2025-brainsci-nesa-longcovid/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
