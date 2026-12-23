# Cossu, Kalcev, Carta et al. (2025): Heart Rate Variability Biofeedback Trial in Long COVID Audit

Paper: Giulia Cossu, Goce Kalcev, Diego Primavera, Stefano Lorrai, Alessandra Perra, Alessia Galetti, Roberto Demontis, Enzo Tramontano, Fabrizio Bert, Roberta Montisci, Alberto Maleci, Pedro José Fragoso Castilla, Shellsyn Giraldo Jaramillo, Peter K. Kurotschka, Nuno Barbosa Rocha, and Mauro Giovanni Carta, *Journal of Clinical Medicine* (Jul 29, 2025; vol. 14, issue 15, 5363), [DOI 10.3390/jcm14155363](https://doi.org/10.3390/jcm14155363) (`PMC12347631`, PMID 40806985; [`NCT05793736`](https://clinicaltrials.gov/study/NCT05793736)).  
Public data: `PMC12347631` XML (Tables 1–2 and text) and ClinicalTrials.gov v2 API (`NCT05793736`). No individual-level data are publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — the reported severe-fatigue gain (H = 4.083, p = 0.043) and trend test (p < 0.0001) disagree with Table 2 and exact small-sample tests, while all six registered cognitive primaries and the 9-week follow-up are omitted.

Table 1 copies fatigue means onto the depression row (impossible under its cut-off), Section 3.4 pastes baseline statistics into follow-up prose, and the pooled Total row repeats the same 17 people five times.

## Summary

Cossu and colleagues ran a non-randomized feasibility trial of heart-rate variability biofeedback (HRV-BF) versus usual care in Long COVID (17 analyzed: 8 experimental, 9 control), headlining severe-fatigue improvement (Kruskal–Wallis H = 4.083, p = 0.043) and a binomial trend test (p < 0.0001). Auditing the published XML and `NCT05793736` identifies five structural problems: Table 1 prints identical Brief Fatigue Inventory (`BFI`) and Patient Health Questionnaire-9 (`PHQ-9`) values (impossible given the control `PHQ-9 > 10` proportion); Section 3.4 prose and Table 2 Depression copy baseline `T0` statistics verbatim; an exact 5-outcome binomial test gives two-sided p = 0.0625; Severe Fatigue yields uncorrected H = 3.169 (p = 0.075), exact Mann–Whitney U p = 0.093, and exact 2×3 Fisher p = 0.062 alongside baseline imbalance and row-sum errors; and `NCT05793736` (submitted 47 days late) omits all six cognitive primary tests and the 9-week `T2` follow-up promised in Methods.

## Main findings

| Check (`PMC12347631` XML & `NCT05793736`) | Paper reported | Public-file audit |
|---|---|---|
| Table 1 `PHQ-9` vs `BFI` copy-paste | Both print 6.44 ± 1.94 vs 6.36 ± 1.29 and Shapiro–Wilk 0.850, 0.430 | Impossible for `PHQ-9` (0–27): the control proportion above `PHQ-9 > 10` forces a mean strictly above 6.36 and an SD above 3.0 (> 2× printed 1.29) |
| Baseline `T0` stats pasted into `T1` | Section 3.4 reports post-trial H and p; Table 2 Depression prints 0.079 / 0.701 | All 4 secondary `T1` stats in Section 3.4 (0.079/0.701, 0.194/0.658, 0.007/0.929, 0.175/0.894) copy Table 1 verbatim, and Table 2 Depression retains `T0` (recomputed uncorr H = 1.333, p = 0.248; Fisher 0.329) |
| Severe Fatigue, Total & binomial test | Fatigue H = 4.083, p = 0.043; Total 4.136, p = 0.041; binomial p < 0.0001 | Uncorrected KW matching Anxiety (0.231), H-QoL (0.836), Pain (0.188), and Total (4.137) gives Fatigue H = 3.169, p = 0.075; exact MWU p = 0.093, exact 2×3 Fisher p = 0.062 (tie-corrected KW 0.026); baseline-adjusted Fisher tests are null (p = 0.29–0.49); Total is 5× pseudoreplicated; 5/5 binomial p = 0.0625 (p < 0.0001 needs >= 14/14); control rows sum to 91.11% and 100.8% |
| Retrospective `NCT05793736` & omissions | *"Phase II Controlled Feasibility Trial"*; Methods promises `T0`, `T1`, and 9-week `T2` | Submitted 47 days late (2023-03-21 vs 2023-02-02), `NON_RANDOMIZED` (`DEVICE_FEASIBILITY`), Long COVID only; 0 of 6 cognitive primaries (Matrix, TMT, Digit Span, Stroop, FAB, Rey) and no `T2` appear in Results or Table 2 |

## What holds up and limits

In Discussion, the authors candidly state that *"the present study was not powered to evaluate the clinical efficacy of HRV-BF, but rather to assess its feasibility and acceptability"* and that cutoff-based changes *"should be considered purely exploratory and descriptive, not inferential."* It is also fair to note that an asymptotic tie-corrected Kruskal–Wallis test on Table 2's Severe Fatigue distribution gives p = 0.026, though exact small-sample tests (MWU p = 0.093, 2×3 Fisher p = 0.062) and baseline-adjusted Fisher checks (p = 0.29 to 0.49) are non-significant because baseline severe fatigue was twice as common in the experimental arm. At 80% power (two-sided alpha = 0.05), the 80% minimum detectable effect (MDE80) for 8 versus 9 participants is about 1.5 standard deviations (SD), so smaller effects cannot be ruled out.

## Questions for the authors

1. Which values are right for baseline `PHQ-9` in Table 1, post-trial secondary outcomes in Section 3.4 and Table 2, and the Severe Fatigue Kruskal–Wallis statistic (printed 4.083 vs uncorrected 3.169)?
2. How was the Abstract's five-outcome binomial p < 0.0001 computed when five of five outcomes give exact two-sided p = 0.0625?
3. Why were all six registered cognitive primary outcomes on `NCT05793736` and the 9-week `T2` follow-up described in Methods omitted from Results?
4. Could the de-identified continuous `T0`, `T1`, and `T2` outcome data be shared under controlled access?

## Reproduce

Runs in ~1 s (~106 MiB peak memory), downloading `PMC12347631` XML and `NCT05793736` JSON directly and computing aggregate test statistics in memory. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python cossu-2025-jcm-hrv-biofeedback-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
