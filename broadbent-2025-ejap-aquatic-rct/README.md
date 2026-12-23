# Broadbent et al. (2025): 6-Month Aquatic Exercise RCT in ME/CFS Audit

Paper: Suzanne Broadbent, Sonja Coetzee, Angela Calder, and Rosalind Beavers, *European Journal of Applied Physiology* (Apr 5, 2025; vol. 125, issue 9, 2515–2528), [DOI 10.1007/s00421-025-05759-5](https://doi.org/10.1007/s00421-025-05759-5) (`PMC12423189`, PMID 40186656; [`ACTRN12618001683224`](https://www.anzctr.org.au/Trial/Registration/TrialReview.aspx?ACTRN=12618001683224)).  
Public data: `PMC12423189` XML (Tables 1–3, Figures 1–4, and text), `MOESM1`/`MOESM2`, and ANZCTR registry record `ACTRN12618001683224`. No individual-level data are publicly deposited.  
Research use only; not clinical advice.

**Verdict:** **Not supported** — the Abstract headlines seven within-intervention pre-post p-values as randomized trial gains, yet 0 of 22 physical and physiological post-trial outcomes favor aquatic exercise over usual-care controls, and the prospectively registered primary outcome `SF-36` is omitted from Results.

Widespread percentage-change arithmetic errors and sign flips appear across Tables 2–3, and the analyzed sample has only 27.7% power for the paper's stated medium effect size (d = 0.50), though omitted group-by-time interactions could reach p < 0.05 on three baseline-imbalanced secondary outcomes if pre-post correlation is high.

## Summary

Broadbent and colleagues ran a 6-month open-label randomized controlled trial (RCT) of self-paced aquatic exercise versus usual care in 32 analyzed adults with myalgic encephalomyelitis/chronic fatigue syndrome (ME/CFS; 17 intervention, 15 control), headlining seven within-intervention pre-to-post p-values in the Abstract. Independent recomputation of all 22 physical and physiological outcomes in Tables 2–3 shows that none favors the intervention between groups post-trial (6-minute walk test, `6MWT`, p = 0.381; Sit-to-Stand p = 0.609; peak expiratory flow, `PEF`, p = 0.161; diastolic blood pressure, `DBP`, p = 0.600; the only p < 0.05 favors controls on Sit–Reach, p = 0.034; 0 of 22 pass 5% Benjamini–Hochberg false-discovery rate, FDR). Unblinded `FACIT` fatigue shows post p = 0.003 with a visible baseline gap (q = 0.078 across 26 post tests), while `HADS` post medians match (13 vs 13). Prospectively registered primary outcome `SF-36` is collected per Methods yet completely absent from Results and Discussion, and Tables 2–3 contain multiple percentage and sign-flip errors.

## Main findings

| Check (`PMC12423189` XML & `ACTRN12618001683224`) | Paper reported | Public-file audit |
|---|---|---|
| Post-trial between-group outcomes (17 vs 15) | Abstract headlines 7 within-INT p-values (`6MWT`, Sit-to-Stand, `PEF`, `DBP`, `FACIT`, `HADS`) | 0 of 22 physical/physiological post tests favor INT (`6MWT` p = 0.381, Sit-to-Stand 0.609, `PEF` 0.161, `DBP` 0.600; Sit–Reach 0.034 favors CON; 0/22 pass 5% FDR, min q = 0.746); `HADS` post medians match (13 vs 13); unblinded `FACIT` p = 0.003 gives q = 0.078 across 26 post tests |
| Omitted Group × Time interaction check | Methods mentions repeated-measures GLM; no interaction p printed | Change-score difference-in-differences (DiD) for `6MWT` (+34.2 m) stays null even at r = 0.85 (p = 0.112); Sit-to-Stand (+5.7), `PEF` (+1.3), and `DBP` (-6.6) reach p < 0.05 if r >= 0.70 (p = 0.026, 0.011, 0.030), though Sit-to-Stand and `DBP` had baseline gaps |
| Registry `ACTRN12618001683224` & power | Registered RCT; claims intention-to-treat and 80% power for d = 0.50 | Registered primary `SF-36` (collected per Methods) is omitted from Results/Discussion along with daily diaries; ANZCTR states IPD will not be shared (no consent), contradicting *"supplied upon request"*; power for d = 0.50 is 27.7% |
| Arithmetic, sign flips & text conflicts | `DBP` INT -4.8%; Weight/BMI +0.1%; `FVC/FEV1` CON -0.004%; HADS Dep 0.010 vs 0.021 | `DBP` INT is -10.45%; Weight/BMI are +0.80%–+1.44%; `FVC/FEV1` (`FEV1/FVC %`) CON is -0.38% (100× error); 3 decreases flip sign (-17.6%, -14.8%, -5.3% printed positive); Sit–Reach CON is +530% (printed +430%); Anxiety is 37.5% vs 28.1% |

## What holds up and limits

The trial was prospectively registered (`ACTRN12618001683224`), within-intervention walking distance rose +53.8 m (versus +19.6 m in controls), and the authors note the small sample size and wide variance. Without individual scores, baseline-adjusted analysis of covariance (ANCOVA) and interaction tests cannot be re-run; three secondary measures (Sit-to-Stand, `PEF`, `DBP`) could reach unadjusted p < 0.05 under high pre-post correlation, while primary `6MWT` stays null even at r = 0.85. At 80% power (two-sided alpha = 0.05), the 80% minimum detectable effect (MDE80) for 17 versus 15 participants is about 1.0 standard deviation (SD).

## Questions for the authors

1. What were the repeated-measures Group × Time interaction (or baseline-adjusted ANCOVA) p-values for `6MWT`, Sit-to-Stand, `PEF`, `DBP`, `FACIT`, and `HADS`, and how many survive false-discovery adjustment across all trial outcomes?
2. Why was the prospectively registered primary outcome `SF-36` omitted from Results and Discussion despite being administered pre- and post-intervention per Methods?
3. Which versions of the percentage changes (including `DBP` -4.8% vs -10.45%, Weight/BMI +0.1%, `FVC/FEV1` -0.004%, and the three sign flips) and HADS Depression p-value (0.010 vs 0.021) are right?
4. Could de-identified baseline and follow-up outcome tables be shared under controlled access, reconciling the paper's data-sharing statement with `ACTRN12618001683224`?

## Reproduce

Runs in ~3 s (~107 MiB peak memory), downloading `PMC12423189` XML and `ACTRN12618001683224` directly. No small counts or range ends are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python broadbent-2025-ejap-aquatic-rct/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
