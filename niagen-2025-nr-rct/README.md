# Niagen / Nicotinamide Riboside Long COVID RCT Audit (`NCT04809974`)

ClinicalTrials.gov v2 and paper audit of
[`NCT04809974`](https://clinicaltrials.gov/study/NCT04809974) (N = 72 screened,
58 randomized 2:1 to 37 `NR-NR` [2,000 mg/d x 20 wk] vs 21 `PBO-NR` [10 wk
placebo, then 10 wk NR]) and Wu et al., *eClinicalMedicine* (2025,
[`PMC12675013`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12675013/)), in
6-trial ClinicalTrials.gov v2 context (N = 1,707). Research use only; not
clinical advice.

## Summary

Wu et al. tested high-dose nicotinamide riboside (2,000 mg/day of Niagen, a
vitamin B3 precursor) in 58 randomized adults with Long COVID to see whether
raising NAD+ improved cognition and fatigue. Although blood NAD+ rose 2.6 to
3.1 times baseline, all 14 primary cognitive tests and every symptom scale
showed no statistically significant advantage over placebo during the 10-week
randomized period. Cross-checking the paper against ClinicalTrials.gov reveals
two issues behind its exploratory within-group framing: participants assigned
to Niagen dropped out more than three times as often as those starting on
placebo (59.5% vs 19.0%, p = 0.0054), and during Weeks 10–20 the arm staying on
Niagen worsened numerically in fatigue (+3.44 points) while the arm newly
starting open-label Niagen improved (-4.28 points; difference +7.72, p = 0.0037).

## Main findings

Across the 10-week blinded phase, none of the 14 primary cognitive outcomes
(`ECog`, `RBANS`, `TMT-B`) or symptom scales (`FSS`, `BDI`, `BAI`) favored
Niagen. On `ECog Total`, placebo improved numerically more than Niagen (-0.214
vs -0.104, Hedges' g = +0.292, p = 0.343) and numerically led on 6 of 7 `ECog`
subscales. Fatigue (`FSS`) did not differ significantly between arms (-3.400 vs
-0.389, Welch p = 0.239; published mixed-model p = 0.59).

Visit-level ClinicalTrials.gov counts show asymmetric dropout across every
milestone, contradicting the Discussion's claim that dropouts appeared random.
By Visit 1 (Week 5), 21.6% (8 of 37) of `NR-NR` had dropped out versus 0.0%
(0 of 21) on placebo (Fisher p = 0.0413). By Visit 4 (Week 20), dropout reached
51.4% (19 of 37) vs 14.3% (3 of 21, p = 0.0057), and overall `NOT COMPLETED`
was 59.5% vs 19.0% (risk ratio 3.12, p = 0.0054).

In the open-label crossover phase (Weeks 10–20), blood NAD+ stayed high in
`NR-NR`, yet fatigue worsened numerically by +3.44 points (95% CI -1.07 to
+7.96, p = 0.13, n = 18 of 25), whereas `PBO-NR` participants newly starting NR
improved by -4.28 points (between-arm diff +7.72, p = 0.0037) — the pattern
expected from open-label expectation. Algebraic reconstruction confirms the
paper's pooled exploratory "first 10 weeks of NR" figures (n = 43) equal the
weighted average of `NR-NR` Weeks 0–10 (n = 25) and `PBO-NR` Weeks 10–20
(n = 18), omitting both concurrent placebo and the `NR-NR` Week 10–20 rebound.

### Dropout milestones and primary/fatigue outcomes (`NCT04809974`)

| Milestone or outcome | `NR-NR` (N = 37) | `PBO-NR` (N = 21) | Effect [95% CI] | Two-tailed p |
|---|---:|---:|---:|---:|
| Dropout by Visit 1 (Wk 5) | 8/37 (21.6%) | 0/21 (0.0%) | RR 9.84 [0.60, 162.4] | 0.0413 |
| Dropout by Visit 2 (Wk 10) | 12/37 (32.4%) | 3/21 (14.3%) | RR 2.27 [0.72, 7.14] | 0.2120 |
| Dropout by Visit 4 (Wk 20) | 19/37 (51.4%) | 3/21 (14.3%) | RR 3.59 [1.20, 10.73] | 0.0057 |
| Overall `NOT COMPLETED` | 22/37 (59.5%) | 4/21 (19.0%) | RR 3.12 [1.24, 7.84] | 0.0054 |
| `ECog Total` Wk 0 -> 10 (↓) | -0.104 ± 0.370 (25) | -0.214 ± 0.370 (18) | g = +0.292 [-0.32, +0.90] | 0.3425 |
| `RBANS` Sum Wk 0 -> 10 (↑) | +10.600 ± 29.819 (25) | +10.000 ± 23.314 (18) | g = +0.022 [-0.58, +0.63] | 0.9414 |
| `FSS` Wk 0 -> 10 RCT (↓) | -3.400 ± 7.708 (25) | -0.389 ± 8.417 (18) | g = -0.369 [-0.98, +0.24] | 0.2389 |
| `FSS` Wk 10 -> 20 (↓) | +3.444 ± 9.083 (18) | -4.278 ± 4.775 (18) | g = +1.041 [+0.34, +1.74] | 0.0037 |

## What holds up and limits

Credit goes to Wu et al. for clearly stating in the Abstract and Results that
all randomized between-group tests were null (`ECog`/`RBANS`/`TMT-B`
p = 0.47–0.74, `FSS` p = 0.59, `PSQI` p = 0.69, `BAI` p = 0.84, `BDI` p = 0.20),
that within-`PBO-NR` crossover tests were null (`FSS` p = 0.11), and that the
pooled single-arm check was post-hoc. With 43 completers at Week 10 and 36 at
Week 20, power is modest, and `NR-NR`'s Week 10–20 CI (-1.07 to +7.96) crosses
zero amid attrition from 25 to 18.

## Questions for the authors

1. Given 3.12x higher overall dropout in `NR-NR` (p = 0.0054) and 21.6% vs 0.0%
   early dropout by Week 5 (p = 0.0413), what tolerability or eligibility
   factors drove early discontinuation?
2. Why did fatigue worsen numerically (+3.44 `FSS` points) during Weeks 10–20
   on continued NR while blood NAD+ stayed high, and how do missing-not-at-random
   models affect the estimates?

## Reproduce

Fetches live data from ClinicalTrials.gov v2 and `PMC12675013` JATS XML:

```bash
python niagen-2025-nr-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```

See [DETAILS.md](DETAILS.md) for registry dropout reasons, algebraic
reconstruction of pooled post-hoc means, `TMT-B`/`BDI`/`BAI` numbers, and the
6-trial ClinicalTrials.gov v2 context table.
