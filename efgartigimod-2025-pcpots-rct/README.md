# Efgartigimod (`NCT05633407` & `NCT05918978`) — Anti-FcRn IgG-Depletion RCT in Post-COVID POTS

ClinicalTrials.gov v2 audit of triple-blind Phase 2 trial
[`NCT05633407`](https://clinicaltrials.gov/study/NCT05633407) (N = 53: 36
efgartigimod 10 mg/kg IV weekly x 24 wk vs 17 placebo; posted 2025-05-23),
terminated open-label extension
[`NCT05918978`](https://clinicaltrials.gov/study/NCT05918978) (N = 33), and
companion POTS immunoglobulin trials (`NCT03919773` IVIG, `NCT06524739`
`IgPro20`). Research use only; not clinical advice.

## Summary

One autoimmune hypothesis holds that circulating IgG autoantibodies drive
Post-COVID POTS, motivating clinical trials of drugs that rapidly clear IgG
from the blood. In `NCT05633407`, a triple-blind Phase 2 trial of 53 people
with Post-COVID POTS, weekly intravenous efgartigimod cut total blood IgG by
69.3% versus a 5.9% rise on placebo (p < 1e-12), yet the ClinicalTrials.gov
record posted zero between-arm statistical tests. Computing exact two-tailed
tests from the posted tables shows no statistically significant clinical
difference on any of 7 endpoints (p = 0.32 to 0.78; 4 numerically favoring
drug, 3 favoring placebo), alongside 3.3x more missing Week-24 primary scores
on efgartigimod (38.9% vs 11.8%, p = 0.058). For `COMPASS-31`, an added benefit
larger than ~10 points is excluded, whereas wider `MaPS` intervals and unposted
vital signs leave smaller or antibody-defined effects open.

## Main findings

Efgartigimod clearly engaged its pharmacodynamic target across 24 weeks,
lowering total IgG by -69.34% (n = 27) vs +5.87% on placebo (n = 14; diff
-75.21 pp, Hedges' g = -8.14, p < 1e-12). Across all 7 clinical endpoints, both
arms improved substantially without a significant between-arm difference. On
co-primary `COMPASS-31`, placebo improved slightly more (-15.96 vs -14.37,
diff +1.59, 95% CI -9.74 to +12.91, p = 0.776), while `MaPS` leaned numerically
toward efgartigimod (-23.50 vs -19.80, diff -3.70, CI -22.20 to +14.80,
p = 0.685). Secondary endpoints (`PROMIS Fatigue 8a`, `PROMIS Cognitive 6a`,
1-week and 2-week `PGI-S`, `PGI-C`) were likewise split and non-significant
(p = 0.315 to 0.743).

Two registry features complicate interpretation. First, although 31 of 36
efgartigimod patients completed the study (27 with Week-24 IgG, 26 with
`PGI-C`), only 22 of 36 (61.1%) had Week-24 `COMPASS-31` and `MaPS` scores vs
15 of 17 (88.2%) on placebo (OR = 4.77, Fisher p = 0.0582). Second, in the
terminated open-label extension (`NCT05918978`, 1 of 33 completed; Week-24
scores for 6–7 of 13 switched participants from extension Day 1), continuous
symptom scores did not improve (`COMPASS-31` +8.45, p = 0.263; `MaPS` +10.30,
p = 0.358; continued drug +13.61), while 5 of 5 switched participants rated
`PGI-C` improved — too few observations to interpret.

### `NCT05633407` Week-24 target engagement and clinical endpoints

| Endpoint (`NCT05633407`) | Efgartigimod (n) | Placebo (n) | Diff [95% CI] | Two-tailed p | g / OR |
|---|---:|---:|---:|---:|---:|
| Total IgG % change (PD) | -69.34% ± 6.06% (27) | +5.87% ± 13.14% (14) | -75.21 [-83.06, -67.36] | < 1e-12 | g = -8.14 |
| `COMPASS-31` (primary) | -14.37 ± 15.25 (22) | -15.96 ± 17.30 (15) | +1.59 [-9.74, +12.91] | 0.7759 | g = +0.10 |
| `MaPS` (primary) | -23.50 ± 25.87 (22) | -19.80 ± 27.75 (15) | -3.70 [-22.20, +14.80] | 0.6854 | g = -0.14 |
| `PROMIS Fatigue 8a` | -9.50 ± 8.77 (22) | -7.00 ± 9.40 (15) | -2.50 [-8.77, +3.77] | 0.4212 | g = -0.27 |
| `PROMIS Cognitive 6a` (↑) | +3.90 ± 9.58 (22) | +6.70 ± 9.74 (15) | -2.80 [-9.42, +3.82] | 0.3943 | g = -0.28 |
| `PGI-S` improved (1-wk) | 45.5% (10/22) | 53.3% (8/15) | -7.9 pp | 0.7431 | OR = 0.73 |
| `PGI-S` improved (2-wk) | 54.5% (12/22) | 33.3% (5/15) | +21.2 pp | 0.3152 | OR = 2.40 |
| `PGI-C` improved | 65.4% (17/26) | 53.3% (8/15) | +12.1 pp | 0.5170 | OR = 1.65 |
| Missing Wk-24 primary | 38.9% (14/36) | 11.8% (2/17) | +27.1 pp | 0.0582 | OR = 4.77 |

## What holds up and limits

Posting full summary tables for both `NCT05633407` and `NCT05918978` provides
clear transparency ahead of publication, and IgG depletion is unambiguous.
With 22 vs 15 Week-24 primary completers and no baseline-adjusted model posted,
`COMPASS-31` excludes benefits larger than ~10 points, whereas `MaPS` (-22.20
to +14.80) cannot exclude a large benefit. Standing heart rate, orthostatic
vitals, and autoantibody-stratified outcomes are not posted on ClinicalTrials.gov.

## Questions for the authors

1. Why did 9 of 31 efgartigimod study completers lack Week-24 `COMPASS-31` and
   `MaPS` scores, and what are the full intention-to-treat estimates across all
   53 randomized patients?
2. Will the sponsor publish the pre-specified statistical model and objective
   standing heart-rate or tilt hemodynamics?
3. Did baseline GPCR or autonomic autoantibody titers predict clinical response
   among participants with ~70% IgG reduction?

## Reproduce

Runs in ~2 seconds on a live fetch from ClinicalTrials.gov v2:

```bash
python efgartigimod-2025-pcpots-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```

See [DETAILS.md](DETAILS.md) for `NCT05918978` extension details and companion
POTS IVIG (`NCT03919773`), SubQ `IgPro20` (`NCT06524739`), and blinded
IgG-clearance RCT context.
