# Detailed Verification Notes: Niagen / NR Long COVID RCT (`NCT04809974`)

Full secondary endpoint numbers, algebraic reconstruction of pooled post-hoc
means, dropout reasons, and 6-trial ClinicalTrials.gov v2 context supporting
[README.md](README.md). Research use only; not clinical advice.

## Dropout Reasons and Secondary Endpoints (`NCT04809974`)

- **CT.gov dropout reasons (`NR-NR` vs `PBO-NR`):** Met exclusion criteria
  8 vs 2; Withdrawal by subject 5 vs 0; Lost to follow-up 5 vs 1; Adverse event
  4 vs 1. Note: "Week 5" and "Week 20" correspond to ClinicalTrials.gov
  Visits 1 and 4.
- **Additional Week 0 -> 10 endpoints (n = 25 vs n = 18):**
  - `Trail-Making-Test B` (primary; lower better): -10.164 ± 21.456 vs
    -6.574 ± 14.272, Hedges' g = -0.187 [-0.79, +0.42], Welch p = 0.5140.
  - `BDI` Depression: -1.360 vs +0.167, Hedges' g = -0.268, Welch p = 0.3839.
  - `BAI` Anxiety: -0.840 vs -1.333, Hedges' g = +0.069, Welch p = 0.8183.
- **Exact algebraic reconstruction of `PMC12675013` pooled "first 10 weeks of
  NR" (n = 43 = 25 `NR-NR` Wk 0–10 + 18 `PBO-NR` Wk 10–20):**
  - `FSS`: `(25 x -3.400 + 18 x -4.278) / 43 = -3.768` -> matches published
    `Δ = -3.77` (omitting `NR-NR` Wk 10–20 +3.444 and concurrent placebo).
  - `BDI`: `(25 x -1.360 + 18 x -2.111) / 43 = -1.674` -> matches published
    `Δ = -1.67`.
  - `ECog Total`: `(25 x -0.104 + 18 x -0.147) / 43 = -0.122` -> matches
    published `Δ = -0.12` (smaller than Placebo's own -0.214).

## 6-Trial 2025–2026 ClinicalTrials.gov v2 Long COVID Context (N = 1,707)

All 6 trials in this companion check are null on their primary endpoint:

| Trial (`NCT`, enrolled N) | Intervention | Live CT.gov v2 primary outcome | Key audit finding |
|---|---|---|---|
| RECOVER-VITAL (`NCT05965726`, 964) | Paxlovid 25d/15d vs Ritonavir+PBO | 3/3 clusters null (25d RD -4.28 pp, p = 0.244; 15d -0.38 pp, p = 0.919) | 25d Paxlovid trends worse on exercise/autonomic clusters |
| LAU-7b ESSOR (`NCT05999435`, 272) | Fenretinide 3-cyc/1-cyc vs PBO | Null (`SF-36 PCS` Wk 12 g = -0.102, p = 0.501); 0/268 sustained recovery | Outcome #15 denominator bug: ITT 91 vs 90 instead of 8 vs 9 responders (p = 1.04e-5 vs true 0.191) |
| Ensitrelvir PREVAIL-LC (`NCT06161688`, 40) | Ensitrelvir 5d vs PBO | Null (`PROMIS-29 Phys` Day 10 g = +0.496, p = 0.118) | Null across physical, QoL, and walk endpoints |
| Niagen / NR (`NCT04809974`, 72 / 58 rand) | NR 2,000 mg/d vs PBO | Null (`ECog Total` g = +0.292, p = 0.343; `FSS` g = -0.369, p = 0.239) | 3.12x dropout (p = 0.0054) + Wk 10–20 continued-NR vs new-NR divergence (+7.7, p = 0.004) |
| RECOVER-NEURO (`NCT05965739`/`NCT05965752`, 328) | BrainHQ +/- CoRE / tDCS vs Ctrl | Null (`ECog2`: BrainHQ g = 0.000, CoRE +0.323 p = 0.073, tDCS 0.000) | 1-decimal CT.gov rounding on `CogState` can create spurious g if parsed uncritically |
| Home tDCS (`NCT05092516`, 31) | Active vs Sham Home tDCS | Null (Inhibitory Control Post g = +0.201, p = 0.635) | Null across post-treatment cognitive and EEG endpoints |
