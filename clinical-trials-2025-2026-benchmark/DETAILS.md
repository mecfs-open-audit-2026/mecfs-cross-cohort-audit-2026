# Detailed Verification Notes: 2025–2026 Blinded ME/CFS and Long COVID RCT Benchmark

This document holds the full inclusion rules, upstream source links, secondary
registry checks, benchmark trial breakdowns, and separate unblinded/single-blind
comparator audits summarized in [README.md](README.md). Research use only; not
clinical advice.

## Inclusion Rules and Upstream Sources

### Selection Rule

- **ClinicalTrials.gov v2 blinded trials (18 trials, N = 2,731 enrolled):**
  Interventional, randomized, double-, triple-, or quadruple-masked clinical
  efficacy trials targeting ME/CFS, Long COVID, or PASC whose primary results
  were first posted to ClinicalTrials.gov from January 1, 2025 onward. Excludes
  feasibility-only `NCT05946551`, platform master records `NCT05595369` and
  `NCT06305780`, non-target POTS trials, non-randomized or single-arm studies,
  and unblinded, single-blind, or active-dose comparator trials audited
  separately below.
- **Published or preprint blinded benchmarks (6 trials, N = 671 enrolled):**
  Six major 2025–2026 blinded or sham-controlled efficacy trials whose primary
  results appeared in journals or preprints rather than on ClinicalTrials.gov.
  No trial is double-counted (`NCT05877508`, `AER002`, N = 36, `masking = DOUBLE`
  is Trial #14 of the 18 posted trials).

### Companion Deep-Audit Modules

- [`aer002-2026-natcommun-rct/`](../aer002-2026-natcommun-rct/): Open-IPD audit
  of Trial #14 (`NCT05877508`, *Nature Communications* Sep 30, 2026,
  `PMC13720204`, N = 36). Reproduces Table 2 via random-intercept LMM alongside
  large placebo gains, shows Fig. 5 Olink 6,204-term Storey pooling (0 of 1,034
  per contrast), pairs flat PET spinal-cord DiD (+/-35% CIs) with
  baseline-adjusted ANCOVA (p = 0.03–0.11, 0 of 4 corrected), and audits Fig. 8b
  `AUCinf` (OR 2.08 vs 2.33, p = 0.085–0.310 within AER002) plus the 8/9/6
  placebo responder-count discrepancy.
- [`zenodo21570751-tpe-longcovid-rct/`](../zenodo21570751-tpe-longcovid-rct/):
  Open-IPD verification of Benchmark #5 / Trial #23 (`ISRCTN13629437`,
  *F1000Research* Aug 5, 2026, N = 18; 0 of 24 PRO DiD favor TPE with 80% MDE =
  1.44 SD or ~11 Chalder points, min q = 0.826, large sham gains, disclosed
  7 of 11 vs 0 of 7 male imbalance p = 0.0128, acute Day-28 Hb DiD -0.57 mmol/L,
  p = 0.044).
- [`efgartigimod-2025-pcpots-rct/`](../efgartigimod-2025-pcpots-rct/): Deep
  audit of `NCT05633407` (-75.21 pp IgG drop, 0 of 7 significant clinical
  endpoints [4 of 7 numerically favored drug, 3 of 7 placebo; COMPASS-31 -14.37
  vs -15.96, p = 0.776], 3.3x Week-24 missingness), terminated open-label
  extension `NCT05918978` (wide-CI non-significant symptom scores alongside
  5 of 5 improved PGI-C; too few data to interpret), and companion IgG
  supplementation trials (`NCT03919773` 2018 POTS IVIG, `NCT06524739` SubQ
  `IgPro20`).
- [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/): Visit-level dropout (3.12x)
  and open-label crossover arithmetic on `NCT04809974`.

### Live Upstream Public Sources

- **ClinicalTrials.gov v2 REST API:** 18 blinded posted trials plus `NCT05430152`,
  `NCT05841498`, `NCT04842448`, `NCT05445674`, `NCT05638633`, and separate
  comparators `NCT06404073`, `NCT06268288`, `NCT06133075`, `NCT06136871`,
  `NCT06476496`, `NCT06124625`, and `NCT06214455`.
- **Benchmark #1:** Naik, Nacul et al. (*medRxiv*, Oct 26, 2026, DOI
  [`10.64898/2026.10.22.26363582v1`](https://doi.org/10.64898/2026.10.22.26363582v1),
  `NCT05430152`, N = 160) — live-parsed from `full.pdf` and `media-2.docx`.
- **Benchmark #2:** Stortz et al. (`IAMPOCO`, *Lancet Reg Health Eur*, Jun 11,
  2026, [`PMC13272180`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13272180/),
  `NCT05841498`, N = 40) — live-parsed from JATS XML.
- **Benchmark #3:** Kjellberg et al. (`HOT-LoCO`, *BMJ Open*, Apr 2025,
  [`PMC11997836`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11997836/),
  `NCT04842448`, N = 80) — live-parsed from JATS XML.
- **Benchmark #4:** España-Cueto et al. (`PLEX` Sham-Controlled RCT, *Nat
  Commun*, Feb 24, 2025,
  [`PMC11850642`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11850642/),
  `NCT05445674`, N = 50) — live-parsed from JATS XML.
- **Benchmark #5:** Bihariesingh-Sanchit et al. (`Sur-Long-Covid` Sham-Controlled
  Crossflow TPE Pilot RCT, *F1000Research*, Aug 5, 2026, 15:1301, DOI
  [`10.12688/f1000research.186744.1`](https://doi.org/10.12688/f1000research.186744.1),
  `ISRCTN13629437`, N = 18) — live-parsed from CC0 IPD workbook at Zenodo
  [`Zenodo 21570751`](https://doi.org/10.5281/zenodo.21570751).
- **Benchmark #6 (Trial #24):** Gágyor et al. (`PreVitaCOV`, *eClinicalMedicine*,
  Oct 24, 2026, [`PMC13720163`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13720163/),
  DOI [`10.1016/j.eclinm.2026.104264`](https://doi.org/10.1016/j.eclinm.2026.104264),
  `NCT05638633`, N = 323 randomized / 315 ITT / 310 evaluated) — live-parsed from
  JATS XML and `mmc1.docx` supplement.
- **Published Open-Label / Single-Blind Comparator XMLs:** Jarosch et al.
  (`RELOAD 2.0`, *BMJ Open Respir Res* Dec 4, 2026,
  [`PMC13872037`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13872037/),
  `NCT06124625`, N = 90) and Rometsch et al. (`PsyLoCo`, *BMC Psychology* Jul 23,
  2026, [`PMC13393770`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13393770/),
  `DRKS00040598`, N = 48).

---

## 1. NIH `RECOVER-AUTONOMIC` Ivabradine 2x2 Factorial (`NCT06305806`, N = 181)

| Endpoint (`NCT06305806`) | Iva + CoordCare | Pla + CoordCare | Iva + UsualCare | Pla + UsualCare | Ivabradine Main (p) | Interaction (p) |
|---|---:|---:|---:|---:|---:|---:|
| OHQ Composite (Primary) | -1.60 | -0.50 | -1.20 | -1.80 | -0.250 (0.3852) | 0.0032 |
| COMPASS-31 | -11.69 | -4.72 | -6.41 | -11.69 | -0.845 (0.7040) | 0.0059 |
| Malmö POTS Score | -18.18 | -5.92 | -10.75 | -17.00 | -3.005 (0.3220) | 0.0023 |
| PROMIS-29 + 2 | +0.09 | +0.03 | +0.03 | +0.08 | +0.005 (0.8095) | 0.0080 |
| Standing Heart Rate (bpm) | -11.46 | -11.30 | -15.76 | -10.74 | -2.590 (0.1119) | 0.1358 |
| 6-Minute Walk Test (m) | +1.16 | +15.24 | +22.73 | -1.59 | +5.120 (0.6734) | 0.1140 |

Ivabradine's main effect is null on all 6 endpoints (p = 0.1119–0.8095). The
p = 0.0023–0.0080 interaction terms arise because `Placebo + Coordinated Care`
improved very little, whereas `Placebo + Usual Care` matched or outperformed
`Ivabradine + Coordinated Care` on every symptom and quality-of-life scale.

---

## 2. Blinded Deep Check: Fluvoxamine (`NCT05874037`)

In `NCT05874037` (N = 191 enrolled / 149 randomized, 74 vs 75 / 137 analyzed,
66 vs 71), the primary symptom outcome (Δ -47.3 ± 8.1 vs -31.1 ± 7.0 SE) is
null across completers and every randomized intention-to-treat missing-data
bound:

- Completers: -16.20 [-37.38, +4.98], Welch p = 0.1326.
- Baseline observation carried forward (BOCF): -12.75, p = 0.223.
- Copy-Reference: -14.45, p = 0.161.
- Jump-to-Reference / AE-Dropout: -11.09, p = 0.287.
- Best-Case (Fluvoxamine -47.3, Placebo 0): -17.86, p = 0.084.

Baseline "feeling sad or depressed" was +9.90 points higher in Fluvoxamine
(39.8 ± 25.8 vs 29.9 ± 26.1, Welch p = 0.0273, with a registry Total typo of
39.8 vs true 34.7). Post-randomization dropout was 2.03x higher (8 of 74 [10.8%]
vs 4 of 75 [5.3%]), non-serious adverse events more than doubled (25 of 66
[37.9%] vs 13 of 71 [18.3%], OR = 2.72, Fisher p = 0.0131), and serious adverse
events were 5 of 66 vs 2 of 71 (p = 0.262).

---

## 3. Detailed Notes on the 6 Published or Preprint Blinded Benchmarks (N = 671)

### 3.1 Naik / Nacul et al. (`NCT05430152`, N = 160, Canadian Double-Blind LDN)

Formal two one-sided tests (TOST) equivalence rules out a clinically meaningful
overall LDN benefit across all 5 primary and secondary outcomes plus
post-exertional malaise:

- `FSS`: AMD = -0.76 [-4.18, +2.67], TOST p = 0.01208
- `Pain VAS`: +0.03, TOST p = 0.00001
- `PQSymp-12`: -0.70, TOST p = 0.00796
- `Daily steps`: +5.00, TOST p = 0.00355
- `EQ-5D-5L`: +0.02, TOST p = 0.00934
- `PEM subscore`: +0.10 (favors placebo), TOST p = 0.01471

The nominal sex likelihood-ratio interaction (p = 0.006) does not survive
Benjamini-Hochberg FDR across the 24 Table S3 subgroup tests (q = 0.1440;
Week-16 Wald p = 0.0740). Fewer LDN participants reached the 4.5 mg target dose
(56 of 73 [76.7%] vs 69 of 76 [90.8%], Fisher p = 0.0254), and total adverse
events were higher on LDN (405 vs 300, IRR = 1.317, p = 0.00030).

### 3.2 Stortz et al. (`IAMPOCO`, `PMC13272180`, `NCT05841498`, N = 40)

Verified 56.4% vs 8.2% GPCR-autoantibody clearance across all 9 targets (8 of 9
targets p < 0.001 vs sham), with 0 of 6 clinical endpoints improving. Sham
performed better than immunoadsorption on `MFI-20` (-5.6 vs -3.1, futility
p = 0.0002) and `Bell` score (+2.6 vs 0.0, futility p < 0.0001).

### 3.3 Kjellberg et al. (`HOT-LoCO`, `PMC11997836`, `NCT04842448`, N = 80)

Sham-controlled hyperbaric oxygen trial (10 sessions). Null on `RAND-36`
Physical Functioning (LSD = 0.63, p = 0.87) and Role Physical (LSD = 2.35,
p = 0.57).

### 3.4 España-Cueto et al. (`PLEX`, `PMC11850642`, `NCT05445674`, N = 50)

Double-blind sham-controlled plasma exchange trial (6 TPE vs 6 sham sessions,
90-day follow-up). No clinical benefit across functional, symptom,
quality-of-life, or neurocognitive outcomes. Total adverse events were 236 vs
189, with more study-related adverse events in TPE (24 of 25 [96%] vs 16 of 25
[64%], exact Fisher p = 0.0106; likely plasmapheresis-related 14 of 25 [56%] vs
6 of 25 [24%]).

### 3.5 Bihariesingh-Sanchit et al. (`Sur-Long-Covid`, `ISRCTN13629437`, N = 18)

Double-blind sham-controlled crossflow TPE pilot (`Zenodo 21570751`, 5 sessions).
0 of 24 patient-reported difference-in-differences contrasts favor TPE (min BH
q = 0.826; 80% MDE = 1.44 SD or ~11 Chalder points; authors state the pilot was
not powered for hypothesis testing). Both arms improved substantially: Day-90
Chalder Likert TPE -10.64 vs Sham -9.43 (DiD -1.21 [-8.95, +6.53], p = 0.745,
baseline+sex ANCOVA p = 0.573), `FAS` DiD -0.14 [-7.29, +7.01] (p = 0.967), and
`SF-36 Mean8` DiD +4.41 [-15.85, +24.67] (p = 0.651). Disclosed baseline sex
imbalance (7 of 11 vs 0 of 7 male, Fisher p = 0.0128) and acute Day-28
hemoglobin drop (DiD -0.57 [-1.12, -0.02] mmol/L, p = 0.044; baseline ANCOVA
p = 0.203). See [`zenodo21570751-tpe-longcovid-rct/`](../zenodo21570751-tpe-longcovid-rct/).

### 3.6 Gágyor et al. (`PreVitaCOV`, `PMC13720163`, `NCT05638633`, N = 323)

Quadruple-blind 2x2 factorial Phase 3 trial (323 randomized / 315 ITT / 310
evaluated) of low-dose oral prednisolone (20 mg x 5d then 5 mg x 23d) and
vitamin B1/B6/B12 (100 mg / 50 mg / 500 ug x 28d):

- **Vitamin B1/B6/B12:** Null (`PROMIS` Total MD = -0.1 [-1.2, +1.0], p = 0.85;
  0 of 8 endpoints significant; interaction p = 0.93).
- **Prednisolone on-drug Day-28 effect:** Statistically significant on primary
  `PROMIS` 5-domain Total T-score (MD = -1.4 [-2.5, -0.4], p = 0.008; `eTable 1`
  >=5-point responders 65 of 157 [41.4%] vs 44 of 153 [28.8%], RD = +12.6 pp,
  NNT = 7.9, Fisher p = 0.0238) and all 8 Day-28 secondary endpoints, including
  objective 1-minute Sit-to-Stand (+1.8 reps [+0.6, +3.1], p = 0.005). Marginal
  2-arm blinding was well maintained (`eTable 4` patients Bang BI = +0.059
  [-0.081, +0.200] Pred / +0.156 [+0.020, +0.293] No-Pred; study team +0.072 /
  +0.176), pointing to a real short-term on-drug glucocorticoid effect rather
  than unblinding.
- **Clinical threshold, durability, and safety:** Even the -2.5 CI upper
  magnitude missed the prespecified >=3.0-point MCID (disclosed by authors).
  Off-drug differences were not statistically significant (`eFigure 1`: `PROMIS`
  Total Day 60 p = 0.35, Day 180 p = 0.38; `PROMIS` Fatigue Day 60 p = 0.14,
  Day 180 p = 0.22). Only 1 of 5 PROMIS domains (`Fatigue`, Day 28 p < 0.001)
  drove significance (`Dyspnoea` p = 0.33, `Cognition` p = 0.28, `Anxiety`
  p = 0.21, `Depression` p = 0.05); the abstract's "-6.4 points, p < 0.001" is
  the within-arm Prednisolone change (`eFigure 1`), whereas No-Prednisolone
  improved roughly -3.0 (net between-arm roughly -3.4). While the proportion
  with >=1 AE was similar (84.6% vs 82.0%), total AE events were higher with
  Prednisolone (456 in 162 vs 364 in 161, +24.5% crude event rate; not tested as
  independent events because participants can experience multiple AEs) and
  per-patient study-drug-related AEs were 77 of 162 (47.5%) vs 61 of 161 (37.9%,
  Fisher p = 0.0918). Objective `TAP` cognitive testing was deferred to a
  separate publication, and Amendment-I baseline serum cortisol was not
  reported.

---

## 4. Separate Unblinded, Single-Blind, and Active-Dose Comparators (8 Trials, N = 733)

These 8 trials are excluded from the 24-trial blinded ledger because participants
were not masked to a placebo or sham control.

1. **`NCT06404073` (`RECOVER-ENERGIZE` Appendix B — Structured Pacing, N = 300,
   open-label `masking = NONE`):** Unblinded Week-12 `mDSQ-PEM` Frequency
   (posted net -0.46 [-0.65, -0.27]) and Severity (-0.47 [-0.65, -0.30])
   improved, while Primary #3 `mDSQ-PEM` Duration was null (posted OR = 0.66
   [0.42, 1.03]; >=24 h crashes 75 of 141 [53.2%] vs 80 of 140 [57.1%], Fisher
   p = 0.549). Objective Fitbit step counts were null at all 3 timepoints amid
   27%–47% missingness: Week 6 +18.8 steps/day (p = 0.934), Week 12 +229.8
   (p = 0.447, 36.2% missing), Month 6 +317.0 (p = 0.323, 46.6% missing).
2. **`NCT06268288` (Mayo Clinic Adolescent POTS `gammaCore` nVNS + STEPS vs
   STEPS, N = 40, `SINGLE [Outcomes Assessor]`, 0 of 6 sponsor analyses
   posted):** All 3 primary endpoints were null even without participant
   blinding or sham: `COMPASS-31` change (n = 15 vs 13) -5.94 ± 10.89 vs
   -5.40 ± 6.82 (diff -0.54 [-7.54, +6.46], Welch p = 0.8747, g = -0.057);
   `Child FDI` change (n = 15 vs 13) -3.40 ± 11.76 vs -2.92 ± 8.60 (diff -0.48
   [-8.43, +7.47], p = 0.9020, g = -0.045); `HUTT ΔHR` at 8 weeks (n = 7 vs 4,
   72.5% missingness) +40.14 ± 14.35 vs +42.50 ± 7.00 bpm (diff -2.36 [-16.98,
   +12.26], p = 0.7232, g = -0.174). Secondary unblinded `PHQ-9` (n = 13 vs 13)
   reached nominal p = 0.0336 (-3.62 [-6.93, -0.31]), median exercise duration
   moved opposite (21.4 to 17.9 vs 25.0 to 32.5 min), and non-serious AEs were
   9 of 20 (45.0%) vs 4 of 20 (20.0%, Fisher p = 0.176). Small sample sizes
   (13–15 PRO, 4–7 HUTT) cannot exclude moderate effects.
3. **`NCT06133075` (Cedars-Sinai POTS Mirabegron 50 mg vs 25 mg, N = 20,
   open-label active-dose without placebo, 0 of 7 sponsor analyses posted):**
   Primary blood pressure was flat (n = 7 vs 8) with no dose-dependent pressor
   rise: 50 mg 101 ± 7 / 64 ± 4 to 101 ± 10 / 66 ± 7 mmHg vs 25 mg 107 ± 7 /
   68 ± 7 to 108 ± 6 / 68 ± 6 mmHg (Week-8 Welch SBP diff -7.00 [-16.72, +2.72],
   p = 0.1388; DBP diff -2.00 [-9.39, +5.39], p = 0.5663). Large pre-dosing
   Week-0 baseline imbalances (1.6–1.9 SD, n = 8 vs 8) explain why naive Week-8
   cross-sectional comparisons appear to favor 50 mg on `DASI` (p = 0.0086,
   g = +1.49), `EQ-5D Index` (p = 0.0083, g = +1.46), `SAQ Summary` (p = 0.0185,
   g = +1.26), and `SAQ QOL` (p = 0.0234, g = +1.20), because Week-0 baselines
   already differed in the same direction (`EQ-5D Index` g = +1.90, p = 0.0016;
   `SAQ Summary` g = +1.64, p = 0.0049; `SAQ QOL` g = +1.63, p = 0.0051). On
   Week-8 minus Week-0 mean changes, 25 mg improved numerically more than 50 mg
   on 5 of 6 patient-reported scales.
4. **`NCT06136871` (`CO-OP` Cognitive Rehabilitation vs Inactive Control in
   Post-COVID, N = 65 / 48 analyzed, `SINGLE [Outcomes Assessor]`):** Unblinded
   self-rated Trained Goal `COPM` scores rose (Performance d = +0.98 [+0.37,
   +1.58]; Satisfaction d = +1.16 [+0.54, +1.77]), whereas 0 of 7 blinded
   objective `D-KEFS` / `CANTAB` neuropsychological tests improved (6 of 7 null,
   d = -0.14 to +0.15; `CANTAB PAL` worse, d = -0.75 [-1.35, -0.15]), alongside
   null `PROMIS Cognition` (d = -0.05), `CFQ` (d = -0.16), and `WHOQOL-Physical`
   (d = +0.11), with 10 of 31 (32.3%) vs 6 of 33 (18.2%) attrition (Fisher
   p = 0.252).
5. **`NCT06476496` (`PRIMe` Acupuncture vs Usual Care for Long COVID Pain,
   N = 93, open-label, no sham):** Unblinded `PEG` pain score was lower at Week
   8 (4.95 ± 2.14 vs 6.03 ± 2.11, diff -1.08 [-1.96, -0.20], p = 0.0162) and
   Week 20 (4.77 vs 5.89, diff -1.12, p = 0.0118), amid 11.2x differential
   dropout (11 of 46 [23.9%] vs 1 of 47 [2.1%], Fisher p = 0.00172) and more
   non-serious AEs (9 of 46 [19.6%] vs 0 of 47 [0.0%], Fisher p = 0.00115; SAEs
   10 of 46 vs 11 of 47). Two CT.gov registry QA errors were found: Outcome #3
   Week-20 `PROMIS Physical Function` (59.06 ± 8.20 vs 57.27 ± 7.05) is an exact
   copy-paste duplicate of Week-20 `Sleep Disturbance`, and posted denominators
   (46 vs 47) do not match Week-20 survey counts (31 vs 35).
6. **`PMC13872037` / `NCT06124625` (`RELOAD 2.0` Inpatient + Virtual Maintenance
   Rehab, *BMJ Open Respir Res* Dec 4, 2026, N = 90, `SINGLE [Outcomes
   Assessor]`):** Cleanly reported null primary (`SF-12 PCS` Δ = -0.4 [-3.8,
   +3.1], p = 0.839; complete-case p = 0.890), objective 1-minute Sit-to-Stand
   (+0.2 [-3.6, +4.1], p = 0.910), and 9 of 10 secondary endpoints (p = 0.232 to
   0.910). The sole nominal p < 0.05 (`WAI` +2.4, p = 0.031) fails BH-FDR across
   10 secondary endpoints (q = 0.310) amid author-disclosed baseline imbalances;
   authors frame `WAI` as hypothesis-generating.
7. **`PMC13393770` / `DRKS00040598` (`PsyLoCo` Group Psychotherapy Waitlist
   Crossover RCT, *BMC Psychology* Jul 23, 2026, N = 48, open-label):** Cleanly
   reported null on all 3 scales (`SSS-8` beta = -2.20, p = 0.091, waitlist
   numerically better 14.21 vs 15.63; `PHQ-9` p = 0.251; `GAD-7` p = 0.588) with
   39.6% complete-case attrition (29 of 48). Authors transparently disclose null
   results, attrition, and retrospective registration.
8. **`NCT06214455` (Intermittent Fasting vs Time-Restricted Eating + No-Sugar
   Diet Crossover, N = 77 / 58 completers, `SINGLE [Outcomes Assessor]`):**
   Unblinded subjective `LC-Score` (-10.2 ± 13.6 vs -2.8 ± 11.6, conservative
   unpaired Welch -7.40 [-12.05, -2.75], p = 0.0021) and `#Symptoms` (-5.0 ± 5.6
   vs -1.4 ± 4.8, p = 0.0003), with 19 of 77 (24.7%) attrition, 1 SAE per arm
   (1 of 70 TRE, 1 of 66 Fasting), 0 objective endpoints, and 0 period,
   sequence, or carryover breakdown posted.

---

## 5. Additional Details for the 18 Blinded CT.gov v2 Trials

- `NCT05965726` (RECOVER-VITAL, N = 964): 3 of 3 clusters null; 25d RD = -4.28
  pp (p = 0.244); 15d RD = -0.38 pp (p = 0.919).
- `NCT05965739` / `NCT05965752` (RECOVER-NEURO, N = 328): `ECog2` BrainHQ
  g = 0.000, CoRE +0.323 (p = 0.073), tDCS 0.000.
- `NCT05999435` (LAU-7b ESSOR, N = 272): `SF-36 PCS` g = -0.102 (p = 0.501);
  0 of 268 Week-12 sustained recoveries; Outcome #15 denominator mismatch gives
  apparent p = 1.04e-5 vs true 0.191.
- `NCT05970731` (Topical Beclomethasone, N = 16): `SIT` MCID at 1 month 66.7%
  (4 of 6) vs 28.6% (2 of 7), Fisher p = 0.286; posted estimate 2.14 [0.73,
  7.29].
