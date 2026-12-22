# Detailed Verification Notes: 2025–2026 Blinded ME/CFS and Long COVID RCT Benchmark

This document holds the full inclusion rules, upstream source links, secondary
registry checks, expanded 2026 trial breakdowns (29 core chronic / 31 all
chronic / 33 with acute-prevention), all 13 separate unblinded or single-blind
comparator trials, and explicitly verified exclusions summarized in
[README.md](README.md). Research use only; not clinical advice.

## Inclusion Rules and Upstream Sources

### Selection Rule

- **ClinicalTrials.gov v2 blinded trials (18 trials, N = 2,731 enrolled):**
  Interventional, randomized, double-, triple-, or quadruple-masked clinical
  efficacy trials targeting ME/CFS, Long COVID, or PASC whose primary results
  were first posted to ClinicalTrials.gov from January 1, 2025 onward. Excludes
  feasibility-only `NCT05946551`, platform master records `NCT05595369` and
  `NCT06305780`, non-target POTS trials, non-randomized or single-arm studies,
  and unblinded, single-blind, or active-dose comparator trials audited
  separately below. Trial #1 (`RECOVER-VITAL`, `NCT05965726`) is also verified
  against its peer-reviewed *Lancet Infectious Diseases* publication
  (`PMC13673146`, Baden et al., Aug 31, 2026).
- **Published or preprint core blinded chronic benchmarks (11 trials, N = 1,513
  enrolled; total 29 core blinded chronic trials, N = 4,244):** Six original
  2025–2026 benchmarks (`#19–#24`, N = 671) plus five newly published 2026 core
  blinded chronic Long COVID RCTs (`#25–#29`, N = 842). Zero trials are
  double-counted (`#14 AER002` is in the 18 CT.gov records; `#19 Naik LDN`
  `medRxiv` Oct 26, 2026 is already Trial #19).
- **Extended blinded chronic ILD and feasibility pilots (2 trials, `#30–#31`,
  N = 133; total 31 blinded chronic trials, N = 4,377):** Post-COVID
  interstitial lung disease (`Nintedanib`, `NCT04619680`, N = 103) and
  feasibility-primary home radiofrequency magnetic therapy (`Microtesla MMT`,
  `NCT06739668`, N = 30).
- **Blinded acute-COVID-to-Long-COVID prevention trials (2 trials, `#32–#33`,
  N = 2,032; total 33 blinded trials, N = 6,409):** Distinct acute-infection
  (`<= 5` days from onset) prevention setting (`PANORAMIC Norway` N = 144 and
  `SCORPIO-HR` N = 1,888 mITT).

### Companion Deep-Audit Modules

- [`aer002-2026-natcommun-rct/`](../aer002-2026-natcommun-rct/): Open-IPD audit
  of Trial #14 (`NCT05877508`, *Nature Communications* Sep 30, 2026,
  `PMC13720204`, N = 36).
- [`zenodo21570751-tpe-longcovid-rct/`](../zenodo21570751-tpe-longcovid-rct/):
  Open-IPD verification of Trial #23 (`ISRCTN13629437`, *F1000Research* Aug 5,
  2026, N = 18; `Zenodo 21570751`).
- [`efgartigimod-2025-pcpots-rct/`](../efgartigimod-2025-pcpots-rct/): Deep
  audit of Trial #10 (`NCT05633407`), open-label extension `NCT05918978`, and
  IgG supplementation trials (`NCT03919773`, `NCT06524739`).
- [`niagen-2025-nr-rct/`](../niagen-2025-nr-rct/): Visit-level dropout (3.12x)
  and open-label crossover arithmetic on Trial #9 (`NCT04809974`).

### Live Upstream Public Sources

- **ClinicalTrials.gov v2 REST API:** 18 posted blinded trials plus
  `NCT05430152`, `NCT05841498`, `NCT04842448`, `NCT05445674`, `NCT05638633`,
  `NCT05619653`, `NCT05497089`, `NCT05857124`, `NCT05874089`, `NCT04619680`,
  `NCT06739668`, `NCT05852873`, `NCT05305547`, and separate comparators
  `NCT06404073`, `NCT06268288`, `NCT06133075`, `NCT06136871`, `NCT06476496`,
  `NCT06124625`, `NCT06214455`, `NCT05731570`, `NCT04944147`, and `NCT06064838`.
- **Peer-reviewed update to #1 (`RECOVER-VITAL`):** Baden et al., *Lancet Infect
  Dis* (Aug 31, 2026), [`PMC13673146`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13673146/),
  DOI `10.1016/s1473-3099(26)00406-8`.
- **Original Benchmarks #19–#24:** Naik/Nacul LDN (`10.64898/2026.10.22.26363582v1`),
  Stortz `IAMPOCO` (`PMC13272180`), Kjellberg `HOT-LoCO` (`PMC11997836`),
  España-Cueto `PLEX` (`PMC11850642`), Bihariesingh-Sanchit `Sur-Long-Covid`
  (`Zenodo 21570751`), and Gágyor `PreVitaCOV` (`PMC13720163`, `mmc1.docx`).
- **New Core Benchmarks #25–#29:** Puntmann `Myoflame-19` (*Nat Commun* Jul 30,
  2026, [`PMC13424660`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13424660/)),
  `Temelimab` (*Brain Behav Immun* Jul 6, 2026, `PMID 42409185`), Dai `Ginseng
  Guben` (*J Integr Med* Oct 29, 2026, `PMID 43034128`), `Photobiomodulation`
  (*eClinicalMedicine* Jan 13, 2026,
  [`PMC12947646`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12947646/)), and
  `VSL#3 DELong#3` (*Br J Biomed Sci* Jul 27, 2026,
  [`PMC13455643`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13455643/)).
- **Extended Chronic & Prevention Benchmarks #30–#33:** `Nintedanib` ILD (*Ann
  Am Thorac Soc* Jun 18, 2026, `PMID 42316804`, `NCT04619680`), `Microtesla MMT`
  (*Brain Commun* Sep 28, 2026,
  [`PMC13644367`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13644367/)),
  `PANORAMIC Norway` (*Lancet Infect Dis* Jul 16, 2026, `PMID 42462744`), and
  `SCORPIO-HR` (*Antimicrob Agents Chemother* Dec 9, 2026, `PMID 43158688`).
- **Late-2026 Open/Single-Blind Comparator & Exclusion Sources:** `RELOAD 2.0`
  (`PMC13872037`), `PsyLoCo` (`PMC13393770`), `STIMULATE-ICP` Drug (`PMID
  42419335`), `STIMULATE-ICP` Care (`PMC13472957`), `PAuSing-pCF`
  (`10.3310/nihropenres.14236.1`), `Vanova` (`PMC13324862`), `Neuromod-COV`
  (`10.64898/2026.05.11.26352906`), `FLALOC` (`PMC12941747`), and `Viusid`
  (`PMID 42708315`).

---

## 1. NIH `RECOVER-AUTONOMIC` (`NCT06305806`) and `RECOVER-VITAL` (`PMC13673146`)

### 1.1 `RECOVER-AUTONOMIC` Ivabradine 2x2 Factorial (`NCT06305806`, N = 181)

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

### 1.2 `RECOVER-VITAL` Peer-Reviewed Update (Baden et al., *Lancet Infect Dis* Aug 31, 2026, `PMC13673146`)

Upgrading Trial #1 (`NCT05965726` / `NCT05595369`, N = 964 randomized / 959 mITT)
from registry summary to full peer-reviewed XML confirms all three primary
endpoints missed benefit (Cognitive 25d +3.2% [-10.4, +16.8], p = 0.65; 15d
-2.2%, p = 0.74; Autonomic 25d -6.4%, p = 0.30; 15d -0.1%, p = 0.99; Exercise
25d -7.8%, p = 0.19; 15d +0.9%, p = 0.88). In Table 2, the secondary
exercise-performance endpoint was significantly lower on 25-day Paxlovid than on
ritonavir-matched placebo: 16 of 98 (16%) vs 34 of 103 (33%), adjusted
difference -13.8% (-24.9 to -2.8, p = 0.01; note the prose prints p = 0.014 and
omits the minus sign before 2.8). Table 3 shows treatment-related adverse events
in 136 (42%) on 25-day Paxlovid and 132 (41%) on 15-day Paxlovid vs 90 (28.1%)
on placebo (+14.0%, 95% CI 6.6% to 21.2%).

---

## 2. Blinded Deep Check: Fluvoxamine (`NCT05874037`)

In `NCT05874037` (N = 191 enrolled / 149 randomized, 74 vs 75 / 137 analyzed,
66 vs 71), the primary symptom outcome (Δ -47.3 ± 8.1 vs -31.1 ± 7.0 SE) is
null across completers and every randomized intention-to-treat missing-data
bound: Completers -16.20 [-37.38, +4.98] (Welch p = 0.1326), BOCF -12.75
(p = 0.223), Copy-Reference -14.45 (p = 0.161), Jump-to-Reference -11.09
(p = 0.287), and Best-Case -17.86 (p = 0.084). Baseline depression was +9.90
points higher in Fluvoxamine (Welch p = 0.0273), post-randomization dropout was
2.03x higher (10.8% vs 5.3%), and non-serious adverse events more than doubled
(25 of 66 [37.9%] vs 13 of 71 [18.3%], OR = 2.72, Fisher p = 0.0131).

---

## 3. Original 6 Published/Preprint Blinded Benchmarks (`#19–#24`, N = 671)

- **#19 Naik / Nacul et al. (`NCT05430152`, *medRxiv* Oct 26, 2026, N = 160,
  Canadian Double-Blind LDN):** Formal TOST equivalence rules out clinically
  meaningful overall benefit across all 5 primary and secondary outcomes plus
  PEM: `FSS` AMD -0.76 [-4.18, +2.67] (TOST p = 0.01208), `Pain VAS` +0.03
  (p = 0.00001), `PQSymp-12` -0.70 (p = 0.00796), `Daily steps` +5.00
  (p = 0.00355), `EQ-5D-5L` +0.02 (p = 0.00934), and `PEM` +0.10 (p = 0.01471).
  Nominal sex interaction (p = 0.006) fails BH-FDR across 24 Table S3 tests
  (q = 0.1440; Wk-16 Wald p = 0.0740). Fewer LDN participants reached 4.5 mg
  (76.7% vs 90.8%, Fisher p = 0.0254), with higher total AEs (405 vs 300,
  IRR = 1.317, p = 0.00030).
- **#20 Kjellberg et al. (`HOT-LoCO`, `PMC11997836`, `NCT04842448`, N = 80):**
  Sham HBOT (10 sessions); null on `RAND-36` PF (LSD = 0.63, p = 0.87) and RP
  (LSD = 2.35, p = 0.57).
- **#21 España-Cueto et al. (`PLEX`, `PMC11850642`, `NCT05445674`, N = 50):**
  Sham plasma exchange (6 sessions); null on all efficacy outcomes; study-related
  AEs 24 of 25 (96%) vs 16 of 25 (64%, Fisher p = 0.0106).
- **#22 Stortz et al. (`IAMPOCO`, `PMC13272180`, `NCT05841498`, N = 40):**
  56.4% vs 8.2% GPCR-autoantibody clearance across 9 targets (8 of 9 p < 0.001),
  yet 0 of 6 clinical endpoints improved (sham numerically better on `MFI-20`
  -5.6 vs -3.1 and `Bell` +2.6 vs 0.0).
- **#23 Bihariesingh-Sanchit et al. (`Sur-Long-Covid`, `ISRCTN13629437`,
  `Zenodo 21570751`, N = 18):** Sham crossflow TPE pilot; 0 of 24 PRO DiD favor
  TPE (Day-90 Chalder DiD -1.21, p = 0.745; disclosed sex imbalance p = 0.0128;
  acute Day-28 Hb DiD -0.57 mmol/L, p = 0.044).
- **#24 Gágyor et al. (`PreVitaCOV`, `PMC13720163`, `NCT05638633`, N = 323):**
  Quadruple-blind 2x2 factorial prednisolone + B1/B6/B12 (315 ITT / 310
  evaluated). Vitamin B null (`PROMIS` -0.1, p = 0.85, 0 of 8). Prednisolone
  improved Day-28 `PROMIS` Total (-1.4 [-2.5, -0.4], p = 0.008) and 1-min
  Sit-to-Stand (+1.8, p = 0.005) with intact marginal blinding (`eTable 4` Bang
  BI +0.059 / +0.156), yet missed its prespecified 3.0-point MCID, faded
  off-drug (`eFigure 1` Day 60 p = 0.35, Day 180 p = 0.38), and had more total
  AE events (456 in 162 vs 364 in 161, +24.5%; drug-related 47.5% vs 37.9%,
  p = 0.0918).

---

## 4. Five New Core 2026 Blinded Chronic Trials (`#25–#29`, N = 842)

1. **#25 `Myoflame-19` (Puntmann et al., *Nat Commun* Jul 30, 2026,
   `NCT05619653`, `PMC13424660`, N = 279 randomized / 246 mITT, quadruple-blind):**
   16 weeks of losartan plus prednisolone vs matching placebos in post-COVID
   cardiac inflammation defined by CMR. Primary ΔLVEF was neutral (+0.74 pp,
   95% CI -0.14 to +1.62, p = 0.10 by prespecified unpaired t-test; supportive
   baseline-adjusted ANCOVA +0.99 pp [0.15, 1.83], p = 0.021). Every
   prespecified secondary symptom CI (modified Canadian Chest Pain -4.8 pp
   [-17.3, +7.6], NYHA -8.1 pp [-20.6, +4.3], LC symptom burden -7.7 pp
   [-18.9, +3.6]) and CMR tissue CI (native T1 -2.46 ms [-8.35, +3.42], T2
   -0.31 ms [-1.16, +0.53]) crossed zero.
2. **#26 `Temelimab` (*Brain Behav Immun* Jul 6, 2026, `NCT05497089`,
   `PMID 42409185`, N = 203, quadruple-blind):** 24 weeks of IV monthly
   54 mg/kg anti-HERV-W-ENV monoclonal antibody vs placebo in HERV-W-ENV-positive
   Long COVID patients. Primary `PROMIS` Fatigue SF 7a decreased 3.2 points on
   temelimab vs 3.8 points on placebo (placebo numerically better), and all
   secondary endpoints were null.
3. **#27 `Ginseng Guben RSGB` (Dai et al., *J Integr Med* Oct 29, 2026,
   `ChiCTR2300069518`, `PMID 43034128`, N = 264, double-blind):** 8 weeks of
   Ginseng Guben Oral Liquid vs matched placebo for post-COVID fatigue. Primary
   mITT Week-8 Chalder Fatigue reduction was null (-16.0 ± 5.7 vs -15.4 ± 5.7,
   p = 0.404), and 0 secondary outcomes differed. An exploratory severe-fatigue
   subgroup (`CFQ >= 22`, n = 90) gave nominal p = 0.027 (-20.7 vs -17.8).
4. **#28 `Photobiomodulation itPBM` (*eClinicalMedicine* Jan 13, 2026,
   `NCT05857124`, `PMC12947646`, N = 43 randomized / 41 analyzed, triple-blind
   sham; note CT.gov lists 36 actual):** 8 weeks of home intranasal +
   transcranial near-infrared PBM vs sham. Primary Day-56 Creyos composite was
   null (+0.043, 95% CI -0.007 to +0.092, p = 0.088). Secondary mobility favored
   sham (p = 0.007) and fatigue also favored sham; an exploratory age <45
   subgroup gave nominal p = 0.028.
5. **#29 `VSL#3 DELong#3` (*Br J Biomed Sci* Jul 27, 2026, `NCT05874089`,
   `PMC13455643`, N = 53 randomized / 48 per-protocol of 96 registered,
   double-blind):** Single-center 4-week probiotic trial (median 30-month LC;
   25 VSL#3 and 28 placebo randomized, 5 excluded post-randomization for low
   adherence -> 23 vs 25 per-protocol). Table 2 reports CFS median percent
   reduction 24.24% vs 6.06% (p = 0.03738) and responders 68% vs 35.7%
   (p = 0.019). Three methodological flags warrant independent ITT replication:
   (i) 53 enrolled vs 96 registered on CT.gov with 5 post-randomization
   adherence exclusions; (ii) responder rates 68.0% (17/25) and 35.7% (10/28)
   match the randomized arm sizes (25 and 28) while Table 2 uses per-protocol
   denominators (23 and 25); and (iii) Figure 2D's caption specifies a
   one-tailed Mann-Whitney test with adjusted p-values, and three Table 2 rows
   (`CFS Likert`, `Physical functioning`, `Role limitation emotional`) share
   identical p = 0.03738.

---

## 5. Extended Blinded Chronic (`#30–#31`) and Acute-Prevention (`#32–#33`) Trials

- **#30 `Nintedanib Post-COVID ILD` (`NCT04619680`, `PMID 42316804`, *Ann Am
  Thorac Soc* Jun 18, 2026, N = 103 of 170 target, triple-blind):** Stopped
  early; primary Day-180 FVC change was null (+147.55 vs +167.72 mL, diff
  -20.17 mL [-138.54, +98.20]), as were CT fibrosis (-0.43 [-3.34, +2.47]),
  6MWD, DLCO, and PROs.
- **#31 `Microtesla MMT Pilot` (`NCT06739668`, `PMC13644367`, *Brain Commun*
  Sep 28, 2026, N = 30, 2:1 sham, quadruple-blind):** Primary endpoint was
  feasibility/safety (100% treatment adherence among completers, 0 device AEs).
  Exploratory Week-8 cognitive subtests gave unadjusted p = 0.026, 0.044, and
  0.049 across a multi-test battery; between-group anxiety change was null
  (p = 0.057).
- **#32 `PANORAMIC Norway` (Oppegaard et al., *Lancet Infect Dis* Jul 16, 2026,
  `NCT05852873`, `PMID 42462744`, N = 144 randomized / 143 evaluated of 2,000
  planned, triple-blind):** Acute-phase (`<= 5` days onset) 5-day Paxlovid vs
  plain placebo to prevent 3-month Long COVID. Stopped prematurely at 7.2%
  accrual with unblocked arm imbalance (66 vs 78). Reported 3-month Long COVID
  in 17 of 66 (26%) vs 33 of 77 (43%), RR = 0.60 (0.37–0.98, p = 0.039). Using
  a plain rather than ritonavir-matched placebo produced taste/smell disturbance
  in 57 of 66 (86%) vs 14 of 78 (18%, exact Fisher p = 4.5e-17), creating
  substantial functional unblinding risk on a self-reported outcome.
- **#33 `SCORPIO-HR / ACTIV-2d` (*Antimicrob Agents Chemother* Dec 9, 2026,
  `NCT05305547`, `PMID 43158688`, N = 1,888 mITT of 2,093 randomized,
  double-blind):** Large Phase 3 acute-phase (`<= 5` days onset) 5-day
  ensitrelvir vs placebo prevention trial. Prespecified Long COVID outcomes were
  completely null: Day 29 + Week 12 24.0% (227/945) vs 23.4% (221/943), RR =
  1.02 (0.87–1.20); Week 12 + Week 24 22.9% (216/945) vs 22.7% (214/943),
  RR = 1.01 (0.85–1.19). A post-hoc baseline viral-culture-positive subgroup had
  Week-24 RR = 0.74 (0.57–0.97).

---

## 6. Separate Unblinded, Single-Blind, and Active-Dose Comparators (13 Trials)

These 13 trials are excluded from the blinded ledger because participants were
not masked to a placebo or sham control.

### 6.1 Original 8 Comparators (N = 733)

1. **`NCT06404073` (`RECOVER-ENERGIZE` Structured Pacing, N = 300, open-label):**
   Unblinded Week-12 `mDSQ-PEM` Frequency (-0.46) and Severity (-0.47) improved;
   Primary #3 Duration was null (OR = 0.66 [0.42, 1.03]; >=24 h crashes 53.2% vs
   57.1%, p = 0.549), and objective Fitbit steps were null across all 3 visits
   (p = 0.323–0.934, 27%–47% missing).
2. **`NCT06268288` (Mayo Adolescent POTS `gammaCore` nVNS, N = 40, single-blind):**
   All 3 primaries null (`COMPASS-31` p = 0.8747, `Child FDI` p = 0.9020, `HUTT
   ΔHR` p = 0.7232); secondary `PHQ-9` p = 0.0336.
3. **`NCT06133075` (Cedars-Sinai POTS Mirabegron 50 vs 25 mg, N = 20,
   open-label active-dose):** Primary BP flat (SBP p = 0.1388, DBP p = 0.5663);
   large Week-0 baseline imbalances (1.6–1.9 SD) explain cross-sectional Week-8
   differences.
4. **`NCT06136871` (`CO-OP` Cognitive Rehab, N = 65, single-blind assessor):**
   Unblinded self-rated `COPM` rose (d = +0.98 / +1.16) while 0 of 7 blinded
   objective `D-KEFS`/`CANTAB` tests improved (`CANTAB PAL` worse, d = -0.75).
5. **`NCT06476496` (`PRIMe` Acupuncture vs Usual Care, N = 93, open-label):**
   Unblinded `PEG` lower (Wk 8 p = 0.0162, Wk 20 p = 0.0118) amid 11.2x dropout
   (23.9% vs 2.1%, p = 0.00172), higher AEs (19.6% vs 0%, p = 0.00115), and an
   exact CT.gov Outcome #3 Week-20 copy-paste duplicate (`Physical Function` ==
   `Sleep Disturbance`).
6. **`PMC13872037` / `NCT06124625` (`RELOAD 2.0`, N = 90, single-blind):**
   Cleanly reported null primary (`SF-12 PCS` p = 0.839; 1-min Sit-to-Stand
   p = 0.910; sole nominal `WAI` p = 0.031 fails BH-FDR q = 0.310).
7. **`PMC13393770` / `DRKS00040598` (`PsyLoCo`, N = 48, open-label waitlist):**
   Cleanly reported 3 of 3 null (`SSS-8` p = 0.091, waitlist numerically better;
   `PHQ-9` p = 0.251; `GAD-7` p = 0.588; 39.6% complete-case attrition).
8. **`NCT06214455` (Intermittent Fasting vs TRE Crossover, N = 77 / 58
   completers, single-blind):** Unblinded `LC-Score` p = 0.0021 and `#Symptoms`
   p = 0.0003 with 24.7% attrition, 0 objective endpoints, and no carryover table.

### 6.2 Five Additional Late-2026 Comparators (N = 2,182 enrolled; 383 co-enrolled in `STIMULATE-ICP`)

9. **`STIMULATE-ICP` Drug (`ISRCTN10665760`, `PMID 42419335`, *Lancet Infect
   Dis* Jul 8, 2026, N = 778, open-label):** All 4 arms dropped mean FAS -4.3
   points (36.8 to 32.5) at 12 weeks. Small nominal differences vs usual care
   for colchicine (-1.49 [-2.92, -0.06], p = 0.041) and famotidine+loratadine
   (-1.48 [-2.88, -0.08], p = 0.038) were ~4% (below the trial's >10% MCID) and
   vanished by Week 24 off-drug; rivaroxaban was null (-1.06, p = 0.139; 5 of 10
   SAEs).
10. **`STIMULATE-ICP` Care Pathway (`ISRCTN10665760`, `PMC13472957`, *Nat Med*
    Jul 28, 2026, N = 1,152 across 122 PCN clusters, 383 co-enrolled in Drug;
    open-label cluster):** Primary 12-week FAS (Table 3, N = 870) was null for
    multi-organ MRI (+0.092, p = 0.691), digital rehab (-0.264, p = 0.245), and
    both (-0.085, p = 0.710).
11. **`PAuSing-pCF` taVNS (`ISRCTN18015802`, DOI `10.3310/nihropenres.14236.1`,
    *NIHR Open Res* May 20, 2026, N = 114 / 90 completers, single-blind sham):**
    Primary 8-week `F-VAS` was null in both ITT and CACE (`sham vs taVNS`
    +2.76 [-5, +11], p = 0.50; `placebo vs taVNS` +2.05 [-6, +10], p = 0.62),
    with no further gain at 16 weeks.
12. **`Vanova` Cognitive Rehabilitation (`NCT05731570`, `PMC13324862`, *JAMA
    Netw Open* Jul 1, 2026, N = 78 randomized of 88 planned, single-blind
    assessor vs TAU):** Unblinded self-reported 3-month `BGSI` goal attainment
    rose (+2.88 [2.03, 3.73], p < 0.001, d = 1.57), whereas objective `RBANS`
    total (+0.19 [-3.90, +4.27], p = 0.93), `CFS` fatigue (-1.55, p = 0.38), and
    `DSQ-PEM` (OR = 0.85, p = 0.83) were null.
13. **`Neuromod-COV` (`NCT04944147`, DOI `10.64898/2026.05.11.26352906`,
    *medRxiv* May 14, 2026, N = 60, open-label CT/PMR with double-blind tDCS):**
    Primary cognitive training vs progressive muscle relaxation on untrained
    working memory was null (beta = +1.59 [-1.30, +4.48], p = 0.278) with zero
    self-report gains; secondary active vs sham tDCS showed nominal working
    memory improvement.

---

## 7. Explicitly Verified Exclusions

- **`FLALOC` Epicatechin (`NCT06064838`, `PMC12941747`, *J Clin Med* Feb 13,
  2026, N = 46):** Excluded from the chronic Long COVID ledger because Table 1
  reports time since symptom onset as 15.4 ± 9.4 days (subacute COVID, not
  >=12-week chronic Long COVID). Table 2 also contains an arithmetic error:
  Headache is 17/23 (73.9%) in active and 17/23 (73.9%) in placebo (sum = 34/46),
  yet printed as 36/46 (73.9%) overall.
- **`Viusid` (`PMID 42708315`, *Infect Disord Drug Targets* Sep 1, 2026, no
  registry ID reported):** Excluded because the abstract contradicts itself
  (Methods describes a "randomized double-blind placebo-controlled clinical
  trial" whereas Discussion refers to an "observational design") and prints
  mathematically inconsistent statistics (`MD -1.23; 95% CI -2.41 to -0.005;
  p < 0.001`, whereas a 95% CI ending at -0.005 implies two-sided p = 0.0450,
  not < 0.001).

---

## 8. Additional Details for the 18 Blinded CT.gov v2 Trials

- `NCT05965726` (RECOVER-VITAL, N = 964): 3 of 3 clusters null; 25d RD = -4.28
  pp (p = 0.244); 15d RD = -0.38 pp (p = 0.919); peer-reviewed details in
  Section 1.2 above.
- `NCT05965739` / `NCT05965752` (RECOVER-NEURO, N = 328): `ECog2` BrainHQ
  g = 0.000, CoRE +0.323 (p = 0.073), tDCS 0.000.
- `NCT05999435` (LAU-7b ESSOR, N = 272): `SF-36 PCS` g = -0.102 (p = 0.501);
  0 of 268 Week-12 sustained recoveries; Outcome #15 denominator mismatch gives
  apparent p = 1.04e-5 vs true 0.191.
- `NCT05970731` (Topical Beclomethasone, N = 16): `SIT` MCID at 1 month 66.7%
  (4 of 6) vs 28.6% (2 of 7), Fisher p = 0.286; posted estimate 2.14 [0.73,
  7.29].
