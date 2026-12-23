# Detailed Verification Notes: 2025–2026 Blinded Long COVID & ME/CFS RCT Benchmark

This document holds the full inclusion rules, upstream source links, expanded trial
verification notes (39 core chronic Long COVID + 1 ME/CFS = 40 core PAIS trials; 43
all chronic PAIS; 45 including acute-prevention; plus a separate 2-trial Fibromyalgia
companion benchmark), all 14 separate unblinded or single-blind comparator trials,
4 explicitly verified exclusions, and 1 secondary-only record held pending its
paywalled primary letter, backing [README.md](README.md). Research use only; not
clinical advice.

## Inclusion Rules, Coverage Limits, and Upstream Sources

### Selection Rule and Scope Caveats

- **ClinicalTrials.gov v2 blinded trials (18 trials, N = 2,731; mixes consented
  and randomized counts):** Interventional, randomized, double-, triple-, or
  quadruple-masked efficacy trials targeting Long COVID or PASC whose primary
  results were first posted to ClinicalTrials.gov from January 1, 2025 onward.
  Excludes feasibility-only `NCT05946551`, platform master records `NCT05595369`
  and `NCT06305780`, non-target POTS trials, non-randomized or single-arm studies,
  and unblinded, assessor-blinded, or active-dose comparator trials audited
  separately below. Trial #1 (`RECOVER-VITAL`, `NCT05965726`) is also checked
  against its peer-reviewed *Lancet Infectious Diseases* publication
  (`PMC13673146`, Baden et al., Aug 31, 2026; erratum `PMID 42962684` Dec 2026
  indexed, not yet read).
- **Published or preprint core participant-blinded chronic PAIS benchmarks (22
  trials: 21 Long COVID `#19–#39`, N = 3,297 -> 39 core chronic LC, N = 6,028;
  plus 1 ME/CFS `#40`, N = 38 randomized -> 40 core chronic PAIS, N = 6,066):**
  Six original 2025–2026 benchmarks (`#19–#24`, N = 671; note Row 22, Stortz
  `IAMPOCO`, `NCT05841498`, is single-blind participant-masked crossover), five
  2026 core chronic Long COVID RCTs (`#25–#29`, N = 842), ten newly audited
  2025–2026 chronic Long COVID RCTs (`#30–#39`, N = 1,784, zero duplicates), and
  one IOM-2015 ME/CFS trial (`#40 Solriamfetol`, N = 38 randomized / 44 CT.gov).
  Published journal rows outside ClinicalTrials.gov are not guaranteed to be an
  exhaustive global census.
- **Extended blinded chronic ILD, feasibility, and safety-primary pilots (3
  trials, `#41–#43`, N = 163; total 43 chronic PAIS trials, N = 6,229):**
  Post-COVID interstitial lung disease (`Nintedanib`, `NCT04619680`, N = 103,
  null), feasibility-primary home radiofrequency magnetic therapy (`Microtesla
  MMT`, `NCT06739668`, N = 30, feasibility met), and safety-primary Phase IIa
  `BC007 / Rovunaptabin reCOVer` (`EudraCT 2022-001781-35`, `PMC12304723`,
  N = 30, TEAEs primary p = 0.130, with verified abstract t-value mislabeling).
- **Blinded acute-COVID-to-Long-COVID prevention trials (2 trials, `#44–#45`,
  N = 2,032; total 45 listed PAIS trials, N = 8,261):** Distinct acute-infection
  (`<= 5` days from onset) prevention setting (`PANORAMIC Norway` N = 144, early
  stop with RR = 0.60, p = 0.039 amid 86% vs 18% dysgeusia on plain placebo;
  `SCORPIO-HR` N = 1,888 mITT, null).
- **Separate Fibromyalgia Companion Benchmark (2 trials, N = 520; strictly
  excluded from PAIS denominators):** `Rozanolixizumab` (`NCT05643794`, N = 63,
  quadruple-blind anti-FcRn, two-sided p = 0.129 null — fifth blinded human
  IgG/plasma-removal null alongside `#10`, `#21`, `#22`, `#23`) contrasted with
  pivotal Phase 3 `TNX-102 SL 5.6 mg` (`RESILIENT`, `NCT05273749`, N = 457,
  quadruple-blind, ES = 0.38, p < 0.001, FDA-approved Aug 2025, with local oral
  hypoesthesia unblinding caveat).

### Companion Deep-Audit Module

- [`aer002-2026-natcommun-rct/`](../aer002-2026-natcommun-rct/): Open-IPD audit
  of Trial #14 (`NCT05877508`, *Nature Communications* Sep 30, 2026,
  `PMC13720204`, N = 36). Trials #9 (`NCT04809974`, nicotinamide riboside), #10
  (`NCT05633407`, efgartigimod), and #23 (`ISRCTN13629437`, plasma exchange) are
  summarized directly within this benchmark script.

### Live Upstream Public Sources

- **ClinicalTrials.gov v2 REST API:** 18 posted blinded trials plus
  `NCT05430152`, `NCT05841498`, `NCT04842448`, `NCT05445674`, `NCT05638633`,
  `NCT05619653`, `NCT05497089`, `NCT05857124`, `NCT05874089`, `NCT04619680`,
  `NCT06739668`, `NCT05852873`, `NCT05305547`, and separate comparators
  `NCT06404073`, `NCT06268288`, `NCT06133075`, `NCT06136871`, `NCT06476496`,
  `NCT06124625`, `NCT06214455`, `NCT05731570`, `NCT04944147`, and `NCT06064838`.
- **Peer-reviewed update to #1 (`RECOVER-VITAL`):** Baden et al., *Lancet Infect
  Dis* (Aug 31, 2026), [`PMC13673146`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13673146/),
  DOI `10.1016/s1473-3099(26)00406-8`; erratum `PMID 42962684` (*Lancet Infect
  Dis* Dec 2026, not yet read).
- **Original Benchmarks #19–#24:** Naik/Nacul LDN (`10.64898/2026.10.22.26363582v1`),
  Stortz `IAMPOCO` (`PMC13272180`, `PMID 42318167`), Kjellberg `HOT-LoCO`
  (`PMC11997836`), España-Cueto `PLEX` (`PMC11850642`), Bihariesingh-Sanchit
  `Sur-Long-Covid` (`Zenodo 21570751`), and Gágyor `PreVitaCOV` (`PMC13720163`,
  `mmc1.docx`).
- **New Core Benchmarks #25–#29:** Puntmann `Myoflame-19` (*Nat Commun* Jul 30,
  2026, [`PMC13424660`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13424660/)),
  `Temelimab` (*Brain Behav Immun* Jul 6, 2026, `PMID 42409185`, corrigendum
  `PMID 43003744`), Dai `Ginseng Guben` (*J Integr Med* Oct 29, 2026,
  `PMID 43034128`), `Photobiomodulation` (*eClinicalMedicine* Jan 13, 2026,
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

Ivabradine's main effect showed no significant difference on all 6 endpoints
(p = 0.1119–0.8095). The p = 0.0023–0.0080 interaction terms arise because
`Placebo + Coordinated Care` improved very little, whereas `Placebo + Usual
Care` matched or outperformed `Ivabradine + Coordinated Care` on every symptom
and quality-of-life scale.

### 1.2 `RECOVER-VITAL` Peer-Reviewed Update (Baden et al., *Lancet Infect Dis* Aug 31, 2026, `PMC13673146`)

Upgrading Trial #1 (`NCT05965726` / `NCT05595369`, 964 randomized / 959 mITT)
from registry summary to full peer-reviewed XML confirms no significant benefit
on all three primary endpoints (Cognitive 25d +3.2% [-10.4, +16.8], p = 0.65;
15d -2.2%, p = 0.74; Autonomic 25d -6.4%, p = 0.30; 15d -0.1%, p = 0.99;
Exercise 25d -7.8%, p = 0.19; 15d +0.9%, p = 0.88). In Table 2, the 25-day
Paxlovid exercise-performance secondary outcome was nominally lower than
ritonavir-matched placebo on one of six unadjusted secondary comparisons: 16 of
98 (16%) vs 34 of 103 (33%), adjusted difference -13.8% (95% CI -24.9 to -2.8,
p = 0.01); the authors explicitly write that this comparison "did not indicate a
treatment effect". An erratum is indexed (`PMID 42962684`, *Lancet Infect Dis*
Dec 2026; not yet read), so the earlier XML prose discrepancies (`p = 0.014` and
missing minus sign before 2.8) may already have been corrected. Table 3 shows
treatment-related adverse events in 136 (42%) on 25-day Paxlovid and 132 (41%)
on 15-day Paxlovid vs 90 (28.1%) on placebo (+14.0%, 95% CI 6.6% to 21.2%).

---

## 2. Blinded Deep Check: Fluvoxamine (`NCT05874037`)

In `NCT05874037` (191 consented, 149 of a planned 300 randomized [74 vs 75], 137
analyzed [66 vs 71]), the registry posts no statistical test for the primary
symptom outcome (change -47.3 ± 8.1 vs -31.1 ± 7.0 SE). Our own Welch test from
the posted means and standard errors gives -16.20 (95% CI -37.38 to +4.98,
p = 0.1326), an interval wide enough to include clinically meaningful benefit.
Our randomized intention-to-treat missing-data bounds are: BOCF -12.75
(p = 0.223), Copy-Reference -14.45 (p = 0.161), Jump-to-Reference -11.09
(p = 0.287), and Best-Case -17.86 (p = 0.084). Baseline depression was +9.90
points higher in Fluvoxamine (Welch p = 0.0273), post-randomization dropout was
2.03x higher (10.8% vs 5.3%), and non-serious adverse events more than doubled
(25 of 66 [37.9%] vs 13 of 71 [18.3%], OR = 2.72, Fisher p = 0.0131).

---

## 3. Original 6 Published/Preprint Blinded Benchmarks (`#19–#24`, N = 671)

- **#19 Naik / Nacul et al. (`NCT05430152`, *medRxiv* Oct 26, 2026, N = 160,
  Canadian Double-Blind LDN):** Our own two-one-sided equivalence (TOST)
  calculations from the preprint's reported 95% confidence intervals rule out
  the audit script's chosen literature MCID margins across all 5 primary and
  secondary outcomes plus PEM: `FSS` AMD -0.76 [-4.18, +2.67] vs ±4.70 margin
  (TOST p = 0.01208), `Pain VAS` +0.03 vs ±1.20 (p = 0.00001), `PQSymp-12` -0.70
  vs ±3.00 (p = 0.00796), `Daily steps` +5.00 vs ±1,000 steps/day (p = 0.00355),
  `EQ-5D-5L` +0.02 vs ±0.074 (p = 0.00934), and `PEM` +0.10 vs ±0.40
  (p = 0.01471). Nominal sex interaction (p = 0.006) fails BH-FDR across 24
  Table S3 tests (q = 0.1440; Wk-16 Wald p = 0.0740). Fewer LDN participants
  reached 4.5 mg (76.7% vs 90.8%, Fisher p = 0.0254), with higher total AEs
  (405 vs 300, IRR = 1.317, p = 0.00030).
- **#20 Kjellberg et al. (`HOT-LoCO`, `PMC11997836`, `NCT04842448`, 80
  randomized, 79 analyzed; prospectively registered):** Sham HBOT (10 sessions);
  no significant difference on `RAND-36` PF (+0.63 [-7.04 to +8.29], p = 0.87)
  or RP (+2.35 [-5.95 to +10.66], p = 0.57 — note upper CI exceeds the trial's
  10-point threshold). The authors report an exploratory 52-week result
  (p = 0.033) and judge the trial likely underpowered.
- **#21 España-Cueto et al. (`PLEX`, `PMC11850642`, `NCT05445674`, N = 50):**
  Sham plasma exchange (6 sessions). The report states the primary endpoint was
  safety and no formal sample-size calculation was performed (writing that the
  sample does not allow fully ruling out an effect), whereas the registry lists
  safety plus two day-90 efficacy outcomes as primary (called secondary in the
  report); functional grade 1–2 at day 90 occurred in 6/25 vs 10/25;
  study-related AEs were 24 of 25 (96%) vs 16 of 25 (64%, Fisher p = 0.0106).
- **#22 Stortz et al. (`IAMPOCO`, `PMC13272180`, `PMID 42318167`, `NCT05841498`,
  N = 40, single-blind participant-masked crossover):** 56.4% vs 8.2%
  GPCR-autoantibody clearance across 9 targets (8 of 9 p < 0.001), yet 0 of 6
  clinical endpoints showed significant improvement (sham numerically better on
  `MFI-20` -5.6 vs -3.1 and `Bell` +2.6 vs 0.0).
- **#23 Bihariesingh-Sanchit et al. (`Sur-Long-Covid`, `ISRCTN13629437`,
  `Zenodo 21570751`, N = 18):** Sham crossflow TPE pilot whose stated primary
  endpoint was within-group and which could reliably detect only differences of
  about 1.4 SD; 0 of 24 PRO DiD favored TPE (Day-90 Chalder DiD -1.21,
  p = 0.745; disclosed sex imbalance p = 0.0128; acute Day-28 Hb DiD -0.57
  mmol/L, p = 0.044).
- **#24 Gágyor et al. (`PreVitaCOV`, `PMC13720163`, `NCT05638633`, 323
  randomized, 315 treated, 310 analyzed):** Quadruple-blind 2x2 factorial
  prednisolone + B1/B6/B12. Vitamin B showed no significant difference
  (`PROMIS` -0.1, 95% CI -1.2 to +1.0, p = 0.85, 0 of 8). Prednisolone improved
  Day-28 `PROMIS` Total (-1.4 [-2.5 to -0.4], p = 0.008) and all seven reported
  Day-28 secondary endpoints favored prednisolone (p < 0.001 to 0.02, including
  1-min Sit-to-Stand +1.8, p = 0.005). Our two-arm marginal Bang Blinding Index
  from `eTable 4` is +0.059 / +0.156; the paper's own participant Bang indices
  are 0.22 (prednisolone) and 0.25 (placebo). As the authors state, the Day-28
  difference stayed below the prespecified 3.0-point MCID and disappeared off
  drug in post-hoc follow-up (`eFigure 1` Day 60 p = 0.35, Day 180 p = 0.38),
  with more total AE events (456 in 162 vs 364 in 161, +24.5%; drug-related
  47.5% vs 37.9%, p = 0.0918).

---

## 4. Five New Core 2026 Blinded Chronic Trials (`#25–#29`, N = 842)

1. **#25 `Myoflame-19` (Puntmann et al., *Nat Commun* Jul 30, 2026,
   `NCT05619653`, `PMC13424660`, 279 randomized of 280 planned / 246 analyzed,
   quadruple-blind):** 16 weeks of losartan plus prednisolone vs matching
   placebos in post-COVID cardiac inflammation defined by CMR. Primary
   heart-imaging outcome (`ΔLVEF`) showed no significant difference on the
   prespecified unpaired t-test (+0.74 pp, 95% CI -0.14 to +1.62, p = 0.10),
   whereas supportive baseline-adjusted ANCOVA gave +0.99 pp (0.15 to 1.83,
   p = 0.021). Quality of life did not change, and intervals crossed zero for
   all three named symptom measures (modified Canadian Chest Pain -4.8 pp
   [-17.3, +7.6], NYHA -8.1 pp [-20.6, +4.3], LC symptom burden -7.7 pp
   [-18.9, +3.6]) and CMR tissue mapping (native T1 -2.46 ms [-8.35, +3.42], T2
   -0.31 ms [-1.16, +0.53]). Other Table 3 physiological/laboratory measures
   (e.g., systolic BP -4.81 mmHg [-7.35 to -2.27], diastolic BP, CRP, cell
   counts, lipids, HbA1c, BMI, TSH) and Table S5 abdominal pain (-11.9 [-23.6 to
   -0.2]) had intervals excluding zero.
2. **#26 `Temelimab` (*Brain Behav Immun* Jul 6, 2026, `NCT05497089`,
   `PMID 42409185`, N = 203, quadruple-blind; abstract only):** 24 weeks of IV
   monthly 54 mg/kg anti-HERV-W-ENV monoclonal antibody vs placebo in
   HERV-W-ENV-positive Long COVID patients. The abstract gives only mean falls
   on `PROMIS` Fatigue SF 7a (3.2 points on temelimab vs 3.8 points on placebo,
   reported as no difference, without interval, p-value, or responder
   proportions); the registered primary outcome (proportion improving by >= 3
   points at week 24) is not reported in the abstract. A corrigendum is indexed
   (`PMID 43003744`, not yet read).
3. **#27 `Ginseng Guben RSGB` (Dai et al., *J Integr Med* Oct 29, 2026,
   `ChiCTR2300069518`, `PMID 43034128`, N = 264, double-blind; abstract only):**
   Prospectively registered March 20, 2023 (target 132 + 132); time since
   infection / illness duration is not stated in the abstract or WHO registry
   record. Primary mITT Week-8 Chalder Fatigue score showed no significant
   difference (-16.0 ± 5.7 vs -15.4 ± 5.7, p = 0.404), and 0 secondary outcomes
   differed. A pre-specified exploratory subgroup (`CFQ >= 22`, n = 90) gave
   nominal p = 0.027 (-20.7 vs -17.8).
4. **#28 `Photobiomodulation itPBM` (*eClinicalMedicine* Jan 13, 2026,
   `NCT05857124`, `PMC12947646`, 43 randomized / 41 analyzed, triple-blind
   sham):** The paper states it targeted 36 participants (matching the CT.gov
   entry) but enrolled 43. Primary Day-56 Creyos composite showed no significant
   difference (+0.043, 95% CI -0.007 to +0.092, p = 0.088; across all 43, about
   +0.04, p ~ 0.09), yet the authors' discussion nevertheless describes the
   primary endpoint as met ("the primary endpoint was met as specified").
   Mobility favored sham (p = 0.007, placed by the results text in participants
   under 45 on an exploratory EQ-5D item), and an exploratory under-45 subgroup
   gave nominal p = 0.028.
5. **#29 `VSL#3 DELong#3` (*Br J Biomed Sci* Jul 27, 2026, `NCT05874089`,
   `PMC13455643`, 53 randomized / 48 analyzed, double-blind):** Single-centre
   4-week probiotic trial reporting a fatigue gain in those who adhered (median
   30-month Long COVID; people with an ME/CFS diagnosis excluded; 25 VSL#3 and
   28 placebo randomized, 5 excluded post-randomization for low adherence -> 23
   vs 25 per-protocol). Registry `NCT05874089` (first submitted May 21, 2023 for
   a stated November 3, 2022 start; last updated May 24, 2023, status unknown)
   lists 96 estimated, whereas the paper itself states a plan of "at least 53".
   Table 2 reports CFS median percent reduction 24.24% vs 6.06% (p = 0.03738)
   and responders 68.0% vs 35.7% (p = 0.019). Three reporting caveats warrant
   independent replication: (i) the responder percentages (68.0% = 17/25 and
   35.7% = 10/28; chi-square p = 0.019) are for all 53 randomized people
   (Methods state primary analyses were performed in both ITT and per-protocol
   populations), although the paper does not state this explicitly and
   "responder" is not defined in the article or its supplement; (ii) the
   supplement states p-values were false-discovery-rate corrected (so tied
   values such as p = 0.03738 are expected; fitting an FDR correction across the
   21 rows of Table 2 is an inference, not stated in the paper); and (iii) the
   Figure 2 caption specifies a one-tailed Mann-Whitney test.

---

## 5. Ten Additional Core Long COVID (`#30–#39`), ME/CFS (`#40`), Extended Pilots (`#41–#43`), Acute Prevention (`#44–#45`), and Fibromyalgia Companion (`FM-A`, `FM-B`)

### 5.1 Newly Audited Core Chronic Long COVID (`#30–#39`, N = 1,784) and ME/CFS (`#40`, N = 38)

1. **#30 `PAX LC` (Sawano et al., *Lancet Infect Dis* Aug 2025, `NCT05668091`,
   `PMID 40188838`, N = 100, quadruple-blind):** 15-day nirmatrelvir-ritonavir vs
   ritonavir-placebo. Primary Day-28 `PROMIS-29 PHSS` adjusted difference -0.55
   (-2.32 to +1.21, p = 0.54; drug +0.45 vs placebo +1.01). Drug-related TEAEs
   76% (35/46) vs 55% (27/49), driven by dysgeusia; 0 SAEs.
2. **#31 `India Colchicine` (Bassi et al., *JAMA Intern Med* Dec 2025,
   `CTRI/2021/11/038234`, `PMC13374639`, N = 346 mITT, double-blind):** 26 weeks
   of colchicine across 8 hospitals. Primary 52-week `6MWT` +35.5 vs +29.96 m,
   difference +5.59 m (-9.00 to +20.18, p = 0.45). All predefined PROs and
   inflammatory markers null; tiny non-clinical `FEV1/FVC` difference +0.04
   (p = 0.001).
3. **#32 `Korea Metformin / UDCA` (Lim et al., *Ann Intern Med* Apr 2026,
   `KCT0009342`, `PMID 41771135`, N = 396, double-blind 1:1:1):** 14 days of
   metformin (1,500 mg/d), UDCA (900 mg/d), or double placebo (mean 9.8 months
   post-infection). Week-8 PASC recovery 63.6% (84/132) metformin, 68.2% (90/132)
   UDCA vs 68.2% (90/132) placebo; score changes -10.05 and -10.62 vs -10.43.
4. **#33 `Japan Donepezil` (Nakamura et al., *JAMA Netw Open* Mar 2025,
   `jRCT2031220510`, `PMC11915061`, N = 120 enrolled / 110 analyzed,
   double-blind):** 3 weeks of low-dose donepezil (3–5 mg/d). Primary Week-3
   `CFQ` adjusted difference +0.34 (-2.23 to +2.91, p = 0.79); all Week-3 and
   Week-8 secondary outcomes null; 0 SAEs. A 2026 SITH-1 subgroup report
   (`PMC13275412`, n = 73) is post-hoc.
5. **#34 `Swiss PYCNOVID` (Kopp et al., *medRxiv* Jun 20, 2025 preprint, DOI
   `10.1101/2025.06.12.25329489`, `NCT05890534`, N = 153, quadruple-blind):**
   12 weeks of Pycnogenol 200 mg/d in chronic Long COVID (median 101 weeks).
   Primary Week-12 `EQ-VAS` unadjusted +5.4 vs +7.9 placebo; adjusted β = +0.54
   (-3.45 to +4.54, p = 0.79); all secondaries null; AEs 31 vs 18. Tagged
   explicitly as preprint (secondary validation papers appeared in *PLoS One* and
   *BMJ Open* in 2026).
6. **#35 `REGAIN Oxaloacetate` (Vernon et al., *Front Neurosci* 2025,
   `NCT05840237`, `PMC12313680`, N = 69 randomized of 100 target [70 on CT.gov],
   triple-blind):** Distinct from ME/CFS `RESTORE-ME`. Primary Day-42 `CFQ`
   -7.36 ± 1.40 vs -6.63 ± 1.38 (t = -0.38, p = 0.710, d = -0.093; 0/11 items
   significant). Terra Biological funded and co-authored; TEAEs 43% vs 29%;
   abstract emphasizes secondary Day-21 `DSQ-SF` and baseline-imbalanced
   `RAND-36` Energy (RM-ANOVA interaction p = 0.44).
7. **#36 `4-Arm HBOT / NBO` (D'hoore et al., *Diving Hyperb Med* Jun 2025,
   `PMID 40544138`, `PMC12267068`, N = 101, double-blind):** Distinct from
   `HOT-LoCO` (#20). Four chamber pressure/O2 arms (2.5/1.0 ATA × 100%/40%/21%
   O2, 10 sessions): no significant differences between any arms on symptom
   scales, 6MWT, or 5 neurocognitive tests. PMC XML contains abstract only (PDF
   full text; no trial registry ID listed in Medline metadata).
8. **#37 `CES` (Kroll et al., *Respiration* 2025, `NCT05126511`, `PMID 40706565`,
   N = 40, triple-blind):** 21-day sham cranial electrotherapy adjunct during
   rehab. Primary Day-21 `BAI` between-group p = 0.82 (anxious BAI >= 16 subgroup
   n = 20: p = 0.69). Small single-centre pilot focused on anxiety.
9. **#38 `tDCS + Cognitive Training` (Vidal et al., *Brain Stimul* 2025,
   `NCT05389592`, `PMID 40848897`, N = 60 randomized / 52 analyzed,
   quadruple-blind):** 20 sessions of active vs sham prefrontal tDCS + app CT.
   Six primary neuropsychological tests: 3 of 6 nominally p = 0.034, 0.039, 0.046
   (ES = 0.07–0.08, CIs touch 0.00) and 3 of 6 non-significant -> exact
   Benjamini-Hochberg lower bound across all 6 tests is `q >= 0.092` (0 of 6 pass
   5% FDR). Anxiety and depression null; blinding intact (p > 0.20); eligibility
   listed "within past 6 months" on CT.gov (chronicity `>= 12` weeks should be
   confirmed in paywalled full text).
10. **#39 `REVIVE Brazil` (Reis et al., *Ann Intern Med* Nov 2026, `NCT06128967`,
    `PMID 42832803`, Retraction & Republication Notice `PMID 42832813`, N = 399,
    quadruple-blind adaptive):** 90 days to 24 months post-infection. Fluvoxamine
    100 mg BID vs extended-release metformin (750 -> 500 mg BID, stopped for
    futility and AEs 45.1%/42.5%) vs placebo. Fluvoxamine `FSS` mean difference
    -0.43 at Day 60 and -0.58 at Day 90 (posterior probability of superiority
    99%). Major caveats: retracted and republished over unreported metformin dose
    changes (`PMID 42832813`), and reported lower AEs on fluvoxamine (24.0%) than
    placebo (35.5%) — opposite to US quadruple-blind fluvoxamine `#4 NCT05874037`
    (null p = 0.133, 2.1x higher AEs 37.9% vs 18.3%).
11. **#40 `Solriamfetol ME/CFS` (Young et al., *J Psychopharmacol* Nov 2025,
    `NCT04622293`, `PMID 40958377`, N = 38 randomized [44 on CT.gov; CT.gov
    results not posted], triple-blind Phase 4):** IOM-2015 ME/CFS adults. Primary
    `FSI` tested at two timepoints with unadjusted t-tests: Week 6 null
    (p = 0.270), Week 8 nominally positive (p = 0.039) -> two-timepoint BH-FDR
    `q = 0.078`. Secondary `BRIEF-A GEC` Week 8 p = 0.012 (metacognition p = 0.004,
    behavioral regulation p = 0.574). Stimulant/wakefulness AEs (sleep loss,
    headache) pose unblinding risk.

### 5.2 Extended Blinded Chronic (`#41–#43`) and Acute-Prevention (`#44–#45`) Trials

Described individually because these five trials have distinct populations or
primary aims:

- **#41 `Nintedanib Post-COVID ILD` (`NCT04619680`, `PMID 42316804`, *Ann Am
  Thorac Soc* Jun 18, 2026, 103 of 170 target, triple-blind):** Stopped early;
  primary Day-180 FVC change showed no significant difference (+147.55 vs
  +167.72 mL, diff -20.17 mL [-138.54, +98.20]), as did CT fibrosis (-0.43
  [-3.34, +2.47]), 6MWD, DLCO, and PROs.
- **#42 `Microtesla MMT Pilot` (`NCT06739668`, `PMC13644367`, *Brain Commun*
  Sep 28, 2026, N = 30, 2:1 sham, quadruple-blind):** Primary endpoint was
  feasibility/safety and was met (100% treatment adherence among completers, 0
  device AEs). Exploratory Week-8 cognitive subtests gave unadjusted p = 0.026,
  0.044, and 0.049 across a multi-test battery; between-group anxiety change
  showed no significant difference (p = 0.057).
- **#43 `BC007 / Rovunaptabin reCOVer` (Hohberger et al., *eClinicalMedicine*
  Jul 2025, `EudraCT 2022-001781-35` / `DRKS00032237`, `PMC12304723`, N = 30,
  double-blind Phase IIa + crossover):** Primary and co-primary endpoints were
  **safety (TEAEs at Day 28 and Day 70)** (9 vs 5 events, 43% vs 19%, p = 0.130),
  placing it in extended safety pilots rather than core efficacy trials. Direct
  check of `PMC12304723` Table 3 confirms a verbatim abstract mislabeling: the
  abstract reports `FACIT (effect size = 2.10, p = 0.0378)`, `Bell (effect size =
  3.64, p = 0.0004)`, and `FSS (effect size = -2.66, p = 0.0088)`, whereas Table 3
  shows 2.10, 3.64, and -2.66 are the **t-values** (actual baseline-adjusted mean
  differences are +2.91, +7.54, and -0.43; Table 3's `"SD"` column matches SE, and
  `SF-36 Vitality` prints `t = 2.97` despite `6.65 / 1.65 = 4.03`). Secondary
  objective `6MWT`, `Chalder`, `DSQ-PEM`, and `Borg` were all null; 30% (9/30) of
  placebo-first patients turned GPCR-fAAb negative by Day 7 without BC007; and the
  Discussion notes that Berlin Cures' larger Phase II `BLOC` trial (`NCT05911009`)
  failed its primary endpoint.
- **#44 `PANORAMIC Norway` (Oppegaard et al., *Lancet Infect Dis* Jul 16, 2026,
  `NCT05852873`, `PMID 42462744`, 144 randomized / 143 evaluated of 2,000
  planned, triple-blind):** Acute-phase (`<= 5` days onset) 5-day Paxlovid vs
  plain placebo to prevent 3-month Long COVID. Stopped prematurely at 7.2%
  accrual with unblocked arm imbalance (66 vs 78). Reported 3-month Long COVID
  in 17 of 66 (26%) vs 33 of 77 (43%), RR = 0.60 (0.37–0.98, p = 0.039). Using
  a plain rather than ritonavir-matched placebo produced taste/smell disturbance
  in 57 of 66 (86%) vs 14 of 78 (18%, exact Fisher p = 4.5e-17), creating
  substantial functional unblinding risk on a self-reported outcome.
- **#45 `SCORPIO-HR / ACTIV-2d` (*Antimicrob Agents Chemother* Dec 9, 2026,
  `NCT05305547`, `PMID 43158688`, 1,888 mITT of 2,093 randomized,
  double-blind):** Large Phase 3 acute-phase (`<= 5` days onset) 5-day
  ensitrelvir vs placebo prevention trial. Prespecified Long COVID outcomes
  showed no significant difference: Day 29 + Week 12 24.0% (227/945) vs 23.4%
  (221/943), RR = 1.02 (0.87–1.20); Week 12 + Week 24 22.9% (216/945) vs 22.7%
  (214/943), RR = 1.01 (0.85–1.19). A post-hoc baseline viral-culture-positive
  subgroup had Week-24 RR = 0.74 (0.57–0.97).

### 5.3 Separate Fibromyalgia Companion Benchmark (2 Trials, N = 520)

Kept strictly outside the Long COVID / ME/CFS counts for mechanistic comparison:

- **FM-A `Rozanolixizumab` (Goebel et al., *Lancet Rheumatol* Nov 2026,
  `NCT05643794`, `PMID 42748952`, CT.gov results posted Jul 2025, N = 63,
  quadruple-blind Phase 2A):** Anti-FcRn IgG depletion in severe fibromyalgia.
  Primary Week-12 `BPI-SF` Interference LSMD -0.54 (-1.24 to +0.16), two-sided
  p = 0.129 (met exploratory one-sided α = 0.10 threshold at p = 0.065; authors
  conclude "did not demonstrate broad efficacy"). Directly parallels the four
  blinded Long COVID / POTS IgG- or plasma-removal trials (`#10 Efgartigimod`,
  `#21 PLEX`, `#22 IAMPOCO`, `#23 Sur-Long-Covid TPE`), making 5 of 5 blinded
  human IgG-removal trials null at two-sided 5% (N = 224 combined).
- **FM-B `TNX-102 SL 5.6 mg (RESILIENT)` (Lederman et al., *Pain Med* Jan 2026,
  `NCT05273749`, `PMC12773742`, FDA approved Aug 15, 2025, N = 457,
  quadruple-blind Phase 3):** Bedtime sublingual cyclobenzaprine targeting
  nonrestorative sleep. Primary Week-14 daily NRS pain -1.8 vs -1.2 (LSMD -0.7
  [-1.0, -0.3], ES = 0.38, p < 0.001) and 6 of 6 key secondaries (PGIC, FIQR,
  PROMIS Sleep & Fatigue) p <= 0.001. Local oral TEAEs (oral hypoesthesia 23.4%
  vs 0.4%, abnormal taste 11.3% vs 0.9%, oral paresthesia 6.9% vs 0.9%) create
  unblinding risk; serves as an essential positive-control comparator showing
  that blinded symptom trials can succeed in fibromyalgia.

---

## 6. Separate Unblinded, Single-Blind, and Active-Dose Comparators (14 Trials)

These 14 trials are excluded from the double-blind core ledger because participants
were not masked to a placebo or sham control (or, in #11 `PAuSing-pCF` and #14
`COVIVA taVNS`, explicitly conducted as single-blinded sham pilots).

### 6.1 Original 8 Comparators (N = 733)

1. **`NCT06404073` (`RECOVER-ENERGIZE` Structured Pacing, N = 300, open-label):**
   Unblinded Week-12 `mDSQ-PEM` Frequency (-0.46) and Severity (-0.47) improved;
   Primary #3 Duration showed no significant difference (OR = 0.66 [0.42, 1.03];
   >=24 h crashes 53.2% vs 57.1%, p = 0.549), and objective Fitbit steps showed
   no significant difference across all 3 visits (p = 0.323–0.934, 27%–47%
   missing).
2. **`NCT06268288` (Mayo Adolescent POTS `gammaCore` nVNS, N = 40, single-blind):**
   All 3 primaries showed no significant difference (`COMPASS-31` p = 0.8747,
   `Child FDI` p = 0.9020, `HUTT ΔHR` p = 0.7232); secondary `PHQ-9` p = 0.0336.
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
   Cleanly reported primary with no significant difference (`SF-12 PCS`
   p = 0.839; 1-min Sit-to-Stand p = 0.910; sole nominal `WAI` p = 0.031 fails
   BH-FDR q = 0.310).
7. **`PMC13393770` / `DRKS00040598` (`PsyLoCo`, N = 48, open-label waitlist):**
   Cleanly reported 3 of 3 no significant difference (`SSS-8` p = 0.091,
   waitlist numerically better; `PHQ-9` p = 0.251; `GAD-7` p = 0.588; 39.6%
   complete-case attrition).
8. **`NCT06214455` (Intermittent Fasting vs TRE Crossover, N = 77 / 58
   completers, single-blind):** Unblinded `LC-Score` p = 0.0021 and `#Symptoms`
   p = 0.0003 with 24.7% attrition, 0 objective endpoints, and no carryover
   table.

### 6.2 Five Additional Late-2026 Comparators (N = 2,182 enrolled; 383 co-enrolled in `STIMULATE-ICP`)

9. **`STIMULATE-ICP` Drug (`ISRCTN10665760`, `PMID 42419335`, *Lancet Infect
   Dis* Jul 8, 2026, N = 778, open-label):** All 4 arms dropped mean FAS -4.3
   points (36.8 to 32.5) at 12 weeks. Small nominal differences vs usual care
   for colchicine (-1.49 [-2.92, -0.06], p = 0.041) and famotidine+loratadine
   (-1.48 [-2.88, -0.08], p = 0.038) were ~4% (below the trial's >10% MCID) and
   vanished by Week 24 off-drug; rivaroxaban showed no significant difference
   (-1.06, p = 0.139; 5 of 10 SAEs).
10. **`STIMULATE-ICP` Care Pathway (`ISRCTN10665760`, `PMC13472957`, *Nat Med*
    Jul 28, 2026, N = 1,152 across 122 PCN clusters, 383 co-enrolled in Drug;
    open-label cluster):** Primary 12-week FAS (Table 3, N = 870) showed no
    significant difference for multi-organ MRI (+0.092, p = 0.691), digital
    rehab (-0.264, p = 0.245), or both (-0.085, p = 0.710).
11. **`PAuSing-pCF` taVNS (`ISRCTN18015802`, DOI `10.3310/nihropenres.14236.1`,
    *NIHR Open Res* May 20, 2026, N = 114 / 90 completers, single-blind sham):**
    Primary 8-week `F-VAS` showed no significant difference in both ITT and CACE
    (`sham vs taVNS` +2.76 [-5, +11], p = 0.50; `placebo vs taVNS` +2.05 [-6,
    +10], p = 0.62), with no further gain at 16 weeks.
12. **`Vanova` Cognitive Rehabilitation (`NCT05731570`, `PMC13324862`, *JAMA
    Netw Open* Jul 1, 2026, 78 randomized of 88 planned, single-blind assessor
    vs TAU):** Unblinded self-reported 3-month `BGSI` goal attainment rose
    (+2.88 [2.03, 3.73], p < 0.001, d = 1.57), whereas objective `RBANS` total
    (+0.19 [-3.90, +4.27], p = 0.93), `CFS` fatigue (-1.55, p = 0.38), and
    `DSQ-PEM` (OR = 0.85, p = 0.83) showed no significant difference.
13. **`Neuromod-COV` (`NCT04944147`, DOI `10.64898/2026.05.11.26352906`,
    *medRxiv* May 14, 2026, N = 60, open-label CT/PMR with double-blind tDCS):**
    Primary cognitive training vs progressive muscle relaxation on untrained
    working memory showed no significant difference (beta = +1.59 [-1.30,
    +4.48], p = 0.278) with zero self-report gains; secondary active vs sham
    tDCS showed nominal working memory improvement.
14. **`COVIVA taVNS` (Gierthmuehlen et al., *Neurol Ther* Jun 2026,
    `DRKS00031974`, `PMC13172187`, `PMID 41926033`, N = 45, explicitly
    single-blinded sham pilot):** 1:1:1 sham vs sub-threshold vs above-threshold
    auricular vagal stimulation for 4 weeks. Adherence met (`>80%`, 236 min/day),
    with no statistically significant differences between active and sham groups
    on co-primary `MFI-20` fatigue or secondary scales.

---

## 7. Explicitly Verified Exclusions (4 Records) and Held Record (1)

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
- **`C1-INH / Ruconest` (Melamed et al., *Front Neurol* 2025, `NCT04705831`,
  `PMC12631290`, `PMID 41281561`, N = 36 interim):** Excluded because verbatim
  Results state enrollment was "between 4 weeks and 3 months for all patients"
  (100% subacute, failing the `>= 12`-week chronic rule) and this is an unpowered
  Phase 1 descriptive interim analysis ("no sample size calculation was
  conducted") with zero between-arm statistical tests (within-arm placebo FSS
  changed 1.3 pts p = 0.066 vs C1-INH 0.6 pts p = 0.534), Pharming funding and
  medical writing, and self-contradictory SAE prose ("No SAEs were observed...
  One SAE (fatigue) was observed in the Arm 2 placebo group").
- **Biačková et al. 2026 / Klírová et al. 2024 home F3/F4 tDCS (`ISRCTN10942585`,
  *PLOS One* 21(6):e0351407, `PMID 42361028`, `Zenodo:21235449`; companion
  primary trial *Sci Rep* 14:2193, Jan 25, 2024, `PMID 38272997`,
  `PMC10810850`):** Excluded from the core 2025–2026 primary `>= 12`-week
  chronic Long COVID RCT benchmark on two scope rules: (i) the 2026 *PLOS One*
  article is a secondary exploratory EEG paper (`n = 26` analyzed, `0 of 56`
  microstate tests `p < 0.05`, min `p = 0.166`, and `0 of 2` F3–F4 connectivity
  tests) from a double-blind sham-controlled trial whose primary null clinical
  RCT was already published January 25, 2024 (`Klírová et al. 2024`, `n = 33`
  mITT, Week-4 `FIS` +11.7 favoring sham, 95% CI -11.1 to +34.5, `p = 0.6`,
  `BF10 = 0.163`), and (ii) eligibility enrolled participants `> 1 month`
  (`>= 4 weeks`) post-COVID rather than `>= 12 weeks`. Its clean open-data null
  is consistent with the 2025–2026 null tDCS trials (`#2`, `#15`, `#38`).
- **Held pending primary letter — `Anodal tDCS Magdeburg` (Mischke et al.,
  `DRKS00031294`, N = 40):** The open 2026 paper (`PMC12849268`, *BMC Neurosci*
  Jan 2026) explicitly states it reports secondary state-fatigue outcomes only
  (all null on subjective VAS and behavioral AX-CPT/Go-NoGo) and cites a
  paywalled *Brain Stimulation* 2025 letter (`PMID 40107657`, no PubMed abstract)
  for the primary trait-fatigue outcome. Held out of the core count until the
  primary letter is directly verified.

---

## 8. Additional Details for the 18 Blinded CT.gov v2 Trials

- `NCT05965726` (RECOVER-VITAL, N = 964): 3 of 3 clusters showed no significant
  difference; 25d RD = -4.28 pp (p = 0.244); 15d RD = -0.38 pp (p = 0.919);
  peer-reviewed details in Section 1.2 above.
- `NCT05965739` / `NCT05965752` (RECOVER-NEURO, N = 328): `ECog2` BrainHQ
  g = 0.000, CoRE +0.323 (p = 0.073), tDCS 0.000.
- `NCT05999435` (LAU-7b ESSOR, N = 272): `SF-36 PCS` g = -0.102 (p = 0.501);
  0 of 268 Week-12 sustained recoveries; Outcome #15 denominator mismatch gives
  apparent p = 1.04e-5 vs true 0.191.
- `NCT04652518` (Deupirfenidone LYT-100, N = 185): 6MWT Day 91 44.28 vs 48.77 m
  (p = 0.698); Part B is marked "Terminated" in the ClinicalTrials.gov record.
- `NCT05592418` (Rintatolimod / Ampligen, 80 randomized [40 + 40], 66 completed
  [36 + 30]): PROMIS Fatigue Wk 13 difference +0.03 (-3.04 to +3.10), p = 0.9851.
- `NCT05970731` (Topical Beclomethasone, 16 enrolled, 15 randomized, 13
  analyzed; n < 10 per arm): too small for a conclusion; `SIT` MCID at 1 month
  66.7% vs 28.6%, our Fisher p = 0.286 (no p-value posted); 3-month 66.7% vs
  42.9%; posted estimate 2.14 [0.73, 7.29].
