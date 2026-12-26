# Detailed Verification Notes: 2024–2026 Blinded Long COVID & ME/CFS RCT Benchmark and Placebo Meta-Analysis

Companion technical notes for [README.md](README.md). This document holds the
full inclusion rules, upstream source links, complete 46-trial core blinded
chronic post-acute infection syndrome (PAIS: 44 Long COVID + 2 ME/CFS) efficacy
ledger, segregated psychiatric-only outlier (`P-1`), extended chronic pilots
(`E-1` to `E-3`), acute-prevention trials (`A-1`, `A-2`), separate 2-trial
Fibromyalgia companion benchmark (`FM-A`, `FM-B`), all 14 separate unblinded or
single-blind comparators, 7 explicitly verified exclusions, 2 held records, the
10-trial completed-yet-unpublished blinded pipeline (11 ClinicalTrials.gov
records, N = 1,839; 0 blinded Daratumumab PAIS trials listed on ClinicalTrials.gov, with ResetME registered in EU CTIS under `2024-520094-13-00` and no posted results yet), and complete
blinded-placebo random-effects meta-analysis and 2027 Phase 2 sample-size
tables. Every live check and statistical calculation is recomputed directly by
`reproduce.py`. No small counts or range ends are printed. Research use only;
not clinical advice.

## Inclusion Rules, Coverage Limits, and Upstream Sources

### Selection Rule and Scope Caveats

- **ClinicalTrials.gov v2 blinded trials (18 original 2025–2026 posted trials,
  N = 2,731; mixes consented and randomized counts):** Interventional,
  randomized, double-, triple-, or quadruple-masked efficacy trials targeting
  Long COVID or PASC whose primary results were first posted to
  ClinicalTrials.gov from January 1, 2025 onward. Excludes feasibility-only
  `NCT05946551`, platform master records `NCT05595369` and `NCT06305780`,
  non-target POTS trials, non-randomized or single-arm studies, and unblinded,
  assessor-blinded, or active-dose comparator trials audited separately below.
  Trial #1 (`RECOVER-VITAL`, `NCT05965726`) is also verified against its
  peer-reviewed *Lancet Infectious Diseases* publication (`PMC13673146`, Baden
  et al., Aug 31, 2026; erratum `PMID 42962684` indexed, not yet read).
- **Published or preprint core participant-blinded chronic PAIS benchmarks (28
  additional core trials `#19–#46`, bringing the core ledger to 46 chronic PAIS
  trials: 44 Long COVID + 2 ME/CFS, N = 6,491):** Six original 2025–2026
  benchmarks (`#19–#24`, N = 671; note Row 22, Stortz `IAMPOCO`, `NCT05841498`,
  is a single-blind participant-masked crossover), five 2026 core chronic Long
  COVID RCTs (`#25–#29`, N = 842), ten additional 2025–2026 chronic Long COVID
  RCTs (`#30–#39`, N = 1,784), one IOM-2015 ME/CFS trial (`#40 Solriamfetol`,
  N = 38 randomized), and six newly verified 2024–2026 core blinded chronic
  PAIS trials (`#41–#46`, N = 425: five Long COVID and one ME/CFS, `RESTORE ME`,
  zero duplicate IDs across all 46 rows). Published journal rows outside
  ClinicalTrials.gov are not guaranteed to be an exhaustive global census.
- **Segregated psychiatric-only post-COVID outlier (`P-1`, N = 62 randomized /
  56 per-protocol):** `Psychobiotic` (`DRKS00026955`, `PMC13515863`) meets
  chronic (5–6 months) double-blind criteria but evaluated psychiatric anxiety
  and depression scales only (zero fatigue, PEM, or physical-function
  outcomes), so it is kept transparently outside the 46-trial core somatic PAIS
  denominator (43 of 46 = 93.5% core; 43 of 47 = 91.5% if included).
- **Extended blinded chronic pilots (`E-1` to `E-3`, N = 163) and acute
  prevention trials (`A-1`, `A-2`, N = 2,032; 51 listed PAIS trials,
  N = 8,686):** Post-COVID interstitial lung disease (`Nintedanib`),
  feasibility-primary home radiofrequency therapy (`Microtesla MMT`),
  safety-primary Phase IIa `BC007 / Rovunaptabin reCOVer`, and two acute-phase
  (`<= 5` days from onset) prevention trials (`PANORAMIC Norway`, `SCORPIO-HR`).
- **Separate Fibromyalgia Companion Benchmark (`FM-A`, `FM-B`, N = 520;
  strictly outside PAIS denominators):** `Rozanolixizumab` (`NCT05643794`,
  N = 63, anti-FcRn, two-sided p = 0.129 null — fifth blinded human
  IgG/plasma-removal null alongside `#10`, `#21`, `#22`, `#23`) contrasted with
  pivotal Phase 3 `TNX-102 SL 5.6 mg` (`RESILIENT`, `NCT05273749`, N = 457,
  FDA-approved Aug 2025, effect size 0.38, p < 0.001, directly contrasting with
  Long COVID `PREVAIL` `#41`).

### Companion Single-Trial Audit Modules

- [`aer002-2026-natcommun-rct/`](../aer002-2026-natcommun-rct/): Open-IPD audit
  of Trial #14 (`NCT05877508`, *Nature Communications* Sep 30, 2026,
  `PMC13720204`, N = 36).
- [`oxaloacetate-2024-restore-me/`](../oxaloacetate-2024-restore-me/): Detailed
  re-analysis of Trial #44 (`NCT05273372`, `PMC11632837`, Cash et al., *Front
  Neurol* 2024, N = 82 ME/CFS; two-sided intention-to-treat p = 0.269).

---

## 1. Complete Core Blinded Chronic PAIS Efficacy Ledger (`#1–#46`, N = 6,491)

*Enrollment totals mix consented and randomized counts. Row 22 is a
participant-blinded single-blind crossover; all other 45 core rows are double-,
triple-, or quadruple-blind.*

| # | Trial (ID, N) | Intervention | Live primary result |
|---:|---|---|---|
| 1 | RECOVER-VITAL (`NCT05965726`, 964) | Paxlovid 25d/15d vs Ritonavir+PBO | Null (3/3 primary; 25d Exer sec -13.8%, p = 0.01; erratum `PMID 42962684`) |
| 2 | RECOVER-NEURO (`NCT05965739`, 328) | BrainHQ +/- CoRE / tDCS vs Ctrl | Null (ECog2: BrainHQ g = 0.000; CoRE p = 0.073; tDCS g = 0.000) |
| 3 | LAU-7b ESSOR (`NCT05999435`, 272) | Fenretinide vs Placebo | Null (SF-36 PCS g = -0.102, p = 0.501); Out #15 denom bug (fake 1.04e-5 vs true 0.191) |
| 4 | Fluvoxamine US (`NCT05874037`, 191) | Fluvoxamine vs Placebo | Null (Welch p = 0.133, diff -16.2 [-37.4, +5.0]; 2.1x AEs 37.9% vs 18.3%) |
| 5 | Deupirfenidone (`NCT04652518`, 185) | LYT-100 vs Placebo | Null (6MWT Day 91: 44.28 vs 48.77 m, p = 0.698; Part B terminated) |
| 6 | RECOVER-AUTONOMIC (`NCT06305806`, 181) | Ivabradine 2x2 vs Placebo | Null (0/6 main effects; OHQ p = 0.3852) |
| 7 | Vortioxetine (`NCT05047952`, 149) | Vortioxetine vs Placebo | Null (Cog Z-score 0.332 vs 0.184, p = 0.2171) |
| 8 | Rintatolimod (`NCT05592418`, 80) | Ampligen vs Saline | Null (PROMIS Fatigue Wk 13 +0.03 [-3.04, +3.10], p = 0.9851) |
| 9 | Niagen / NR (`NCT04809974`, 72) | NR 2,000 mg/d vs Placebo | Null (14/14 cog; ECog g = +0.292, p = 0.342) |
| 10 | Efgartigimod (`NCT05633407`, 53) | Efgartigimod vs Placebo | Null (-75.2 pp IgG; 0/7 sig; COMPASS-31 p = 0.776) |
| 11 | Lithium (`NCT05618587`, 52) | Lithium vs Placebo | Null (Day 21: FSS p = 0.46; Brain Fog p = 0.79) |
| 12 | Stellate Ganglion Block (`NCT06253806`, 48) | SGB vs Sham (Parosmia) | Null (ODOR 1-mo med 9 vs 9; 3-mo 14 vs 11) |
| 13 | Ensitrelvir (`NCT06161688`, 40) | Ensitrelvir 5d vs Placebo | Null (PROMIS-29 Phys Day 10 g = +0.496, p = 0.118) |
| 14 | AER002 (`NCT05877508`, 36) | Anti-SARS-CoV-2 mAb vs Placebo | Null (PROMIS-29 Phys 40.9 vs 45.0, p = 0.0729) |
| 15 | Home tDCS (`NCT05092516`, 31) | Active vs Sham Home tDCS | Null (Inhibitory Control g = +0.201, p = 0.635) |
| 16 | Beet-It Nitrite (`NCT05618574`, 17) | Nitrate juice vs Placebo | Null (Fatigability p = 0.9461; Walking p = 0.4566) |
| 17 | IgPro20 (`NCT06524739`, 16) | SubQ IgG vs Placebo | Null, terminated early (Period-1 n <= 11 per arm) |
| 18 | Beclomethasone (`NCT05970731`, 16) | Topical steroid vs Placebo | Reduced analyzed subset; inconclusive (SIT MCID Fisher p = 0.286; posted est 2.14 [0.73, 7.29]) |
| 19 | Naik / Nacul LDN (`NCT05430152`, 160) | Low-Dose Naltrexone vs Placebo | Null (preprint; FSS -0.76 [-4.18, +2.67]; 5/5 + PEM pass TOST) |
| 20 | HOT-LoCO (`NCT04842448`, 80) | Hyperbaric Oxygen vs Sham | Null (RAND-36 PF +0.63 p = 0.87; RP +2.35 p = 0.57) |
| 21 | España-Cueto PLEX (`NCT05445674`, 50) | Plasma Exchange vs Sham | Null efficacy; safety primary; higher study-related AEs (Fisher p = 0.011) |
| 22 | Stortz IAMPOCO (`NCT05841498`, 40) | Immunoadsorption vs Sham (single-blind) | Null (56.4% vs 8.2% GPCR-Ab; 0/6 clinical) |
| 23 | Sur-Long-Covid TPE (`ISRCTN13629437`, 18) | Crossflow TPE vs Sham | Null pilot (0/24 PRO DiD; d90 Chalder -1.21, p = 0.745) |
| 24 | PreVitaCOV (`NCT05638633`, 323) | Prednisolone + Vit B (2x2) | Vit B null (p = 0.85); Pred d28 -1.4 (p = 0.008), <3.0 MCID, off-drug NS |
| 25 | Myoflame-19 (`NCT05619653`, 279) | Losartan + Prednisolone x 16w | Null prespecified t-test (`ΔLVEF` +0.74 pp, p = 0.10; ANCOVA p = 0.021; symptoms NS) |
| 26 | Temelimab (`NCT05497089`, 203) | Anti-HERV-W-ENV mAb x 24w | Abstract only: fatigue -3.2 vs -3.8 pts (no diff; corrigendum `PMID 43003744`) |
| 27 | Ginseng Guben (`ChiCTR2300069518`, 264) | Herbal oral liquid x 8w | Abstract only: CFQ -16.0 vs -15.4, p = 0.404 |
| 28 | Photobiomodulation (`NCT05857124`, 43) | Intranasal+transcranial PBM vs Sham | Null (Creyos +0.043 [-0.007, +0.092], p = 0.088; discussion calls met) |
| 29 | VSL#3 DELong#3 (`NCT05874089`, 53) | Probiotic x 4w vs Placebo | Small adherer gain (48 PP; CFS 24.2% vs 6.1%, p = 0.03738; Fig 2 one-tailed; undefined resp.) |
| 30 | PAX LC (`NCT05668091`, 100) | Paxlovid 15d vs Ritonavir+PBO | Null (d28 PROMIS-29 PHSS adj diff -0.55 [-2.32, +1.21], p = 0.54; TEAEs 76% vs 55%) |
| 31 | India Colchicine (`CTRI/2021/11/038234`, 346) | Colchicine 26w vs Placebo | Null (52-wk 6MWT +5.59 m [-9.00, +20.18], p = 0.45; all PROs & inflammation null) |
| 32 | Korea Metformin / UDCA (`KCT0009342`, 396) | Metformin / UDCA 14d vs Placebo | Null (Wk-8 recovery 63.6% Met, 68.2% UDCA vs 68.2% PBO) |
| 33 | Japan Donepezil (`jRCT2031220510`, 120) | Donepezil 3w vs Placebo | Null (110 analyzed; Wk-3 CFQ +0.34 [-2.23, +2.91], p = 0.79; Wk-3/8 sec null) |
| 34 | Swiss PYCNOVID (`NCT05890534`, 153) | Pycnogenol 12w vs Placebo | Null (medRxiv preprint; EQ-VAS adj β = +0.54 [-3.45, +4.54], p = 0.79; all sec null) |
| 35 | REGAIN Oxaloacetate (`NCT05840237`, 69) | Oxaloacetate 2,000 mg/d x 42d | Null (69/100 target; CFQ -7.36 vs -6.63, t = -0.38, p = 0.710; abstract spins sec) |
| 36 | 4-Arm HBOT / NBO (`PMC12267068`, 101) | 4-arm chamber O2 (10 sessions) | Null (no diff across 4 pressure/O2 arms on symptoms, 6MWT, or 5 neurocog tests) |
| 37 | CES (`NCT05126511`, 40) | Cranial electrotherapy + rehab | Null (Day-21 BAI between-group p = 0.82; anxious subgroup n = 20 p = 0.69) |
| 38 | tDCS + CT (`NCT05389592`, 60) | Prefrontal tDCS + Cog Training | Multiplicity-null: 3/6 unadj p = 0.034–0.046 (ES 0.07–0.08), 3/6 NS -> 0/6 BH-FDR (q >= 0.092) |
| 39 | REVIVE Brazil (`NCT06128967`, 399) | Fluvoxamine + Metformin adaptive | Retracted & republished (`PMID 42832813`): Fluvox FSS -0.43 d60 / -0.58 d90 (P = 99%, AEs 24.0% vs 35.5%); Metformin stopped futile |
| 40 | **Solriamfetol ME/CFS** (`NCT04622293`, 38) | Solriamfetol 8w vs Placebo (IOM) | Wk-6 FSI null (p = 0.270), Wk-8 unadj p = 0.039 (2-timepoint BH-FDR q = 0.078); BRIEF-A Wk-8 p = 0.012 |
| 41 | **TNX-102 SL PREVAIL** (`NCT05472090`, 63) | Sublingual cyclobenzaprine (LC pain) | Null (Wk-14 Pain NRS -2.2 vs -2.0, t = -0.41, p = 0.683; sec PROMIS Fatigue unadj p = 0.046) |
| 42 | **Hope Biosciences HB-adMSCs** (`NCT05126563`, 79) | Autologous adipose MSCs IV (LC neuro) | Null (0/6 primary neuro VAS sig, p = 0.40–0.99; CT.gov SF-36 PF PBO +17.21 vs MSC +13.79, p = 0.480) |
| 43 | **STOP-PASC** (`NCT05576662`, 155) | Paxlovid 15d vs Ritonavir+PBO | Null (Wk-10 pooled 6-symptom permutation p = 0.903; relief 32.4% vs 41.5% PBO, p = 0.09) |
| 44 | **RESTORE ME Oxaloacetate** (`NCT05273372`, 82) | Oxaloacetate 2,000 mg/d (IOM ME/CFS) | Null primary (between-group CFQ p = 0.057; 2-sided ITT p = 0.269; Abstract p = 0.0039 is within-arm McNemar) |
| 45 | **TENS Neuromodulation PASC** (`NCT05200858`, 30) | Active vs 10% low-dose TENS sham | Null on change (diff +0.256, p = 0.696 Table 3 / p = 0.723 CT.gov; Abstract -2.616, p = 0.008 is 90.3% baseline imbalance) |
| 46 | **NESA Neuromodulation** (`NCT05681455`, 16) | Triple-blind superficial neuromod | Null fatigue/sleep/SF-36 interactions; Abstract-vs-Table-2 SDNN & PPT contradictions; impossible F = 0.302, p = 0.021 |

### Segregated Psychiatric-Only Outlier (`P-1`), Extended Pilots (`E-1..E-3`), Acute Prevention (`A-1..A-2`), and Fibromyalgia Companion (`FM-A`, `FM-B`)

| Tag | Trial (ID, N) | Scope / intervention | Live primary result & audit note |
|---|---|---|---|
| P-1 | **Psychobiotic** (`DRKS00026955`, 62) | Post-COVID anxiety/depression (5–6 mo) | Psychiatric scales only (zero fatigue/PEM/PF endpoints; 56 PP analyzed); unusually large single-center `SCL-90 GSI g = 1.14`, `GAD-7 g = 2.14`, Table 5 CI errors (mean 34.7 outside 26.4–31.1; reversed 7.8–5.3) |
| E-1 | Nintedanib ILD (`NCT04619680`, 103) | Post-COVID ILD (180d) | Null (stopped 103/170; FVC -20.2 mL [-138.5, +98.2]; fibrosis -0.43) |
| E-2 | Microtesla MMT (`NCT06739668`, 30) | Feasibility-primary home RF | Feasibility and device safety primary met; unadjusted exploratory cog p = 0.026–0.049 |
| E-3 | BC007 reCOVer (`EudraCT 2022-001781-35`, 30) | Safety-primary Phase IIa + crossover | Safety primary (TEAEs 9 vs 5, p = 0.130); abstract mislabels Table 3 t-values (2.10, 3.64, -2.66) as "effect size"; 6MWT/PEM null; 30% placebo Ab clearance; Phase II `BLOC` failed |
| A-1 | PANORAMIC Norway (`NCT05852873`, 144) | Acute `<= 5d` Paxlovid prevention | Early stop (7.2% of 2,000); 3-mo RR 0.60 [0.37–0.98], p = 0.039; 86% vs 18% dysgeusia on plain placebo |
| A-2 | SCORPIO-HR (`NCT05305547`, 1,888) | Acute `<= 5d` Ensitrelvir prevention | Null Phase 3 prevention (W12 RR 1.02 [0.87–1.20]; W24 RR 1.01 [0.85–1.19]) |
| FM-A | **Rozanolixizumab** (`NCT05643794`, 63) | Severe Fibromyalgia (anti-FcRn) | Null at 2-sided 5% (Wk-12 BPI-SF LSMD -0.54 [-1.24, +0.16], p = 0.129; 1-sided p = 0.065) — 5th blinded human IgG-removal null |
| FM-B | **TNX-102 SL 5.6 mg** (`NCT05273749`, 457) | Fibromyalgia Phase 3 (`RESILIENT`) | Positive (FDA Aug 2025): Wk-14 NRS pain -1.8 vs -1.2 (LSMD -0.7, ES = 0.38, p < 0.001, 6/6 sec p <= 0.001); frequent active oral numbness (23.4%) unblinding caveat |

---

## 2. Detailed Notes on the 6 Newly Added Core Trials (`#41–#46`) and Psychiatric Outlier (`P-1`)

1. **#41 `TNX-102 SL PREVAIL` (`NCT05472090`, N = 63, quadruple-blind):**
   Multi-site Long COVID pain (`>= 3` months). Primary Week-14 Daily Diary Pain
   NRS LS mean change -2.2 ± 0.34 SE (n = 32) vs -2.0 ± 0.35 SE (n = 31),
   difference -0.20, t(61) = -0.41, p = 0.683 (null). Secondary PROMIS Fatigue
   changed -8.0 ± 1.65 vs -3.2 ± 1.68 (unadjusted p = 0.046). Directly
   contrasts with positive Phase 3 Fibromyalgia `RESILIENT` (`NCT05273749`,
   N = 457, ES = 0.38, p < 0.001).
2. **#42 `Hope Biosciences HB-adMSCs` (`NCT05126563`, N = 79, triple-blind
   amber-bag IV infusions):** Chronic post-COVID neurological symptoms (`>= 12`
   weeks). Zero of 6 primary VAS neurological symptoms reached significance on
   either ANCOVA or repeated-measures analyses (12 primary analyses, p = 0.40–
   0.99; Extreme Fatigue ANCOVA +0.054 [-1.42, +1.53], p = 0.942; Brain Fog
   p = 0.802). Notably posts exact Week-26 SF-36 Physical Functioning on
   ClinicalTrials.gov v2 (OM 50): blinded IV placebo improved +17.210 ± 3.461 SE
   (n = 40, exact `SD_change = 21.89`) versus +13.785 ± 3.244 SE (n = 39) on
   stem cells (p = 0.480).
3. **#43 `STOP-PASC` (Geng et al., *JAMA Intern Med* 2024, `NCT05576662`,
   `PMC11161857`, 155 randomized [102 vs 53; 168 enrolled on CT.gov],
   double-blind ritonavir-matched placebo):** 15-day nirmatrelvir-ritonavir for
   Long COVID (`> 3` months). Primary Week-10 pooled 6-symptom severity
   permutation test p = 0.903 (coefficient 0.026; summative score difference
   -0.24 [-1.46, +0.97]). Week-10 symptom relief occurred in 33 of 102 (32.4%)
   active versus 22 of 53 (41.5%) placebo (p = 0.09).
4. **#44 `RESTORE ME Oxaloacetate` (Cash et al., *Front Neurol* 2024,
   `NCT05273372`, `PMC11632837`, N = 82 randomized [42 vs 40], quadruple-blind
   CT.gov / double-blind paper with mid-trial unblinding pause):** IOM-2015
   ME/CFS. Verbatim text states end-of-study between-group Chalder Fatigue
   t-test *"trended toward significance over the control at the study end
   (p = 0.057)"* (null at alpha = 0.05; two-sided intention-to-treat p = 0.269
   in [`oxaloacetate-2024-restore-me/`](../oxaloacetate-2024-restore-me/)). The
   Abstract's p = 0.0039 mislabels a within-group McNemar shift test. Post-hoc
   `> 25%` responders were 17 of 42 (40.5%) vs 8 of 40 (20.0%, exact Fisher
   p = 0.0564), with differential withdrawals (5 of 42 vs 12 of 40, Fisher
   p = 0.0576). Table 6 RAND-36 PF stayed flat in controls (19.4 to 19.4,
   change 0.0, n = 28 completers; SDs omitted).
5. **#45 `TENS Neuromodulation in PASC` (`NCT05200858`, `PMC11549448`, *Sci Rep*
   2024, N = 30 enrolled / 23 analyzed on primary pain interference [11 active,
   12 sham], double-blind patient and provider with unblinded investigators and
   10% low-dose TENS sham):** Actual between-group difference in change from
   baseline on BPI-I (0.454 ± 0.503 vs 0.198 ± 0.407 SE) is +0.256, null
   (p = 0.696 from Table 3; p = 0.723 from CT.gov where both SEs are printed as
   0.503). The Abstract's reported mean difference -2.616 (p = 0.008) is a
   cross-sectional Week-4 score gap driven 90.3% by baseline BPI-I imbalance
   (3.17 vs 5.54, p = 0.021). Table 2 mislabels SEs as SDs (verified via
   baseline t-test), and fibromyalgia-matched BPI-I (p = 0.08), BPI-S
   (p = 0.107), GFI (p = 0.867), and all 9 gait outcomes (p = 0.24–0.90) were
   null.
6. **#46 `NESA Superficial Neuromodulation` (`NCT05681455`, `PMC12110344`, *J
   Clin Med* 2025, N = 16 analyzed [9 active, 7 sham], triple-blind sham
   device, Long COVID women `> 1` year):** All clinical outcomes (MFIS, PSQI,
   and all 8 SF-36 domains) showed null time-by-group interactions. Verbatim
   Abstract-versus-Table-2 contradictions affect both SDNN (Abstract 30.42 to
   39.11 ms vs 31.88 to 28.73 ms, p < 0.05; Table 2: 49.06 to 69.68 vs 84.65 to
   42.26, time-by-group F = 0.579, p = 0.567) and C5–C6 pressure pain threshold
   (Abstract 2.1 to 3.5 kg/cm², p = 0.032; Table 2: 1.43 to 1.87 vs 1.52 to
   1.92, time-by-group p = 0.916, where p = 0.032 was within-group time).
   Table 2 also prints mathematically impossible inter-group F/p pairs: SDNN
   F = 0.302, p = 0.021 (true F(1,14) p = 0.5913) and tibial PPT F = 0.344,
   p = 0.064 (true p = 0.5669).
7. **`P-1` `Psychobiotic` (`DRKS00026955`, `PMC13515863`, N = 62 randomized /
   56 per-protocol analyzed [28 vs 28], double-blind, 5–6 months post-COVID):**
   Segregated outside the core somatic PAIS count because it measured
   psychiatric anxiety and depression scales only (zero fatigue, PEM, or
   physical-function endpoints), used per-protocol analysis, reported unusually
   large single-center effect sizes (`SCL-90 GSI Hedges' g = 1.14`, `GAD-7
   g = 2.14`, p < 0.0002), and contains Table 5 confidence-interval errors
   (acetic-acid follow-up mean 34.7 lies outside printed 95% CI 26.4–31.1;
   propionic-acid baseline 95% CI is reversed as 7.8–5.3).

---

## 3. Empirical Blinded-Placebo Meta-Analysis, Net Hedges' g, Pilot Calibration & 2027 Phase 2 Sizing

### 3.1 Blinded-Placebo SF-36 / RAND-36 Physical Functioning (PF) Arms and Sensitivity Grid

Twelve blinded placebo arms were extracted from live public sources (4 core
ME/CFS + 6 core Long COVID + `RESTORE ME` RAND-36 PF + `Hope Biosciences`
CT.gov SF-36 PF). Key primary-source verification points:
- `RituxME` (`PMC11265720` Table 2): Combining 6-year participants (n = 54,
  32.3 ± 16.9 to 45.5 ± 26.1) and non-participants (n = 19, 34.0 ± 24.7 to
  45.5 ± 26.3) yields exact n = 73, baseline 32.74 ± 19.06, 18-month
  45.50 ± 25.97, change +12.76 (using the n = 54 subset shifts the core-10
  mean only from +5.75 to +5.74).
- `Melatonin + Zinc` (`PMC8300692` Table 2): Footnote explicitly labels
  mean ± SEM (3.84 at baseline and 16 weeks, n = 26 -> SD = 19.58).
- `REGAIN` (`PMC12313680` Table 3): Reports mean ± SE (45 ± 3.9 at Visit 1
  n = 34 -> SD = 22.74; 53 ± 4.2 at Visit 3 n = 29 -> SD = 22.62; change +8.0).
- `HOT-LoCO` (`PMC11997836`): Primary FAS Week-13 placebo change is
  +8.59 ± 16.02 (n = 39); PPAS Table 3 sensitivity (+7.90 ± 16.92)
  shifts the core-10 mean by -0.11 points.
- `Sur-Long-Covid` (`Zenodo 21570751` IPD): Exact Dutch SF-36 PF scoring
  (0/50/100) gives Day-90 placebo n = 7, baseline 40.71 ± 22.44, Day 90
  67.14 ± 12.20, exact change +26.43 ± 24.78 (SE = 9.37).
- `RESTORE ME` (`PMC11632837` Table 6): Control RAND-36 PF 19.4 to 19.4
  (change 0.00, n = 28 completers; SDs omitted, imputed via empirical ME/CFS
  median `SD_change = 18.02`, with 15–22 and n = 40 ITT sensitivities).
- `Hope Biosciences` (`NCT05126563` CT.gov v2 OM 50): Exact Week-26 placebo
  change +17.210 ± 3.461 SE (n = 40, exact `SD_change = 21.89`).

| Trial (Condition, source) | Follow-up (wk) | Placebo n | Mean change (pts) | `SD_change` (pts) | `SD` derivation | SE |
|---|---:|---:|---:|---:|---|---:|
| RituxME (ME/CFS, `PMC11265720`) | 78 | 73 | +12.76 | 21.06 | Imputed (`r = 0.60`) | 2.47 |
| CoQ10 + NADH (ME/CFS, `PMC8399248`) | 8 | 72 | +1.88 | 17.28 | Imputed (`r = 0.60`) | 2.04 |
| Yeast Beta-Glucan (ME/CFS, `PMC10647745`) | 36 | 22 | -1.14 | 18.53 | Imputed (`r = 0.60`) | 3.95 |
| Melatonin + Zinc (ME/CFS, `PMC8300692`) | 16 | 26 | -2.21 | 17.51 | Imputed (`r = 0.60`, SEM->SD) | 3.43 |
| LAU-7b ESSOR (Long COVID, `NCT05999435`) | 12 | 90 | +4.60 | 25.69 | Exact (CT.gov) | 2.71 |
| HOT-LoCO (Long COVID, `PMC11997836`) | 13 | 39 | +8.59 | 16.02 | Exact (FAS prose) | 2.57 |
| Zilberman-Itskovich HBOT (Long COVID, `PMC9276805`) | 10 | 36 | +7.90 | 17.50 | Exact | 2.92 |
| REGAIN Oxaloacetate (Long COVID, `PMC12313680`) | 6 | 29 | +8.00 | 20.29 | Imputed (`r = 0.60`, SE->SD) | 3.77 |
| Sur-Long-Covid TPE (Long COVID, `Zenodo 21570751`) | 13 | 7 | +26.43 | 24.78 | Exact (IPD) | 9.37 |
| NESA Neuromod (Long COVID, `PMC12110344`) | 8 | 7 | +0.89 | 20.41 | Imputed (`r = 0.60`) | 7.71 |
| RESTORE ME (ME/CFS, `PMC11632837`) [sensitivity] | 12 | 28 | 0.00 | 18.02 | Imputed ME/CFS median | 3.41 |
| Hope Biosciences (Long COVID, `NCT05126563`) [sensitivity] | 26 | 40 | +17.21 | 21.89 | Exact (CT.gov SE) | 3.46 |

| Model / Sensitivity Specification | k | REML Mean | HK 95% CI | `t_{k-2}` 95% PI | REML `τ` | `I²` (%) | DL Mean | DL 95% PI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **Core 10 (`r = 0.60`, Ritux n = 73)** | **10** | **+5.75** | **+1.25 to +10.26** | **-5.24 to +16.74** | **4.41** | **66.3** | **+5.76** | **-5.52 to +17.03** |
| Core 10 (`RituxME n = 54` subset) | 10 | +5.74 | +1.19 to +10.28 | -5.26 to +16.74 | 4.41 | 65.4 | +5.74 | -5.37 to +16.85 |
| Core 10 (`HOT-LoCO` PPAS +7.90) | 10 | +5.64 | +1.16 to +10.12 | -5.20 to +16.48 | 4.34 | 65.0 | +5.65 | -5.58 to +16.88 |
| **Core 10 + RESTORE ME (n = 28, SD = 18.02)** | **11** | **+5.20** | **+1.03 to +9.37** | **-5.42 to +15.82** | **4.37** | **65.7** | **+5.21** | **-5.71 to +16.12** |
| Core 10 + RESTORE ME (n = 40 ITT) | 11 | +5.14 | +0.97 to +9.31 | -5.57 to +15.85 | 4.42 | 66.9 | +5.15 | -5.83 to +16.12 |
| **Core 10 + Hope Biosciences (`NCT05126563`)** | **11** | **+6.91** | **+2.11 to +11.71** | **-6.36 to +20.17** | **5.51** | **75.2** | **+6.89** | **-5.86 to +19.64** |
| **All 12 (Core 10 + RESTORE ME + Hope)** | **12** | **+6.30** | **+1.79 to +10.80** | **-6.66 to +19.25** | **5.49** | **74.9** | **+6.28** | **-6.19 to +18.76** |
| Core 9 ex Sur-Long-Covid (n = 7) | 9 | +5.14 | +1.12 to +9.15 | -5.33 to +15.60 | 4.07 | 65.0 | +5.14 | -5.28 to +15.56 |
| Core 8 ex Sur-Long-Covid & NESA | 8 | +5.30 | +1.01 to +9.60 | -5.83 to +16.44 | 4.18 | 68.6 | +5.30 | -5.85 to +16.46 |
| All 12 ex Sur-Long-Covid | 11 | +5.67 | +1.53 to +9.81 | -6.71 to +18.05 | 5.15 | 74.0 | +5.68 | -6.29 to +17.65 |
| ME/CFS-only core (`k = 4`) | 4 | +3.14 | -7.99 to +14.27 | -27.94 to +34.21 | 6.32 | 83.5 | +3.13 | -28.39 to +34.65 |
| ME/CFS-only + RESTORE ME (`k = 5`) | 5 | +2.60 | -5.28 to +10.48 | -17.24 to +22.44 | 5.55 | 78.7 | +2.58 | -18.00 to +23.16 |
| Long COVID-only core (`k = 6`) | 6 | +7.41 | +3.39 to +11.44 | +3.51 to +11.32 | 0.00 | 0.0 | +7.50 | +0.84 to +14.17 |
| Long COVID-only + Hope (`k = 7`) | 7 | +9.26 | +3.71 to +14.80 | -1.27 to +19.78 | 3.57 | 50.1 | +9.30 | -1.99 to +20.59 |
| Core 10 (`r = 0.50`) | 10 | +5.87 | +1.42 to +10.32 | -4.50 to +16.24 | 4.13 | 60.4 | +5.88 | -4.82 to +16.57 |
| Core 10 (`r = 0.70`) | 10 | +5.62 | +1.07 to +10.17 | -5.96 to +17.19 | 4.67 | 72.4 | +5.63 | -6.30 to +17.56 |

Long COVID versus ME/CFS subgroup contrast is +4.28 points (p = 0.257) for
k = 6 vs 4, and +4.82 points (p = 0.128) with RESTORE ME included (k = 6 vs 5).

### 3.2 Blinded-Placebo Clinical Responder Rate Meta-Analysis

Thirteen core blinded placebo responder arms from 11 unique PAIS trials
(N = 837 placebo participants total: `RituxME` 35.1%, `RESTORE ME` 8/40,
`HOT-LoCO` 50.0%, `RECOVER-VITAL` Cognitive 53/97 / Autonomic 73/104 / Exercise
36/110, `STOP-PASC` 22/53, `Korea Metformin/UDCA` 90/132, `PLEX` 10/25, `VSL#3`
10/28, `REGAIN` 12/29, `LAU-7b` marked PGI-C 15/90, `Efgartigimod` 8/15) were
pooled via logit-scale REML with Hartung–Knapp intervals. No small counts or
range ends are printed.

| Responder Meta-Analysis Set (Logit REML + HK) | k | Total Placebo N | Pooled Rate | HK 95% CI | `t_{k-2}` 95% PI | `I²` (%) |
|---|---:|---:|---:|---:|---:|---:|
| **Core 11 unique trials (1 per trial; VITAL pooled 162/311)** | **11** | **837** | **40.7%** | **30.0% to 52.5%** | **13.3% to 75.5%** | **85.3** |
| **Core 13 arms (3 mutually exclusive VITAL clusters)** | **13** | **837** | **42.7%** | **32.1% to 53.9%** | **13.4% to 78.2%** | **86.3** |
| Core 11 trials (VITAL Exercise/PEM 36/110 only) | 11 | 636 | 38.7% | 28.3% to 50.2% | 12.7% to 73.3% | 81.6 |
| Core 10 trials ex high-recovery Korea Met/UDCA (68.2%) | 10 | 705 | 37.6% | 28.2% to 48.1% | 14.9% to 67.6% | 76.5 |
| Long COVID-only (9 unique trials) | 9 | 723 | 44.0% | 31.4% to 57.3% | 14.1% to 78.9% | 85.2 |
| ME/CFS-only (`k = 2`: RituxME 35.1%, RESTORE ME 20.0%) | 2 | 114 | 29.8% raw | — | — | — |

### 3.3 Active-Minus-Placebo Net Hedges' g Across 36 Unique Core Blinded PAIS Trials

Across 36 unique core blinded chronic PAIS trials (17 ClinicalTrials.gov v2
posted continuous primaries, 17 published continuous trials, and 2 Chinn-converted
large binary primaries: `RECOVER-VITAL` and `RituxME`; positive values favor
active treatment), the distribution is tightly centered near zero (median
+0.037, interquartile range -0.098 to +0.171):

| Pooled Net Hedges' g Set (Positive = Favors Active) | k | REML g | HK 95% CI | `t_{k-2}` 95% PI | `τ` | `I²_REML` (%) | `I²_Q` (%) | `Q` (`p_Q`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **36 unique core PAIS trials** | **36** | **+0.046** | **-0.018 to +0.110** | **-0.054 to +0.147** | **0.038** | **4.1** | **0.0** | **31.33 (0.646)** |
| 34 core PAIS ex 2 steroid trials (`PreVitaCOV`, `Myoflame-19`) | 34 | +0.015 | -0.051 to +0.081 | -0.051 to +0.081 | 0.000 | 0.0 | 0.0 | 23.94 (0.876) |
| 17 CT.gov v2 posted continuous primaries | 17 | +0.038 | -0.075 to +0.151 | -0.076 to +0.152 | 0.000 | 0.0 | 0.0 | 14.26 (0.580) |
| 34 continuous-only core PAIS trials (ex binary VITAL & RituxME) | 34 | +0.070 | +0.004 to +0.137 | +0.004 to +0.137 | 0.000 | 0.0 | 0.0 | 26.90 (0.764) |
| 37 trials including psychiatric-only `Psychobiotic` (`g = +1.139`) | 37 | +0.060 | -0.012 to +0.132 | -0.094 to +0.213 | 0.068 | 11.8 | 21.0 | 45.56 (0.132) |

### 3.4 Complete 2027 Phase 2 ME/CFS SF-36 PF Sample-Size Grid

Two-sided alpha = 0.05, 1:1 allocation, exact noncentral t-test, 15% attrition.
Empirical median placebo `SD_change` is 19.41 points across the 10-trial core
(IQR 17.50–20.90), 21.14 across the 4 core trials reporting exact `SD_change`,
21.89 across all 5 exact-`SD_change` trials including `Hope Biosciences`, and
18.02 across the 4 core ME/CFS trials (`r = 0.60`).

| Target PF gain | Design | Power | Core-10 SD = 19.41 (Eval/arm -> Total N) | Direct-4 SD = 21.14 (Eval/arm -> Total N) | Direct-5 SD = 21.89 (Eval/arm -> Total N) | ME/CFS-4 SD = 18.02 (Eval/arm -> Total N) |
|---:|---|---:|---:|---:|---:|---:|
| +10.0 pts | Unadjusted (`R² = 0`) | 80% | 61 -> 144 | 72 -> 170 | 77 -> 182 | 52 -> 124 |
| +10.0 pts | Unadjusted (`R² = 0`) | 90% | 81 -> 192 | 95 -> 224 | 102 -> 240 | 70 -> 166 |
| **+10.0 pts** | **ANCOVA (`R² = 0.25`)** | **80%** | **46 -> 110** | **54 -> 128** | **58 -> 138** | **40 -> 96** |
| **+10.0 pts** | **ANCOVA (`R² = 0.25`)** | **90%** | **61 -> 144** | **72 -> 170** | **77 -> 182** | **53 -> 126** |
| +10.0 pts | ANCOVA (`R² = 0.36`) | 80% | 39 -> 92 | 46 -> 110 | 50 -> 118 | 34 -> 80 |
| +7.5 pts | Unadjusted (`R² = 0`) | 80% | 107 -> 252 | 126 -> 298 | 135 -> 318 | 92 -> 218 |
| +7.5 pts | Unadjusted (`R² = 0`) | 90% | 142 -> 336 | 168 -> 396 | 180 -> 424 | 123 -> 290 |
| **+7.5 pts** | **ANCOVA (`R² = 0.25`)** | **80%** | **80 -> 190** | **95 -> 224** | **102 -> 240** | **69 -> 164** |
| **+7.5 pts** | **ANCOVA (`R² = 0.25`)** | **90%** | **107 -> 252** | **127 -> 300** | **136 -> 320** | **92 -> 218** |
| +7.5 pts | ANCOVA (`R² = 0.36`) | 80% | 69 -> 164 | 81 -> 192 | 87 -> 206 | 59 -> 140 |

---

## 4. Ten Completed-Yet-Unpublished Blinded Pipeline Trials (11 CT.gov Records, N = 1,839) & Daratumumab Census

Live ClinicalTrials.gov v2 verification confirms 0 blinded Daratumumab trials
listed on ClinicalTrials.gov for ME/CFS or Long COVID — though a randomized,
double-blind, placebo-controlled Phase II ME/CFS Daratumumab trial (**ResetME**,
protocol `KTS-11-2024`, sponsor Haukeland University Hospital, target N = 66) is
registered in the European CTIS registry under **`EU CT 2024-520094-13-00`**
with no blinded efficacy results posted yet — and 10 major completed blinded
trials (11 ClinicalTrials.gov records, actual N = 1,839) have `hasResults = False`
and no peer-reviewed primary RCT results indexed on Europe PMC:

| Trial | NCT | Condition | Masking | Actual N | Study Completion | Live Status |
|---|---|---|---|---:|---|---|
| Comeback FMT | `NCT03691987` | ME/CFS | Quadruple | 80 | 2023-12-31 | `hasResults=False`; protocol only (`PMC11168185`) |
| RSLV-132 | `NCT04944121` | Long COVID | Quadruple | 112 | 2023-11-30 | `hasResults=False`; unpublished |
| BC007 BLOC | `NCT05911009` | Long COVID | Double | 119 | 2024-09-04 | `hasResults=False`; failed primary per `PMC12304723` |
| Valacyclovir + Celecoxib (IMC-2) | `NCT06316843` | Long COVID | Quadruple | 59 | 2024-10-31 | `hasResults=False`; only off-label case series (`PMC12812670`) |
| Erlangen Sham IA | `NCT05954325` | Post-COVID Fatigue | Double | 63 | 2025-07-31 | `hasResults=False`; 0 EPMC hits |
| Charité IA-PACS-CFS | `NCT05710770` | ME/CFS & Post-COVID | Quadruple | 66 | 2025-10-08 | `hasResults=False`; protocol only (`PMC10919018`) |
| RECOVER-AUTONOMIC IVIG | `NCT06305793` | Long COVID POTS | Triple | 200 | 2026-06-22 | `hasResults=False`; design paper only (`PMID 41720282`) |
| RECOVER-SLEEP App A (Hypersomnia) | `NCT06404099` | Long COVID | Triple | 361 | 2026-04-20 | `hasResults=False`; unpublished |
| RECOVER-SLEEP App B (CPSD) | `NCT06404112` | Long COVID | Triple | 469 | 2026-04-01 | `hasResults=False`; unpublished |
| Larazotide (AT1001) | `NCT05747534` | Long COVID | Quadruple | 107 | 2026-06-18 | `hasResults=False`; unpublished |
| Bezisterim (NE3107 ADDRESS-LC) | `NCT06847191` | Long COVID Neuro | Triple | 203 | 2026-09-02 | `hasResults=False`; protocol only (`PMC13404498`) |

---

## 5. Verification Notes for the Prior 40 Core Trials, Extended Pilots, and Fibromyalgia Companion

### 5.1 NIH `RECOVER-AUTONOMIC` (`NCT06305806`) and `RECOVER-VITAL` (`PMC13673146`)

| Endpoint (`NCT06305806`, N = 181) | Iva + CoordCare | Pla + CoordCare | Iva + UsualCare | Pla + UsualCare | Ivabradine Main (p) | Interaction (p) |
|---|---:|---:|---:|---:|---:|---:|
| OHQ Composite (Primary) | -1.60 | -0.50 | -1.20 | -1.80 | -0.250 (0.3852) | 0.0032 |
| COMPASS-31 | -11.69 | -4.72 | -6.41 | -11.69 | -0.845 (0.7040) | 0.0059 |
| Malmö POTS Score | -18.18 | -5.92 | -10.75 | -17.00 | -3.005 (0.3220) | 0.0023 |
| PROMIS-29 + 2 | +0.09 | +0.03 | +0.03 | +0.08 | +0.005 (0.8095) | 0.0080 |
| Standing Heart Rate (bpm) | -11.46 | -11.30 | -15.76 | -10.74 | -2.590 (0.1119) | 0.1358 |
| 6-Minute Walk Test (m) | +1.16 | +15.24 | +22.73 | -1.59 | +5.120 (0.6734) | 0.1140 |

- **`RECOVER-VITAL` (`NCT05965726`, `PMC13673146`, Baden et al., *Lancet Infect
  Dis* Aug 31, 2026; 964 randomized / 959 mITT):** No significant benefit on
  all three primary endpoints (Cognitive 25d +3.2% [-10.4, +16.8], p = 0.65;
  15d -2.2%, p = 0.74; Autonomic 25d -6.4%, p = 0.30; 15d -0.1%, p = 0.99;
  Exercise 25d -7.8%, p = 0.19; 15d +0.9%, p = 0.88). In Table 2, the 25-day
  Paxlovid exercise-performance secondary outcome was nominally lower than
  ritonavir-matched placebo (16 of 98 [16%] vs 34 of 103 [33%], adjusted
  difference -13.8% [-24.9 to -2.8], p = 0.01); an erratum is indexed
  (`PMID 42962684`, not yet read). Treatment-related adverse events occurred in
  136 (42%) on 25-day Paxlovid and 132 (41%) on 15-day Paxlovid vs 90 (28.1%)
  on placebo (+14.0%, 95% CI 6.6% to 21.2%).
- **`Fluvoxamine US` (`NCT05874037`, 191 consented, 149 randomized, 137
  analyzed):** Primary symptom change -47.3 ± 8.1 vs -31.1 ± 7.0 SE; Welch
  difference -16.20 (95% CI -37.38 to +4.98, p = 0.1326). All four randomized
  intention-to-treat missing-data bounds are null (BOCF p = 0.223, Copy-Reference
  p = 0.161, Jump-to-Reference p = 0.287, Best-Case p = 0.084). Baseline
  depression was +9.90 points higher in Fluvoxamine (Welch p = 0.0273), dropout
  was higher in the active arm, and non-serious adverse events more than doubled
  (25 of 66 [37.9%] vs 13 of 71 [18.3%], OR = 2.72, Fisher p = 0.0131).

### 5.2 Published/Preprint Benchmarks (`#19–#40`), Extended Pilots (`E-1..E-3`), Prevention (`A-1..A-2`), and Fibromyalgia Companion (`FM-A`, `FM-B`)

- **#19 `Naik / Nacul LDN` (`NCT05430152`, *medRxiv* Oct 26, 2026, N = 160):**
  TOST from reported 95% CIs rules out chosen literature MCID margins across
  all 5 primary/secondary outcomes plus PEM (`FSS` AMD -0.76 [-4.18, +2.67] vs
  ±4.70, p = 0.012; `Pain VAS` +0.03 vs ±1.20, p = 0.00001; `PQSymp-12` -0.70
  vs ±3.00, p = 0.008; `Daily steps` +5.0 vs ±1,000, p = 0.004; `EQ-5D-5L`
  +0.02 vs ±0.074, p = 0.009; `PEM` +0.10 vs ±0.40, p = 0.015). Nominal sex
  interaction (p = 0.006) fails BH-FDR across 24 Table S3 tests (q = 0.144).
  Fewer LDN participants reached 4.5 mg (76.7% vs 90.8%, p = 0.025), with more
  total adverse events (405 vs 300, IRR = 1.317, p = 0.0003).
- **#20 `HOT-LoCO` (`NCT04842448`, `PMC11997836`, N = 80):** Sham HBOT; null
  on `RAND-36` PF (+0.63 [-7.04, +8.29], p = 0.87) and RP (+2.35 [-5.95,
  +10.66], p = 0.57). Exploratory 52-week p = 0.033; authors judge trial
  likely underpowered.
- **#21 `España-Cueto PLEX` (`NCT05445674`, `PMC11850642`, N = 50):** Sham
  plasma exchange; safety primary, all efficacy endpoints null (day-90
  functional grade 1–2 in 6/25 vs 10/25), higher study-related adverse events
  (Fisher p = 0.0106; total events 147 vs 73).
- **#22 `Stortz IAMPOCO` (`NCT05841498`, `PMC13272180`, N = 40, single-blind
  participant-masked crossover):** 56.4% vs 8.2% GPCR-autoantibody clearance
  across 9 targets (8 of 9 p < 0.001), yet 0 of 6 clinical endpoints improved.
- **#23 `Sur-Long-Covid TPE` (`ISRCTN13629437`, `Zenodo 21570751`, N = 18):**
  Sham crossflow TPE pilot; 0 of 24 PRO DiD favored TPE (Day-90 Chalder DiD
  -1.21, p = 0.745; disclosed sex imbalance p = 0.0128; Day-28 Hb DiD -0.57
  mmol/L, p = 0.044).
- **#24 `PreVitaCOV` (`NCT05638633`, `PMC13720163`, 323 randomized, 315
  treated, 310 analyzed):** Quadruple-blind 2x2 factorial prednisolone + B
  vitamins. Vitamin B null (`PROMIS` -0.1 [-1.2, +1.0], p = 0.85, 0/8).
  Prednisolone improved Day-28 `PROMIS` Total (-1.4 [-2.5, -0.4], p = 0.008)
  and 8/8 Day-28 endpoints (incl. 1-min Sit-to-Stand +1.8, p = 0.005), with
  marginal patient Bang BI +0.059 / +0.156 (paper reports 0.22 / 0.25), but
  remained below the prespecified 3.0-point MCID and was non-significant off
  drug (Day 60 p = 0.35, Day 180 p = 0.38), with more total AEs (456 vs 364;
  drug-related 47.5% vs 37.9%, p = 0.092).
- **#25–#29 (`Myoflame-19`, `Temelimab`, `Ginseng Guben`, `Photobiomodulation`,
  `VSL#3`):** `Myoflame-19` (`PMC13424660`, N = 279/246 mITT) null on
  prespecified unpaired t-test (`ΔLVEF` +0.74 pp, p = 0.10; supportive ANCOVA
  p = 0.021; three named symptom scales and T1/T2 null); `Temelimab`
  (`PMID 42409185`, N = 203, abstract-only, corrigendum `PMID 43003744`)
  fatigue -3.2 vs -3.8 placebo; `Ginseng Guben` (`PMID 43034128`, N = 264,
  abstract-only) CFQ -16.0 vs -15.4 (p = 0.404); `Photobiomodulation`
  (`PMC12947646`, N = 43) Creyos +0.043 [-0.007, +0.092], p = 0.088 (discussion
  nevertheless calls primary met); `VSL#3 DELong#3` (`PMC13455643`, N = 53
  randomized, 5 excluded for low adherence -> 48 PP) reports CFS 24.24% vs
  6.06% (p = 0.03738, Figure 2 one-tailed) and responders 17/25 (68.0%) vs
  10/28 (35.7%, p = 0.019) without defining "responder".
- **#30–#40 (`PAX LC`, `India Colchicine`, `Korea Metformin/UDCA`, `Japan
  Donepezil`, `Swiss PYCNOVID`, `REGAIN Oxaloacetate`, `4-Arm HBOT/NBO`, `CES`,
  `tDCS + CT`, `REVIVE Brazil`, `Solriamfetol ME/CFS`):** Eight clean nulls
  (`#30–#37`), one multiplicity-null (`#38 tDCS+CT`, 3/6 unadjusted
  p = 0.034–0.046 -> 0/6 BH-FDR q >= 0.092), one retracted-and-republished
  adaptive trial (`#39 REVIVE`, `PMID 42832803` / `42832813`, Fluvoxamine FSS
  -0.43 d60 / -0.58 d90, lower AEs 24.0% vs 35.5% opposite US `#4`; Metformin
  stopped futile), and ME/CFS `#40 Solriamfetol` (`NCT04622293`, `PMID
  40958377`, N = 38 randomized: FSI Wk-6 p = 0.270, Wk-8 p = 0.039 -> 2-TP
  BH-FDR q = 0.078; BRIEF-A Wk-8 p = 0.012).
- **Extended (`E-1..E-3`), Prevention (`A-1..A-2`), Fibromyalgia Companion
  (`FM-A`, `FM-B`):** `Nintedanib` (`NCT04619680`, N = 103, FVC -20.2 mL null);
  `Microtesla MMT` (`PMC13644367`, N = 30, feasibility/safety primary met;
  unadjusted exploratory cog p = 0.026–0.049); `BC007 reCOVer` (`PMC12304723`,
  N = 30, safety primary TEAEs 9 vs 5 p = 0.130; abstract mislabels Table 3
  t-values 2.10, 3.64, -2.66 as effect size, Vitality diff/SE 4.03 vs printed
  t = 2.97, 6MWT/PEM null, 30% placebo Ab clearance, Phase II `BLOC` failed);
  `PANORAMIC Norway` (`PMID 42462744`, N = 144/2,000, RR 0.60 p = 0.039 amid
  86% vs 18% dysgeusia on plain placebo); `SCORPIO-HR` (`PMID 43158688`,
  N = 1,888, null W12 RR 1.02 / W24 RR 1.01); `FM-A Rozanolixizumab`
  (`NCT05643794`, N = 63, LSMD -0.54, 2-sided p = 0.129 null, 5th blinded human
  IgG-removal null); `FM-B TNX-102 SL RESILIENT` (`PMC12773742`, N = 457, FDA
  Aug 2025, ES = 0.38, p < 0.001, active oral hypoesthesia 23.4% unblinding
  caveat).

---

## 6. Separate Unblinded, Single-Blind, and Active-Dose Comparators (14 Trials)

1. **`NCT06404073` (`RECOVER-ENERGIZE` Pacing, N = 300, open-label):**
   Unblinded `mDSQ-PEM` Frequency/Severity improved; Primary #3 Duration null
   (OR = 0.66 [0.42, 1.03]; >=24 h crashes 53.2% vs 57.1%, p = 0.549) and
   Fitbit steps null across all 3 visits (p = 0.323–0.934).
2. **`NCT06268288` (Mayo Adolescent POTS `gammaCore` nVNS, N = 40,
   single-blind):** 3/3 primary null (`COMPASS-31` p = 0.8747, `Child FDI`
   p = 0.9020, `HUTT ΔHR` p = 0.7232).
3. **`NCT06133075` (Cedars-Sinai POTS Mirabegron 50 vs 25 mg, N = 20,
   open-label active-dose):** Primary BP flat (SBP p = 0.1388, DBP p = 0.5663);
   baseline imbalances explain Week-8 cross-sectional gaps.
4. **`NCT06136871` (`CO-OP` Cognitive Rehab, N = 65, assessor-blind):**
   Unblinded self-rated `COPM` rose (d = +0.98 / +1.16) while 0/7 blinded
   objective `D-KEFS`/`CANTAB` tests improved (`CANTAB PAL` worse, d = -0.75).
5. **`NCT06476496` (`PRIMe` Acupuncture vs Usual Care, N = 93, open-label):**
   Unblinded `PEG` lower (Wk 8 p = 0.016, Wk 20 p = 0.012) amid higher
   differential dropout (Fisher p = 0.0017), higher adverse events (Fisher
   p = 0.0012), and an exact CT.gov Outcome #3 Week-20 copy-paste duplicate
   (`Physical Function` == `Sleep Disturbance`).
6. **`PMC13872037` / `NCT06124625` (`RELOAD 2.0`, N = 90, assessor-blind):**
   Primary null (`SF-12 PCS` p = 0.839; 1-min STS p = 0.910; sole nominal `WAI`
   p = 0.031 fails BH-FDR q = 0.310).
7. **`PMC13393770` / `DRKS00040598` (`PsyLoCo`, N = 48, open-label waitlist):**
   3/3 null (`SSS-8` p = 0.091, `PHQ-9` p = 0.251, `GAD-7` p = 0.588).
8. **`NCT06214455` (Intermittent Fasting vs TRE, N = 77, single-blind):**
   Unblinded `LC-Score` p = 0.0021, 24.7% attrition, 0 objective endpoints.
9. **`STIMULATE-ICP` Drug (`ISRCTN10665760`, `PMID 42419335`, N = 778,
   open-label):** Sub-MCID 12-week FAS shifts for colchicine (-1.49, p = 0.041)
   and famotidine+loratadine (-1.48, p = 0.038) vanished by Week 24;
   rivaroxaban null (-1.06, p = 0.139).
10. **`STIMULATE-ICP` Care (`PMC13472957`, N = 1,152, open-label cluster):**
    Primary 12-week FAS null for MRI (+0.092, p = 0.691), digital app (-0.264,
    p = 0.245), and both (-0.085, p = 0.710).
11. **`PAuSing-pCF` taVNS (`ISRCTN18015802`, N = 114, single-blind sham):**
    Primary 8-week `F-VAS` null (p = 0.50 / 0.62).
12. **`Vanova` Cognitive Rehab (`NCT05731570`, `PMC13324862`, N = 78,
    assessor-blind):** Unblinded `BGSI` rose (+2.88, p < 0.001) while objective
    `RBANS` (+0.19, p = 0.93), `CFS` (-1.55, p = 0.38), and `DSQ-PEM` (p = 0.83)
    were null.
13. **`Neuromod-COV` (`NCT04944147`, *medRxiv* May 2026, N = 60, open-label
    CT/PMR + sham tDCS):** Primary CT vs PMR null (p = 0.278).
14. **`COVIVA taVNS` (`DRKS00031974`, `PMC13172187`, N = 45, single-blinded):**
    Adherence met (`> 80%`, 236 min/day); co-primary `MFI-20` vs sham null.

---

## 7. Explicitly Verified Exclusions (7 Records + 2 Spot-Checked) and Held Records (2)

### Newly Verified 2024–2026 Exclusions (3) and Held Record (1)

- **`IMST` Inspiratory Muscle Training (`NCT05231395`, `PMC13154699`, N = 40):**
  Excluded — no sham device (active POWERbreathe 50% MIP + weekly physiotherapy
  vs unsupervised home breathing, acknowledged as a limitation in Discussion),
  100% CT-confirmed lung infiltrates (pulmonary-rehab scope like `Nintedanib
  ILD`), switched CT.gov primary (`Oxygen Consumption [First Day]`), null
  objective steps (p = 0.988) and METs (p = 0.301), and impossible Table 4
  sleep SD (888.35 min).
- **`LLTS` Tragus Stimulation in POTS (`PMC11867165`, *Clin Cardiol* 2025,
  N = 57):** Excluded — zero occurrences of `"blind"` or `"mask"` in full XML,
  zero trial registry IDs, zero tables, zero clinical symptom outcomes
  (physiological HR/HRV/NPY only), chronologically impossible enrollment
  starting `"December 2019"` for `> 3`-month post-COVID POTS alongside 2023
  ethics approval (`2023-018`), and contradictory consent waiver text.
- **`Astragalus` (`PMID 38834234`, *BMJ Support Palliat Care* 2025, N = 64,
  paywalled abstract-only):** Excluded on integrity grounds matching `Viusid` —
  regression coefficient `B = 2.15` implies `exp(B) = 8.585`, contradicting the
  printed `OR = 12.36` by 44%, with zero trial registry IDs in PubMed metadata,
  unnamed fatigue scale, and unverified chronicity and differential attrition.
- **Held / Excluded — `STOP-FATIGUE Synbiotic` (`NCT06013072`, `PMID 39592468`,
  N = 26 abstract / 32 CT.gov, paywalled abstract-only):** ClinicalTrials.gov
  Inclusion Criterion #2 explicitly requires a positive COVID-19 test `"within
  last 3 months"` (subacute `<= 3` months, failing verified `>= 12`-week
  chronicity), and the abstract reports no between-group difference on the
  registered primary fatigue outcome (`MFI-20`; both arms improved from
  baseline) while emphasizing secondary PEM (p = 0.02) and brain MRS.
- **Spot-checked subacute/mixed exclusions:** `Prospekta` (`NCT05074888`,
  N = 676; CT.gov criteria strictly 4–12 weeks post-COVID) and `SIM01`
  (`NCT04950803`, Lau *Lancet Infect Dis* 2024; `>= 4` weeks mixed post-COVID
  rather than `>= 12` weeks; CT.gov purpose Prevention, `hasResults = False`).

### Prior Verified Exclusions (4) and Held Record (1)

- **`FLALOC` Epicatechin (`NCT06064838`, `PMC12941747`, N = 46):** Subacute
  onset (15.4 ± 9.4 days); Table 2 Headache arithmetic error (17/23 + 17/23 =
  34/46 printed as 36/46).
- **`Viusid` (`PMID 42708315`, no registry ID):** Abstract contradicts itself
  (RCT vs observational) and prints MD -1.23 (95% CI -2.41 to -0.005, implying
  two-sided p = 0.045, not printed p < 0.001).
- **`C1-INH / Ruconest` (`NCT04705831`, `PMC12631290`, N = 36 interim):**
  100% subacute (4 weeks to 3 months), descriptive Phase 1 interim with zero
  between-arm statistical tests and self-contradictory serious-adverse-event
  prose.
- **`Biačková 2026 / Klírová 2024` home tDCS (`ISRCTN10942585`, `PMID 42361028`,
  `PMC10810850`):** Secondary EEG report of a 2024 null primary RCT (`> 1`
  month post-COVID rather than `>= 12` weeks).
- **Held — `Anodal tDCS Magdeburg` (`DRKS00031294`, N = 40):** Open 2026 paper
  (`PMC12849268`) reports null secondary state-fatigue outcomes only; held
  pending paywalled primary letter (`PMID 40107657`).
