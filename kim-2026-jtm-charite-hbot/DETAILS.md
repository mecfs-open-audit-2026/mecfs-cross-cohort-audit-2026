# Kim, Cammà, Finke, Scheibenbogen et al. (2026, *J Transl Med*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from ClinicalTrials.gov REST API v2 (`NCT06118138`), `PMC13244963` XML (`DOI 10.1186/s12967-026-08324-6`), and `12967_2026_8324_MOESM1_ESM.docx`. No individual-level participant data are deposited. Zero Table 1 small counts (< 5), zero complement counts (< 5), zero per-reason dropout counts, zero named dropout health reasons, zero individual minimum or maximum endpoints, and zero pooled baseline/follow-up levels or baseline-SD columns for coarse-step subscales sitting at a scale end (`SF-36 Role physical`) are printed anywhere in this module.

## 1. Fair-Credit Verbatim Disclosures & Live `NCT06118138` Reconciliation

Verbatim disclosures credited from `PMC13244963` XML:
- Retrospective registration (Abstract & Methods): *"Registered 01 November 2023 – Retrospectively registered"*.
- Uncontrolled non-causal conclusions (Discussion & Conclusions): *"Because this study did not include a sham-treated or untreated control group, clinical improvements, particularly in subjective and patient-reported outcomes, cannot be unequivocally attributed to HBOT. Natural symptom fluctuation, regression to the mean, and contextual or placebo-related effects may have contributed... This also applies to the neuroimaging findings..."* / *"However, due to the uncontrolled design, therapeutic efficacy cannot be inferred, and these findings require confirmation in a randomized, sham-controlled trial."*
- Placebo benchmark (Discussion, citing Rekeland et al. 2024): *"Previous ME/CFS trials indicate that SF-36 PF is sensitive to contextual effects and natural fluctuation, with placebo/comparator groups showing mean improvements of approximately 10–13 points over longer follow-up, a magnitude close to the commonly used minimal clinically important difference of 8–10 points."*
- Multiplicity, exploratory fMRI & standing HR (Methods & Discussion): *"No formal multiplicity correction was applied across clinical endpoints."* / *"Analyses of thalamic subregions, as well as correlation analyses with clinical measures and responder versus non-responder comparisons, were considered exploratory and hypothesis-generating."* / *"Notably, in the passive standing test, patients showed an increased maximum heart rate upon standing, while resting heart rate remained unchanged, suggesting persistent or more pronounced orthostatic tachycardia."*
- Ongoing follow-up noted in Methods: *"Follow-up assessments continued at bimonthly intervals."*
- Funding note: Funding explicitly names *"the Klinik Bavaria Kreischa"*.

Live `NCT06118138` registry audit:
- Dates: `startDate = 2023-07-15`, `studyFirstSubmitDate = 2023-11-01` (+109 days), `studyFirstPostDate = 2023-11-07` (+115 days), `completionDate = 2025-12-31` (paper accepted May 15, 2026; published June 5, 2026).
- Cohort & aim drift: Registry specifies `enrollment = 60` from the `CFS_CARE` study at Klinik Bavaria in Kreischa (0 mentions of `CFS_CARE` in the paper; Funding names *"the Klinik Bavaria Kreischa"*), `healthyVolunteers = false` (paper recruited 30 HCs for single-scan MRI), and states *"The study does not focus on evaluating the efficacy of HBOT itself."*

| Endpoint / Element | Status in `NCT06118138` | Status in `PMC13244963` Abstract vs. Body |
|---|---|---|
| `SF-36 PF` at **4 weeks post-HBOT** | Registered **Primary** | **Omitted from Abstract Results**; body reports +4.50 [0.15, 8.85], p = 0.047, g = 0.51 (11/30 responders) |
| `SF-36 PF` on **last day of HBOT** | Secondary timepoint | **Reported in Abstract** (g = 0.71, p = 0.006; body prints *"6.3 points"*, CI 1.98 to 10.68) |
| `MBSQ` (44-symptom ME/CFS score) | Registered Secondary | 0 mentions anywhere in paper |
| 12-month bimonthly follow-up | Registered Secondary | Methods states *"Follow-up assessments continued at bimonthly intervals"*, yet 12-month results are omitted despite 2025-12-31 completion and June 2026 publication |
| `Bell` disability score | Registered Secondary | Omitted from Abstract & Results prose; our pooled Table 2 arithmetic change = +0.00 (38.00 -> 38.00) |
| Passive standing test (NASA lean) | Registered Secondary | Listed in Abstract Methods, **omitted from Abstract Results**; body/Table 2 show significant worsening (body p < 0.001; our pooled Table 2 arithmetic +8.83 bpm) |
| `SDMT` processing speed | **Unregistered** (0 hits) | Promoted in Abstract (g = 0.52, *"all p < 0.05"*; body Results prints p = 0.011); Table 2 improves **only** in SF-36 non-responders (+0.44 SD\* vs +0.22 SD NS) |
| Thalamic resting-state fMRI & volumetry | **Unregistered** (0 hits in protocol/outcomes) | Promoted in Title & Abstract; 30 HCs scanned **only once** (no longitudinal control); primary longitudinal voxel cutoff relaxed to p < 0.01 (`MOESM1` shows p < 0.001 sensitivity caption) |

## 2. Pooled N = 30 Arithmetic Computed from XML Table 2 Subgroups (11 Responders + 19 Non-Responders)

Note on attribution: every pooled baseline mean, pooled 4-week mean, pooled delta, and `d vs. baseline SD` value in this table is **our own arithmetic computed from Table 2's printed responder (n = 11) and non-responder (n = 19) means and SDs** (the article prints the two subgroup columns rather than pooled Table 2 columns). For `SF-36 Role physical` (a coarse-step subscale sitting at the scale end), pooled baseline/follow-up levels and the SD-based column are intentionally omitted to avoid small-cell bounding.

| Table 2 outcome (baseline -> 4 wk post-HBOT) | Our pooled arithmetic base -> 4 wk (delta) | Our `d` vs. baseline SD | Paper responders (n = 11) delta | Paper non-responders (n = 19) delta |
|---|---:|---:|---:|---:|
| **SF-36 Physical functioning (PRIMARY)** | 37.50 -> 42.00 (+4.50) | +0.22 | +17.73 (`***`) | -3.16 (ns) |
| SF-36 Role physical | level at scale end, not shown (delta +5.00) | not shown | +13.63 (ns) | +0.00 (ns) |
| SF-36 Role emotional | 62.23 -> 56.66 (-5.56) | -0.13 | +21.21 (ns) | **-21.06 (`*`, worse)** |
| SF-36 Energy/fatigue | 15.83 -> 19.84 (+4.00) | +0.23 | +8.64 (ns) | +1.32 (ns) |
| SF-36 Emotional well-being | 56.67 -> 60.13 (+3.47) | +0.16 | +6.90 (ns) | +1.48 (ns) |
| SF-36 Social functioning | 25.00 -> 28.75 (+3.76) | +0.20 | +21.59 (`**`) | **-6.57 (`*`, worse)** |
| SF-36 Pain | 31.33 -> 39.17 (+7.84) | +0.37 | +10.23 (ns) | +6.45 (ns) |
| SF-36 General health | 26.00 -> 27.33 (+1.33) | +0.10 | +4.55 (ns) | -0.53 (ns) |
| CFQ Total (lower = better) | 27.70 -> 24.76 (-2.94) | -0.74 | -5.28 (`**`) | -1.58 (ns) |
| CFQ Physical fatigue | 17.90 -> 16.40 (-1.50) | -0.50 | -2.91 (`*`) | -0.68 (ns) |
| CFQ Mental fatigue | 9.80 -> 8.37 (-1.43) | -0.93 | -2.36 (`**`) | -0.89 (ns) |
| **Bell disability score (REGISTERED)** | **38.00 -> 38.00 (+0.00)** | **+0.00** | +1.82 (ns) | -1.05 (ns) |
| Handgrip `Fmean` (kg) | 15.82 -> 16.75 (+0.93) | +0.08 | +1.70 (ns) | +0.49 (ns) |
| Handgrip `Fmax` (kg) | 19.02 -> 20.00 (+0.98) | +0.08 | +0.53 (ns) | +1.24 (ns) |
| **SDMT, SD (UNREGISTERED)** | -1.04 -> -0.68 (+0.36) | +0.34 | +0.22 (ns) | **+0.44 (`*`, NR only)** |
| 1-minute sit-to-stand (reps) | 15.64 -> 18.87 (+3.23) | +0.39 | +7.05 (`**`) | +1.02 (ns) |
| **Standing max HR, bpm (lower = better)** | **83.97 -> 92.80 (+8.83)** | **+0.75** | **+9.18 (`*`, worse)** | **+8.63 (`*`, worse)** |
| **Standing ΔHR, bpm (lower = better)** | **18.87 -> 24.96 (+6.09)** | **+0.60** | **+8.55 (`*`, worse)** | **+4.67 (`*`, worse)** |

## 3. Completer (N = 30) vs. Our Baseline-Carried-Forward ITT Arithmetic (N = 37) & Hedges' g Denominator

Aggregate dropouts: 7 of 37 (18.9%, discontinued early for reasons listed in the article; per-reason breakdown omitted).
- **Responder rate (>= 10 pts SF-36 PF at 4 wk):** Completer 11 / 30 = 36.7% (95% Wilson CI 21.9%–54.5%) vs. our BOCF ITT arithmetic 11 / 37 = 29.7% (17.5%–45.8%). Against `RituxME` blinded placebo (26 / 74 = 35.1%, mean +8.9 pts): Fisher p = 0.671 (ITT) and 1.000 (completer).
- Minor internal discrepancy: CFQ total g = -0.87 in Abstract vs. g = -0.89 in Results.

| Endpoint | Paper completer (N = 30) mean [95% CI] | Paper printed g (implied SD) | Our pooled cohort baseline SD (d_base) | Our BOCF ITT arithmetic (N = 37) mean [95% CI] | Our BOCF ITT p (df = 29–87 cal.) | Our ITT d_base |
|---|---:|---:|---:|---:|---:|---:|
| **SF-36 PF (4 wk, PRIMARY)** | +4.50 [0.15, 8.85] | +0.51 (8.82) | 20.63 (+0.22) | +3.65 [+0.11, +7.19] | 0.0435–0.0493 | +0.18 |
| SF-36 PF (Last day, Abstract) | 6.3 points [1.98, 10.68] | +0.71 (8.87) | 20.63 (+0.31) | +5.11 [+1.52, +8.69] | 0.0065–0.0079 | +0.25 |
| CFQ Total (4 wk) | -2.93 [-4.54, -1.33] | -0.89 (3.29) | 3.96 (-0.74) | -2.38 [-3.72, -1.03] | 0.0010–0.0013 | -0.60 |
| SF-36 Pain (Last day) | +10.25 [3.86, 16.64] | +0.79 (12.97) | 21.08 (+0.49) | +8.31 [+3.01, +13.61] | 0.0030–0.0038 | +0.39 |

## 4. Literature Context & Exact Statistical Power (`MDE80`)

- **Blinded sham-controlled HBOT RCT omission:** `NCT06118138` cites the protocol of Kjellberg et al.'s blinded sham-controlled `HOT-LoCO` Long COVID HBOT trial (`PMID 36323462`), yet `PMC13244963` (accepted May 2026) has 0 citations to the published April 2025 *BMJ Open* null `HOT-LoCO` RCT (`NCT04842448`, N = 80, RAND-36 PF +0.63, p = 0.87), while citing Zilberman-Itskovich (2022) five times. Fair dosing nuance: `HOT-LoCO` tested 10 sessions at 2.4 ATA rather than 40 sessions at 2.0 ATA, so a dose-dependent effect stays open.
- **Exact statistical power (80% power, two-sided alpha = 0.05, `nct.sf + finite_neg_tail`):**
  - Paired pre–post completers (N = 30, df = 29): `MDE80` d_z = 0.529 SD.
  - Paired pre–post ITT (N = 37, df = 36): `MDE80` d_z = 0.473 SD.
  - Responder vs. non-responder (11 vs 19, df = 28): `MDE80` d = 1.100 SD.
