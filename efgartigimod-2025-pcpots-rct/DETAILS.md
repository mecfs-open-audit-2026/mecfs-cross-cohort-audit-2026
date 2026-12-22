# Detailed Verification Notes: Efgartigimod (`NCT05633407` & `NCT05918978`)

Full registry breakdown for the primary trial, terminated open-label extension,
and companion POTS immunoglobulin trials supporting [README.md](README.md).
Research use only; not clinical advice.

## ClinicalTrials.gov Records Fetched Live

- **Primary Phase 2 Blinded RCT:**
  [`NCT05633407`](https://clinicaltrials.gov/study/NCT05633407) (argenx;
  triple-blinded, randomized 2:1, N = 53: 36 Efgartigimod 10 mg/kg IV weekly x
  24 weeks vs 17 Placebo; results first posted 2025-05-23). The registry record
  contains 0 between-arm statistical tests.
- **Open-Label Extension:**
  [`NCT05918978`](https://clinicaltrials.gov/study/NCT05918978) (N = 33,
  `TERMINATED`, results posted 2025-10-23).
- **Companion POTS Immunoglobulin Trials:**
  - [`NCT03919773`](https://clinicaltrials.gov/study/NCT03919773): 2018 POTS
    IVIG vs Albumin quadruple-blind crossover (N = 30; non-post-COVID; adds
    rather than clears IgG).
  - [`NCT06524739`](https://clinicaltrials.gov/study/NCT06524739): `IgPro20`
    SubQ IgG vs Placebo (N = 16, `TERMINATED` early; 3 of 11 vs 0 of 5 Period-1
    completers).

## Precision Numbers and Open-Label Extension Details

1. **Primary Phase 2 (`NCT05633407`):**
   - Total IgG % change: Efgartigimod -69.341 ± 6.064% (n = 27) vs Placebo
     +5.868 ± 13.138% (n = 14); diff = -75.209 [-83.056, -67.363] pp, Hedges'
     g = -8.14, p < 1e-12.
   - Four of 7 clinical point estimates numerically favored efgartigimod
     (`MaPS`, `PROMIS Fatigue 8a`, 2-week `PGI-S`, `PGI-C`) and 3 of 7 favored
     placebo (`COMPASS-31`, `PROMIS Cognitive 6a`, 1-week `PGI-S`); none
     reached statistical significance (p = 0.3152 to 0.7759).
   - Missing Week-24 primary endpoints (`COMPASS-31` and `MaPS`): 14 of 36
     (38.9%) on efgartigimod vs 2 of 17 (11.8%) on placebo (3.3x higher;
     OR = 4.77, Fisher p = 0.0582). Because 31 of 36 efgartigimod participants
     completed the study (27 with Week-24 IgG, 26 with Week-24 `PGI-C`), 9
     study completers lacked Week-24 `COMPASS-31` and `MaPS` scores.
2. **Terminated Open-Label Extension (`NCT05918978`):**
   - Only 1 of 33 participants completed the full extension; Week-24 data exist
     for 6–7 of 13 participants who switched from placebo to efgartigimod
     (baseline = extension Day 1).
   - Switched (`Placebo -> Efgartigimod`): IgG dropped -59.64% (posted summary
     for available labs), while continuous symptom scores did not improve
     significantly (`COMPASS-31` +8.45 [-8.31, +25.20], p = 0.263, n = 7;
     `MaPS` +10.30 [-15.88, +36.48], p = 0.358, n = 6).
   - Continued (`Efgartigimod -> Efgartigimod`): `COMPASS-31` +13.61 [-7.64,
     +34.86] (n = 10).
   - Categorical `PGI-C`: all 5 of 5 switched participants and 8 of 8 continued
     participants with a Week-24 `PGI-C` rating reported improvement — too few
     data to interpret alongside the non-significant continuous scores.
3. **Companion IVIG and Blinded IgG-Removal Context:**
   - In `NCT03919773` (2018 non-post-COVID POTS IVIG, which adds rather than
     clears IgG), median `COMPASS-31` change was -5.5 vs -10.6 (p = 0.629),
     while clinical improvement was 7 of 15 (46.7%) vs 5 of 13 (38.5%,
     p = 0.718).
   - Alongside sham-controlled immunoadsorption (`IAMPOCO`, `NCT05841498`,
     see [`clinical-trials-2025-2026-benchmark/`](../clinical-trials-2025-2026-benchmark/)),
     sham-controlled plasma exchange (`PLEX`, `NCT05445674`, `PMC11850642`),
     and sham-controlled crossflow TPE (`ISRCTN13629437`,
     [`zenodo21570751-tpe-longcovid-rct/`](../zenodo21570751-tpe-longcovid-rct/)),
     blinded randomized trials have not demonstrated statistically significant
     clinical efficacy over placebo for unselected IgG clearance in Post-COVID
     POTS or Long COVID.
