# Efgartigimod (`NCT05633407` & `NCT05918978`) — Blinded Anti-FcRn IgG-Depletion RCT in Post-COVID POTS

- **ClinicalTrials.gov Records:**
  - **Primary Phase 2 Blinded RCT:** [`NCT05633407`](https://clinicaltrials.gov/study/NCT05633407) (argenx; triple-blinded, randomized `2:1`, `N = 53`: `36` Efgartigimod `10 mg/kg` IV weekly × 24 weeks vs `17` Placebo; results first posted `2025-05-23`).
  - **Open-Label Extension:** [`NCT05918978`](https://clinicaltrials.gov/study/NCT05918978) (`N = 33`, `TERMINATED`, results posted `2025-10-23`).
  - **Companion POTS Immunoglobulin Trials:** [`NCT03919773`](https://clinicaltrials.gov/study/NCT03919773) (2018 POTS IVIG vs Albumin quadruple-blind crossover, `N = 30`; non-post-COVID, adds rather than clears IgG) and [`NCT06524739`](https://clinicaltrials.gov/study/NCT06524739) (IgPro20 SubQ IgG, `N = 16`, `TERMINATED`).
- **Public Upstream Data (Auto-Downloaded Live, `~2 s`):** ClinicalTrials.gov v2 REST API (`NCT05633407`, `NCT05918978`, `NCT03919773`, `NCT06524739`).

---

## Plain-English Summary

A prominent autoimmune hypothesis holds that circulating IgG autoantibodies cause Post-COVID POTS and related post-infectious dysautonomia, motivating clinical trials of FcRn blockers, immunoadsorption, and intravenous immunoglobulin. `NCT05633407` is a completed, triple-blinded Phase 2 randomized trial (`N = 53`) of **efgartigimod** (an FcRn antagonist that clears circulating IgG) in Post-COVID-19 POTS; **the registry record contains no between-arm statistical tests**. Computing exact two-tailed tests directly from the posted registry data shows that efgartigimod achieved **strong pharmacodynamic target engagement**—reducing total human IgG by **`-69.34%`** versus **`+5.87%`** on placebo (`diff = -75.21 pp, p < 1e-12, Hedges' g = -8.14`) across 24 weeks—while **no clinical endpoint differed significantly between arms (`p = 0.32–0.78`): point estimates numerically favoured efgartigimod on `4 of 7` endpoints** (`MaPS -3.70 [-22.20, +14.80]`, `PROMIS Fatigue -2.50 [-8.77, +3.77]`, `2-week PGI-S 54.5% vs 33.3% [Fisher p = 0.315]`, `PGI-C 65.4% vs 53.3% [p = 0.517]`) **and placebo on `3 of 7`** (`COMPASS-31 +1.59 [-9.74, +12.91]`, `PROMIS Cognitive -2.80 [-9.42, +3.82]`, `1-week PGI-S 45.5% vs 53.3% [p = 0.743]`), with `38.9%` (`14/36`) of efgartigimod participants lacking Week-24 primary scores versus `11.8%` (`2/17`) on placebo (`Fisher p = 0.058`). In the terminated open-label extension (`NCT05918978`, `1/33` completed; week-24 data for `6–7 of 13` switched participants, baseline = extension day 1), symptom scores did not improve significantly (`COMPASS-31 +8.45, 95% CI -8.31 to +25.20, p = 0.263`; `MaPS +10.30, 95% CI -15.88 to +36.48, p = 0.358`; `efgartigimod→efgartigimod` also `+13.61, n = 10`), while all `5/5` switched participants with a week-24 `PGI-C` rating reported improvement—too few data to interpret. Alongside the 2018 POTS IVIG trial (`NCT03919773`, non-post-COVID, adds rather than clears IgG: median `COMPASS-31 -5.5 vs -10.6, p = 0.629`, while clinical improvement `7/15 [46.7%] vs 5/13 [38.5%]` numerically favoured IVIG, `p = 0.718`), sham-controlled immunoadsorption (`IAMPOCO`, [`clinical-trials-2025-2026-benchmark/`](../clinical-trials-2025-2026-benchmark/)), and sham-controlled plasma exchange (`NCT05445674`, `PMC11850642`), existing randomized trials have not demonstrated statistically significant clinical efficacy over placebo for unselected IgG clearance in Post-COVID POTS. *(Methodological analysis for scientific review only — not medical or clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - In `NCT05633407` (`N = 53`), weekly IV efgartigimod reduced total IgG by `-69.341 ± 6.064%` (`n = 27`) vs `+5.868 ± 13.138%` on placebo (`n = 14`), `diff = -75.209 [-83.056, -67.363] pp`, `Hedges' g = -8.14`; the registry record contains `0` between-arm statistical tests.
  - No clinical endpoint differed significantly between arms (`p = 0.315–0.776`); point estimates numerically favoured efgartigimod on `4 of 7` endpoints (`MaPS`, `PROMIS Fatigue`, `2-week PGI-S`, `PGI-C`) and placebo on `3 of 7` (`COMPASS-31`, `PROMIS Cognitive`, `1-week PGI-S`).
  - Missingness on the Week-24 primary endpoints was `3.3×` higher in the efgartigimod arm (`14/36 [38.9%]` vs `2/17 [11.8%]`, `OR = 4.77, Fisher p = 0.0582`), even though `31/36` completed the overall study (`9` study completers lacked Week-24 COMPASS-31/MaPS scores).
  - In the terminated open-label extension `NCT05918978` (`1/33` completed; week-24 data for `6–7` of `13` switched participants, baseline = extension day 1), `Placebo -> Efgartigimod` achieved `-59.64%` (`n = 4`) IgG depletion while continuous symptom scores did not improve significantly (`COMPASS-31 +8.45 [-8.31, +25.20], p = 0.263, n = 7`; `MaPS +10.30 [-15.88, +36.48], p = 0.358, n = 6`; `efgartigimod -> efgartigimod` COMPASS-31 also `+13.61 [-7.64, +34.86], n = 10`), and all `5/5` switched participants (`8/8` continued) with a week-24 `PGI-C` rating reported improvement—too few data to interpret.
- **Remains open (not established by this check):**
  - With `22/36` vs `15/17` Week-24 primary completers (no baseline adjustment possible from summary registry tables), **for COMPASS-31 a benefit larger than ~10 points is excluded (`95% CI -9.74 to +12.91`); for MaPS, the interval (`-22.20 to +14.80`) is too wide to exclude a large benefit** (including a benefit comparable to the whole placebo response of `-19.8`).
  - Standing heart-rate / orthostatic vital signs and autoantibody-stratified subgroup analyses were not posted to ClinicalTrials.gov and cannot be assessed here.

## Specific Questions for Authors / Reviewers

1. **Missing Week-24 primary data (`9` completers):** Why did `31/36` efgartigimod participants complete the study (`27` with Week-24 IgG and `26` with Week-24 PGI-C) while only `22/36` (`61.1%`) had Week-24 COMPASS-31 and MaPS scores, and what are the full intention-to-treat (MMRM / multiple-imputation) treatment estimates across all `53` randomized participants?
2. **Pre-specified statistical tests & objective vitals:** Will the sponsor publish the pre-specified primary statistical model and objective orthostatic vital signs (standing heart rate, tilt/active-stand hemodynamics) from `NCT05633407`?
3. **Autoantibody biomarker stratification:** Among participants in `NCT05633407` with `-69%` IgG depletion, did baseline GPCR or autonomic autoantibody titers predict clinical response, or was clinical change unrelated to IgG reduction?

---

## Exact Numbers & Reproduction

### 1. `NCT05633407` Week-24 Efficacy & Target Engagement (Two-Tailed Welch `t` & Exact Fisher)

| Endpoint (`NCT05633407`) | Efgartigimod (`n`) | Placebo (`n`) | Diff `[95% CI]` | Two-Tailed `p` | Hedges' `g` / OR | Direction |
|---|---:|---:|---:|---:|---:|---|
| **Total IgG `%` Change (PD)** | **`-69.34% ± 6.06%`** (`27`) | `+5.87% ± 13.14%` (`14`) | **`-75.21 [-83.06, -67.36]`** | **`< 1e-12`** | **`g = -8.14`** | **Strong IgG depletion** |
| **COMPASS-31 (Primary)** | `-14.37 ± 15.25` (`22`) | `-15.96 ± 17.30` (`15`) | `+1.59 [-9.74, +12.91]` | `0.7759` | `g = +0.10` | Not significant (favours placebo numerically) |
| **MaPS (Primary)** | `-23.50 ± 25.87` (`22`) | `-19.80 ± 27.75` (`15`) | `-3.70 [-22.20, +14.80]` | `0.6854` | `g = -0.14` | Not significant (favours efgartigimod numerically) |
| **PROMIS Fatigue 8a** | `-9.50 ± 8.77` (`22`) | `-7.00 ± 9.40` (`15`) | `-2.50 [-8.77, +3.77]` | `0.4212` | `g = -0.27` | Not significant (favours efgartigimod numerically) |
| **PROMIS Cognitive 6a** *(↑ better)* | `+3.90 ± 9.58` (`22`) | `+6.70 ± 9.74` (`15`) | `-2.80 [-9.42, +3.82]` | `0.3943` | `g = -0.28` | Not significant (favours placebo numerically) |
| **PGI-S Improved (1-wk)** | `45.5%` (`10/22`) | `53.3%` (`8/15`) | `-7.9 pp` | `0.7431` | `OR = 0.73` | Not significant (favours placebo numerically) |
| **PGI-S Improved (2-wk)** | `54.5%` (`12/22`) | `33.3%` (`5/15`) | `+21.2 pp` | `0.3152` | `OR = 2.40` | Not significant (favours efgartigimod numerically) |
| **PGI-C Improved** | `65.4%` (`17/26`) | `53.3%` (`8/15`) | `+12.1 pp` | `0.5170` | `OR = 1.65` | Not significant (favours efgartigimod numerically) |
| **Missing Wk-24 Primary Data** | `38.9%` (`14/36`) | `11.8%` (`2/17`) | `+27.1 pp` | `0.0582` | `OR = 4.77` | `3.3×` higher missingness |

### Run

```bash
python efgartigimod-2025-pcpots-rct/reproduce.py
# Optional: --cache-dir /path/to/cache
```
