# Wang et al. (2026, *Journal of Translational Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC12952015` JATS XML (`DOI 10.1186/s12967-025-07624-7`) and `MOESM2` (`12967_2025_7624_MOESM2_ESM.docx`). No individual-level participant data are publicly deposited. Zero Tuina arm dropout counts below five, Tuina per-protocol sample sizes exposing small dropouts by subtraction from 55, exact attrition p-values that uniquely back-solve counts below five, implied Tuina dropout values, small Table 1 education/occupation cells, small adverse-event counts, or email addresses are printed.

## 1. Registration Timeline & Undisclosed ITT Baseline Outcome Imbalances (`n = 55` vs `55`)

- **Retrospective registration (`ITMCTR2025000002`):** Recruitment ran from April 10, 2024 to January 10, 2025 (`275` days; follow-up ended January 15, 2025). Registration on January 1, 2025 occurred **`266` days after opening** and `9` days before closing (`96.7%` of the recruitment window elapsed).
- **Baseline outcome tests omitted from Table 1:** Table 1 compares demographics only and states *"comparable baseline profiles"*. Two-sample t-tests on Tables 2–3 baseline outcomes (`n = 55` per arm) show that Tuina started significantly worse on the primary fatigue endpoint and two key subscales:

| Outcome (ITT `n = 55` vs `55`) | Tuina Baseline | Control Baseline | Diff (`T - C`) | `t` | Exact `p` | Audit note |
|---|---:|---:|---:|---:|---:|---|
| `CFQ-11` Total (Primary) | `22.56 (4.43)` | `20.27 (5.19)` | `+2.29` | `+2.49` | **`0.0143`** | Significant baseline imbalance (worse in Tuina) |
| `CFQ_PF` Physical Fatigue | `14.62 (2.97)` | `12.96 (3.40)` | `+1.66` | `+2.73` | **`0.0075`** | Significant baseline imbalance |
| `CFQ_MF` Mental Fatigue | `7.95 (2.01)` | `7.31 (2.21)` | `+0.64` | `+1.59` | `0.1150` | — |
| `PSQI` Daytime Dysfunction | `2.76 (0.43)` | `2.42 (0.69)` | `+0.34` | `+3.10` | **`0.0025`** | Significant baseline imbalance |
| `HADS-D` Depression | `7.49 (3.82)` | `7.49 (3.82)` | `0.00` | `0.00` | `1.0000` | Digit-identical mean & SD in both arms |
| `SF-36` Physical Functioning | `80.73 (18.34)` | `84.55 (13.69)` | `-3.82` | `-1.24` | `0.2184` | Near healthy population norms (`81–85`) |

## 2. Informative Control Dropout & Deconvolved 4-Week Imputed Scores (`14` Control Dropouts vs `41` Completers)

Control attrition was **`14 of 55` (`25.5%`)**, several-fold higher than in the Tuina arm (fewer than five missing; Fisher exact `p < 0.01`). Subtracting Appendix S3 Control completers (`n = 41`) from ITT Controls (`n = 55`) recovers the exact baseline and 4-week imputed summary statistics of the `14` Control dropouts (including worst-case `±0.005` rounding bounds on every printed mean and SD):

- **Proven informative baseline dropout in Controls:** The `14` Control dropouts had baseline `CFQ-11 = 22.79 ± 5.94` versus `19.41 ± 4.68` in the `41` Control completers (`diff = +3.38`, `t = 2.17`, **`p = 0.0342`**, `d = 0.67`) and `CFQ_PF = 14.63 ± 3.80` versus `12.39 ± 3.10` (`+2.24`, `t = 2.20`, **`p = 0.0320`**, `d = 0.68`).
- **Collapsed 4-week imputed scores for the `14` Control dropouts:** Methods states arm-specific MICE predictive mean matching (`m = 5`) using only demographics (`age, sex, height, weight, education, occupation`), omitting baseline outcomes. Yet deconvolution reveals harsh fatigue imputation (`+4.83` points worse than completers) and near-constant integer PSQI subscales:

| 4-Week Outcome | Control Completers (`n = 41`) | Imputed `14` Control Dropouts (`±0.005` mean range) | Max rounding-compatible SD | Audit note |
|---|---:|---:|---:|---|
| `CFQ-11` Total | `13.68 (4.95)` | **`18.51`** `[18.48, 18.55]` | `<= 1.62` | `+4.83` pts worse than completers; tight variance |
| `CFQ_PF` | `8.85 (3.28)` | **`12.78`** `[12.74, 12.81]` | `<= 1.37` | `+3.93` pts worse than completers |
| `CFQ_MF` | `4.83 (2.10)` | `5.69` `[5.66, 5.73]` | `<= 0.74` | Tight variance |
| `PSQI` Total | `8.02 (3.75)` | **`9.00`** `[8.97, 9.04]` | `<= 0.64` | Exact integer sum of the 7 subscales below |
| `PSQI` Sleep Duration | `1.22 (0.73)` | `0.98` `[0.95, 1.02]` (~`1`) | `<= 0.16` | Collapsed near `1` |
| `PSQI` Sleep Disturbance | `1.29 (0.72)` | `2.00` `[1.96, 2.03]` (~`2`) | `<= 0.27` | Collapsed near `2` |
| `PSQI` Daytime Dysfunction | `2.00 (0.89)` | `2.98` `[2.95, 3.02]` (~`3`) | `<= 0.45` | Collapsed at scale ceiling `3` |
| `PSQI` Sleep Quality | `1.27 (0.71)` | `1.98` `[1.94, 2.01]` (~`2`) | `<= 0.35` | Collapsed near `2` |
| `PSQI` Sleep Latency | `1.22 (0.96)` | `0.98` `[0.95, 1.02]` (~`1`) | `<= 0.24` | Collapsed near `1` |
| `PSQI` Sleep Efficiency | `0.73 (1.10)` | `0.02` `[-0.01, 0.06]` (~`0`) | `<= 0.38` | Collapsed near `0` |
| `PSQI` Sleep Medication | `0.29 (0.78)` | `0.02` `[-0.02, 0.05]` (~`0`) | `<= 0.34` | Collapsed near `0` |

- **Baseline Tuina `PSQI` Sleep Efficiency mathematical impossibility:** In Table 3 (ITT `n = 55`), baseline Tuina `PSQI` Sleep Efficiency is `0.62 ± 0.76`, giving a maximum rounding-compatible sum of squared deviations `54 × 0.765^2 = 31.60`. In Appendix S3 (its strict per-protocol subset, fewer than five excluded), baseline Tuina `PSQI` Sleep Efficiency is `0.65 ± 0.89`, whose sum of squared deviations strictly exceeds `39` even under worst-case rounding — mathematically impossible for a strict subset (`SS_itt` must be `>= SS_pp`).

## 3. `PSQI` Bonferroni Audit, MNAR Tipping Point & Construct Checks

- **`PSQI` Bonferroni threshold (`α = 0.05 / 7 = 0.00714`):** Only `1 of 7` subscales (`Sleep Duration`, `p = 0.002`) passes Bonferroni in ITT, whereas **`0 of 7` pass in Appendix S3 per-protocol** (`Sleep Duration p = 0.010`, `Disturbance 0.655`, `Daytime Dysfunction 0.074`, `Quality 0.552`, `Latency 0.201`, `Efficiency 0.014`, `Medication 0.557`), contradicting main-text Results stating per-protocol *"largely mirrored"* ITT for sleep duration.
- **Control-dropout MNAR tipping point (primary `CFQ-11`, holding Tuina ITT unchanged):** Reported ITT `CFQ-11` adjusted mean difference is `-2.90` (`95% CI -4.69 to -1.12`, `p = 0.002`, implied `SE ≈ 0.900`, `df = 107`) versus `-2.20` (`p = 0.034`) in per-protocol. Holding the Tuina ITT arm fixed, primary `CFQ-11` crosses `p >= 0.05` if the `14` Control dropouts averaged `<= 14.13` (vs imputed `18.51`). At the Control completer mean (`13.68`), adjusted mean difference moves to `-1.67` (`p ≈ 0.066`, non-significant); at `1.0` point below completers (`12.68`), `-1.42` (`p ≈ 0.119`).
- **Cohort severity, control response, and null secondary endpoints:** Baseline `SF-36` Physical Functioning was `80.73` (Tuina) and `84.55` (Control), near healthy norms; `69.1%` (`38 of 55`; `29 of 41`, `70.7%` in PP) of usual-care controls achieved the 4-week `>= 3`-point `CFQ-11` MCID; Appendix S1.2 usual care encouraged *"jogging or swimming"*; and `SF-36` Physical Functioning (`p = 0.334`), `SF-36` Bodily Pain (`p = 0.856`), and `HADS-D` (`p = 0.347`) showed no statistically significant between-group benefit.

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC12952015`):** Transparently labeled *"Retrospectively registered"*; openly included Appendix S3 (PP) and Appendix S4 (covariate-adjusted ITT, `CFQ-11 -2.63, p = 0.005`); Limitations disclose *"participants and practitioners were not blinded"*, *"all endpoints were patient-reported, without objective physiological or performance measures"*, *"dropout was higher in the control group, raising the possibility of attrition bias"*, and `SF-36` physical-function *"ceiling effect"*.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, exact noncentral-t on randomized sizes `55` vs `55`, rounded to 1 decimal):** `MDE80 ≈ 0.5 SD`.
