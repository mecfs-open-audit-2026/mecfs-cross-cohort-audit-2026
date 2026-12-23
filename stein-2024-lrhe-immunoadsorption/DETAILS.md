# Stein, Scheibenbogen et al. (2024, *Lancet Reg. Health Eur.*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every aggregate check below is recomputed by `reproduce.py` directly from `PMC11699797` JATS XML (`DOI 10.1016/j.lanepe.2024.101161`) and the ClinicalTrials.gov v2 API (`NCT05629988`). Table 1 individual rows are parsed in memory only and never reproduced. No small counts or range ends are printed.

## 1. Aggregate Table 1 Reconstruction & Confidence-Interval Symmetry Check (`N = 20`)

| Metric (`N = 20`: `13` F, `7` M) | Paper printed | Recomputed from `PMC11699797` Table 1 | Audit note |
|---|---:|---:|---|
| Age / Illness duration median (IQR) | `40` (`36–51`) yr / `22` (`15–31`) mo | `40` (`36–51`) yr / `22` (`15–31`) mo | Matches |
| Baseline → Month-1 `SF-36 PF` | Mean change `+17.75` (`p < 0.0001`) | `30.00 ± 14.87` → `47.75 ± 21.67`; `Δ = +17.75 ± 17.51` (`SE = 3.915`), paired `t(19) = 4.534`, `p = 2.27e-4` (Wilcoxon `p = 4.39e-4`) | Short-term gain holds numerically |
| Month-1 `SF-36 PF` 95% CI | `[13.41, 26.16]` (midpoint `19.79`) | Paired `t`-CI **`[9.56, 25.94]`**; normal `z`-CI `[10.08, 25.42]`; 20k bootstrap `[10.50, 25.50]` | Printed CI is asymmetric (`-4.34` vs `+8.41` around `17.75`), impossible for paired `t` or symmetric REML LMM; paired lower bound crosses below the 10-point MCID |
| Effect size (`d = 1.19`) | Cohen's `d = 1.19` | Glass's Delta (`Δ / SD_pre`) = `1.194`; paired `d_z` = `1.014`; pooled-SD `d_av` = `0.955` | Matches Glass's Delta (all three remain `>= 0.80`) |
| Other 8 continuous LMM 95% CIs (`M6 PF`, `IgG`, `β2 AR-AB`, `Energy`, `Pain`, `COMPASS-31`, `FSS`, `Bell`) | Printed across Results | Maximum `|midpoint - estimate| = 0.010` | Confirms `[13.41, 26.16]` is an isolated reporting anomaly |

## 2. Responder Counts, Baseline Comparisons & Biomarker Dissociation

- **Responder sum contradiction (`14 + 7 = 21 != 20`):** Results text and `Fig. 1b–c` print `14` responders and `7` non-responders (`21` total), and `Fig. 1c`'s caption defines non-responders as `<= 10` points (overlapping the `>= 10` responder cutoff for patients at exactly `+10`). Table 1 contains `14 Yes` and `6 No`, and the `6 No` patients have identical M0 and M1 means (`32.50` vs `32.50`), matching `Fig. 1c`'s flat non-responder curve and indicating a label/count typo rather than altered data.
- **Baseline covariates & regression-to-mean:** Responders had median age `48.0` yr (mean `46.2`) versus `36.5` yr (mean `37.0`) in non-responders; prespecified Mann–Whitney U is non-significant (`p = 0.0747`; Welch `p = 0.0088`). Baseline `SF-36 PF` did not correlate strongly with Month-1 change (Spearman `r = -0.142`, `p = 0.549`).
- **Autoantibody rebound vs clinical durability (`Fig. 2`) & objective tests:** Baseline `β2 AR-AB` did not separate responders from non-responders, and autoantibodies declined in all patients regardless of response. By Month 6, `Fig. 2` shows all 7 measured immunoglobulins and GPCR autoantibodies (`IgG`, `IgA`, `IgM`, `β1`, `β2`, `M3`, `M4`) returned to baseline (`ns`), while `SF-36 PF` (`+12.81`, `95% CI [4.99, 20.61]`, `p = 0.002`), fatigue, pain, PEM, and `COMPASS-31` remained improved. EndoPAT `RHI` showed no significant Month-6 change, and repeat handgrip strength reached unadjusted `p = 0.042` (`+20%`, CI `2–39%`) in women (`n = 13`) only.

## 3. Uncited Retrospective Registration (`NCT05629988`) & Protocol Differences

| Field | ClinicalTrials.gov `NCT05629988` / `mmc1` protocol | Published article (`PMC11699797`) |
|---|---|---|
| Linkage & funding | `NCT05629988` (*"Repeat Immunoadsorption Post Covid ME/CFS"*), BMBF `01EP2201`, Charité, `N = 20` | BMBF `01EP2201`, `N = 20`; `NCT05629988` never cited |
| Timing | Actual start `2022-08-28`; first submitted `2022-11-14` (`78` days / `~2.5` mo retrospective; posted `2022-11-29`; completion `2025-03-31`) | Submitted retrospectively; 12-month follow-up ran past publication |
| Registered secondary outcomes | Includes Chalder Fatigue Scale (4 wk, 6 mo, 12 mo), Passive Standing Test (4 wk, 6 mo, 12 mo), work ability in daily hours (12 mo); `mmc1` also lists SDMT and repeat IA cycles at Months 3 and 6 | Chalder Fatigue, Passive Standing Test, SDMT, and work ability are omitted; `7` relapsing patients received 1 repeat IA within 6–12 months |
| Supplement caption error (`mmc2`) | `Figure S2` Bell score | Prints *"100 indicating maximum disease severity"*, inverting Methods (`0 =` bedbound, `100 =` healthy) |

## 4. Author Disclosures & Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC11699797`):** Explicitly notes small sample size, uncontrolled design, subjective primary endpoints, diagnostic-only `DSQ-PEM`, acute lorazepam option, catheter-related internal jugular vein thrombosis risk, exclusion of homebound patients, autoantibody reduction *"independent of response"*, ongoing German randomized controlled trials, and Charité/CellTrend `β2 AR-AB` patent plus CellTrend, Berlin Cures, and Miltenyi Biotec ties.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):** Paired `N = 20` gives `MDE80 = 0.66 SD` (`~11.6 SF-36 PF` points).
