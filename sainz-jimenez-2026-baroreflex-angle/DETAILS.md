# Sáinz-Jiménez et al. (2026, Long COVID Baroreflex Angle) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Figures without an asterisk are recomputed directly by `reproduce.py` from `OSF:hb6mn` (`PMC13410891`); figures marked with an asterisk (`*`) come from a separate independent re-derivation on `OSF:hb6mn` outside `reproduce.py`. Zero folder names, filenames, individual subject rows, or small (`n < 5`) clinical sub-cells are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13410891`) discloses | Independent verification on `OSF:hb6mn` | Assessment |
|---|---|---|---|
| Public raw recordings & formula | Releases raw beat-to-beat recordings on `OSF:hb6mn`; defines BRS as *"the change in inter-beat interval in milliseconds per unit of change in blood pressure"* and calls `θ` *"BRS measured by the Theta (θ) values"* (`cot(2θ) = (A* - C*)/B*`, `y* = ΔIBI / 10`); *"coupling"* and *"coherence"* do not appear | 50 paired supine and standing sequence CSVs analysed (14 controls, 36 patients). Conic formula equals leading PCA eigenvector angle of `Cov(ΔSBP, ΔIBI/10)` to `1.28e-13°` (Cov > 0); group `θ` means sit within ~5° of Table 1 (`77.28°` vs `76.71°` controls; `19.17°` vs `19.81°` `MP θ < 40`; HRV `ρ = 0.921, 0.849, 0.834`). | Formula reproduced; `θ` means within about 5° |
| Variability-ratio dependence (`γ`) | Gives no coherence requirement for `θ` | `tan(2θ) = 2rγ / (1 - γ²)`: for `r > 0`, `θ < 45° ⇔ γ < 1`, and at `r = 0` the principal axis is the axis of larger variance (exact at `45°`, nearly so at `40°`). Median `\|2·Cov\| / \|Var(y*) - Var(x)\|` is `0.765` supine (`34/50 < 1.0`) and `1.143` standing (`23/50 < 1.0`). Zero-covariance `γ` tracks `θ` (`ρ = 0.9575` sup, `0.9675` ortho), matches `50/50` sup `< 45°` and `< 40°`, and gives standing AUC `0.921` vs `θ` `0.901` (diff `0.020`, 95% CI `0.00–0.06`*). | `θ` is set mostly by `γ`; no difference resolved between `γ` and `θ` on standing AUC |
| Decoupling stress tests (folded vs unfolded) | Validated `θ` against Sequence BRS (`ρ > 0.7`); paper's color scale suggests unfolded angles | Beat-to-beat coupling IS present: lag-0 `r` averages `0.51` sup / `0.42` ortho (`> shift null` in `> 45/50` each*), LF coherence `>= 0.5` in `29/50` sup & `32/50` ortho* (breathing may contribute). Under circular shifts: folded `[0°, 90°]` AUC is `0.929 -> 0.831` (`0.846`*) sup and `0.901 -> 0.897` (`0.901`*) ortho; unfolded `(-45°, 135°]` AUC is `0.911 -> 0.688` (`0.694`*) sup and `0.901 -> 0.865` (`0.816`*) ortho. Folded `< 40°` avg agreement (`100%` sup, `~96%` shifts / `~93%` shuffles ortho) follows algebra. Covariance measures go to zero (`OLS BRS 9.12 -> -0.01`, AUC `0.869 -> 0.500`), whereas LF alpha keeps `ρ = 0.96` (`AUC 0.871 -> 0.871`*) and Seq BRS keeps `AUC 0.954 -> 0.927` (`0.929`*). | Separation survives decoupling only in part (standing, folded); no coherence requirement stated |
| Bimodal `40.65°` subgroup split | Asserts in places (*"We observed a bimodal distribution of Theta supine angle"*, Fig. 4 title) and hedges in others (*"seemed to fit a bimodal distribution"*, *"hypothesis-generating"*) | At `n = 36` paired patients, `log(γ)` Shapiro-Wilk `W = 0.9730, p = 0.5118` (low power); `θ` tests disagree (Shapiro-Wilk `p = 0.0114`; dip `p = 0.51`*, Silverman `0.17`*, mixture `0.08`*, mixture `0.006`* folded; dip power ~23%* even for well-separated components). Mapping unimodal `log(γ)` draws to `θ` with observed `r` looks bimodal in `2%` (dip), `11%` (Silverman), and `31%` (mixture) of simulations*. | Bimodality of `θ` not established at `n = 36`; angle-map role not shown |
| Unshifted correlation, raw physiology & export format | Notes in *Future directions* that larger cohorts are needed for age, sex, and severity; main text gives no age or BMI by group (minor ethics code discrepancy: `INF-4452 23-24-1` in Methods vs `NER-4340 22-24-1` in Ethics Statement) | Unshifted supine `r(ΔSBP, ΔIBI)`: `0.50` vs `0.53`, `MW p = 0.991, AUC = 0.498` (`95% CI 0.34–0.66`*: no difference detected, wide interval); lag-1 `r` not detected (`p = 0.133`). Lower HRV (`SDNN d = -2.91`, `RMSSD -2.03`), higher HR (`d = +1.74`), lower Seq BRS (`-2.49`), and lower `OLS BRS` (`AUC 0.869 / 0.861`; `MDE80 d = 0.901`) are present in the recordings. All `14/14` control CSVs use 2-col seconds format (`9/14` at `5–10 ms`) whereas all `36/36` paired patient CSVs use multi-column millisecond format (median `1.0 ms`; cause unknown). | Patients' lower variability & regression slope present; demographics and export format may contribute |

## 2. Table 1 Reproduction from `OSF:hb6mn` (`n = 50` Paired Recordings)

| Group / Metric | Recomputed from `OSF:hb6mn` | Published Table 1 (`PMC13410891`) |
|---|---:|---:|
| Controls (`n = 14`) — `θ` supine (°) | 77.28 ± 4.26 | 76.71 ± 4.66 |
| Controls (`n = 14`) — `θ` standing (°) | 55.75 ± 12.44 | 57.32 ± 11.68 |
| Controls (`n = 14`) — SBP supine (mmHg) | 101.3 ± 10.7 | 102.0 ± 11.2 |
| Controls (`n = 14`) — HR supine (bpm) | 58.4 ± 7.0 | 57.6 ± 6.7 |
| Controls (`n = 14`) — `RMSSD` supine (ms) | 79.5 ± 19.5 | 77.4 ± 20.3 |
| Controls (`n = 14`) — `SD2/SD1` standing | 3.13 ± 0.65 | 3.13 ± 0.85 |
| Paired patients (`n = 36`) — `θ` supine (°) | 47.50 ± 25.28 | 51.09 ± 26.43 |
| `MP-S` (`n = 13`) — `θ` sup / ortho (°) | 62.89 ± 11.89 / 42.74 | 62.91 ± 11.54 / 40.92 |
| `MP Δθ >= 40` (`n = 9`) — `θ` sup / ortho (°) | 69.36 ± 5.37 / 18.33 | 73.66 ± 15.33 / 14.49 |
| `MP θ <= 40` (`n = 14`) — `θ` sup / ortho (°) | 19.17 ± 11.87 / 10.84 | 19.81 ± 12.11 / 10.38 |
| Cross-cohort `ρ(θ_sup, RMSSD / pNN50 / SDNN)` | 0.921 / 0.849 / 0.834 | 0.90 / 0.85 / 0.83 |

## 3. Beat-to-Beat Decoupling Stress Tests (`n = 50` Paired Recordings)

`reproduce.py` computes both folded angles in `[0°, 90°]` (reflecting negative-covariance angles into the first quadrant) and continuous unfolded angles in `(-45°, 135°]`. In an independent re-derivation shifting `ΔIBI` directly*, circular-shift AUCs are: folded supine `0.929 -> 0.846`* and standing `0.901 -> 0.901`*; unfolded supine `0.911 -> 0.694`* and standing `0.901 -> 0.816`*; low-frequency alpha index `0.871 -> 0.871`* (`ρ = 0.96`*); Sequence BRS slope `0.954 -> 0.929`*.

| Metric | Observed mean (AUC) | 50 random circular shifts on `IBI` (`>= 30` beats): mean (AUC, `ρ` vs obs) | 50 random `ΔIBI` shuffles (exact marginal SD): mean (AUC, `ρ` vs obs) |
|---|---:|---:|---:|
| `θ` supine folded `[0°, 90°]` (°) | 55.84 (0.929) | 63.74 (0.831, +0.826) | 63.95 (0.813, +0.815) |
| `θ` standing folded `[0°, 90°]` (°) | 33.06 (0.901) | 33.61 (0.897, +0.885) | 30.46 (0.902, +0.887) |
| `θ` supine unfolded `(-45°, 135°]` (°) | 56.34 (0.911) | 64.90 (0.688, +0.603) | 64.73 (0.714, +0.633) |
| `θ` standing unfolded `(-45°, 135°]` (°) | 31.91 (0.901) | 35.78 (0.865, +0.655) | 28.76 (0.830, +0.649) |
| `OLS BRS` supine (ms/mmHg) | 9.12 (0.869) | -0.014 (0.500, -0.011) | -0.029 (0.467, -0.018) |
| `OLS BRS` standing (ms/mmHg) | 3.77 (0.861) | +0.009 (0.497, -0.019) | +0.003 (0.490, -0.019) |
| Lag-0 `r(ΔSBP, ΔIBI)` supine | +0.510 (0.498) | 0.000 (0.498, -0.008) | -0.001 (0.469, +0.044) |
| Lag-0 `r(ΔSBP, ΔIBI)` standing | +0.416 (0.677) | +0.001 (0.497, -0.014) | +0.001 (0.491, -0.010) |
| `BEI` supine | 0.550 (0.583) | 0.245 (0.605, +0.494) | — |
| `BEI` standing | 0.544 (0.714) | 0.299 (0.670, +0.571) | — |
| Sequence BRS supine slope | 16.33 (0.954) | 16.60 (0.927, +0.946) | — |
| Folded `< 40°` avg agreement (sup / ortho) | Reference | **100.0% / 95.9%** (~96%) | **100.0% / 93.3%** (~93%) |

Deterministic half-window circular shift (`IBI`): folded supine `< 40°` match `50/50` (`ρ = 0.794`, AUC `0.841` vs `0.929` obs) and standing `48/50` (`ρ = 0.902`, AUC `0.913` vs `0.901` obs); unfolded supine AUC `0.708` vs `0.911` (`ρ = 0.577`) and standing AUC `0.885` vs `0.901` (`ρ = 0.725`).

## 4. Unshifted Correlation & Raw Physiological Differences (`n = 36` Paired Patients vs `n = 14` Controls)

Two-sample 80% statistical power (`α = 0.05`, two-sided) at `n = 36` vs `14` is `Cohen's d = 0.901`. Within recordings, beat-to-beat coupling is present: lag-0 `r` exceeds its own shift null in more than 45 of 50 recordings in each posture*, and low-frequency coherence is at least 0.5 in 29 of 50 supine and 32 of 50 standing recordings* (breathing could contribute).

| Metric | Patients mean ± SD (`n = 36`) | Controls mean ± SD (`n = 14`) | Cohen's d | Mann-Whitney U p | AUROC |
|---|---:|---:|---:|---:|---:|
| Lag-0 `r(ΔSBP, ΔIBI)` supine | +0.50 ± 0.24 | +0.53 ± 0.12 | -0.16 | 0.991 | 0.498 (0.34–0.66*) |
| Lag-1 `r(ΔSBP, ΔIBI)` supine | +0.13 ± 0.30 | -0.01 ± 0.31 | +0.46 | 0.133 | 0.639 |
| Resting HR supine (bpm) | 73.30 ± 9.08 | 58.41 ± 7.00 | +1.74 | 7.35e-6 | 0.913 |
| `SDNN` supine (ms) | 40.16 ± 14.70 | 84.00 ± 16.05 | -2.91 | 2.28e-7 | 0.976 |
| `RMSSD` supine (ms) | 34.12 ± 23.32 | 79.55 ± 19.52 | -2.03 | 4.40e-6 | 0.923 |
| Sequence BRS supine (ms/mmHg) | 11.80 ± 6.35 | 27.97 ± 6.86 | -2.49 | 7.93e-7 | 0.954 |
| `OLS BRS` supine (ms/mmHg) | 7.00 ± 6.07 | 14.56 ± 4.28 | -1.34 | 6.12e-5 | 0.869 |
| `OLS BRS` standing (ms/mmHg) | 2.73 ± 2.25 | 6.43 ± 2.62 | -1.57 | 8.80e-5 | 0.861 |
