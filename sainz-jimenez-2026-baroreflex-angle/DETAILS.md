# Sáinz-Jiménez et al. (2026, Long COVID Baroreflex Angle) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed directly by `reproduce.py` from `OSF:hb6mn` (`PMC13410891`). Zero folder names, filenames, individual subject rows, or small (`n < 5`) clinical sub-cells are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13410891`) discloses | Independent verification on `OSF:hb6mn` | Assessment |
|---|---|---|---|
| Public raw recordings & formula | Releases 52 subject folders on `OSF:hb6mn`; defines `θ` via 95% confidence ellipse `cot(2θ) = (A* - C*)/B*` with `y* = ΔIBI / 10` | 50 of 52 folders have paired supine and standing sequence CSVs (14 controls, 36 paired patients). Conic formula equals leading PCA eigenvector angle of `Cov(ΔSBP, ΔIBI/10)` to `1.28e-13°` and reproduces Table 1 controls (`77.28°` vs `76.71°`), `MP θ < 40` (`19.17°` vs `19.81°`), and HRV `ρ` (`0.921`, `0.849`, `0.834`). | Exact formula & Table 1 match confirmed |
| Variance-ratio dominance (`γ`) | Presents `θ` as a baroreflex coupling sensitivity angle | `cot(2θ) = [Var(ΔSBP) - Var(ΔIBI/10)] / [2·Cov] = 0 ⇔ γ = 1`, independent of covariance. Median `\|2·Cov\| / \|Var(y*) - Var(x)\|` is `0.765` supine (`34/50 < 1.0`, `18/50 < 0.5`) and `1.143` standing (`23/50 < 1.0`). Zero-covariance `γ` tracks `θ` (`ρ = 0.9575` sup, `0.9675` ortho), matches `50/50` sup `< 40°` and `< 45°`, and beats `θ` on standing AUC (`0.921` vs `0.901`). | `θ` tracks marginal spread ratio rather than coupling |
| Decoupling stress tests | Validated `θ` against Sequence BRS (`ρ > 0.7`) without testing decoupled time series | Under 50 random circular shifts (`>= 30` beats), `θ` keeps `50/50` supine and `48/50` standing `< 40°` (standing AUC `0.897`; half-shift `0.913` vs `0.901` obs), and under 50 `ΔIBI` shuffles keeps `50/50` supine and `47/50` standing (standing AUC `0.902`), while OLS BRS (`9.12 -> -0.01`, AUC `0.869 -> 0.500`), `r` (`0.51 -> 0.00`), and BEI (`0.55 -> 0.25`) collapse. Un-normalized Sequence BRS slope also retains `ρ = 0.946` under circular shift. | True coupling metrics collapse; `θ` persists |
| Bimodal `40.65°` subgroup split | Reports bimodal supine `θ` distribution intersecting at `40.651°` to split patients | In `n = 36` paired patients, `log(γ)` is consistent with unimodal log-normal (`Shapiro-Wilk W = 0.9730, p = 0.5118`), whereas `θ` is skewed (`W = 0.9185, p = 0.0114`; `14` `< 40°`, `22` `>= 40°`). Peak Jacobian `\|dθ/d(log γ)\| = 53.9°/unit` at `γ = 1` (`45°`) mechanically depletes the middle range. | Nonlinear eigenvector phase-transition artifact |
| Unshifted coupling & raw physiology | Notes in *Future directions* that larger cohorts are needed to test age, sex, and severity; no main-text demographic matching table (minor ethics code discrepancy: `INF-4452 23-24-1` in Methods vs `NER-4340 22-24-1` in Ethics Statement) | Unshifted supine `r(ΔSBP, ΔIBI)` is identical (`0.50` vs `0.53`, `MW p = 0.991, AUC = 0.498`); lag-1 `r` also null (`p = 0.133`). Large raw gaps exist in resting HR (`d = +1.74`), `SDNN` (`-2.91`), `RMSSD` (`-2.03`), Sequence BRS (`-2.49`), and OLS BRS (`AUC 0.869 / 0.861`; `MDE80 d = 0.901`). All `14/14` control CSVs vs `0/36` paired patient CSVs use 2-col seconds format (`9/14` at `5–10 ms` vs patient median `1.0 ms`; cause not recorded). | Genuine HR/HRV/OLS-BRS gap in files, confounded by unadjusted demographics and format split |

## 2. Table 1 Reproduction from `OSF:hb6mn` (`n = 50` Paired Recordings)

| Group / Metric | Recomputed from `OSF:hb6mn` | Published Table 1 (`PMC13410891`) |
|---|---:|---:|
| Controls (`n = 14`) — `θ` supine (°) | 77.28 ± 4.26 | 76.71 ± 4.66 |
| Controls (`n = 14`) — `θ` standing (°) | 55.75 ± 12.44 | 57.32 ± 11.68 |
| Controls (`n = 14`) — SBP supine (mmHg) | 101.3 ± 10.7 | 102.0 ± 11.2 |
| Controls (`n = 14`) — HR supine (bpm) | 58.4 ± 7.0 | 57.6 ± 6.7 |
| Controls (`n = 14`) — `RMSSD` supine (ms) | 79.5 ± 19.5 | 77.4 ± 20.3 |
| Controls (`n = 14`) — `SD2/SD1` standing | 3.13 ± 0.65 | 3.13 ± 0.85 |
| Paired patients (`n = 36`) — `θ` supine (°) | 47.50 ± 25.28 | 51.09 ± 26.43 *(n = 38)* |
| `MP-S` (`n = 13` paired; pub 16) — `θ` sup / ortho (°) | 62.89 ± 11.89 / 42.74 | 62.91 ± 11.54 / 40.92 |
| `MP Δθ >= 40` (`n = 9` paired; pub 8) — `θ` sup / ortho (°) | 69.36 ± 5.37 / 18.33 | 73.66 ± 15.33 / 14.49 |
| `MP θ <= 40` (`n = 14` paired; pub 14) — `θ` sup / ortho (°) | 19.17 ± 11.87 / 10.84 | 19.81 ± 12.11 / 10.38 |
| Cross-cohort `ρ(θ_sup, RMSSD / pNN50 / SDNN)` | 0.921 / 0.849 / 0.834 | 0.90 / 0.85 / 0.83 |

## 3. Beat-to-Beat Decoupling Stress Tests (`n = 50` Paired Recordings)

| Metric | Observed mean (AUC) | 50 random circular shifts (`>= 30` beats): mean (AUC, `ρ` vs obs) | 50 random `ΔIBI` shuffles (exact marginal SD): mean (AUC, `ρ` vs obs) |
|---|---:|---:|---:|
| `PCA θ` supine (°) | 55.84 (0.929) | 63.74 (0.831, +0.826) | 63.95 (0.813, +0.815) |
| `PCA θ` standing (°) | 33.06 (0.901) | 33.61 (0.897, +0.885) | 30.46 (0.902, +0.887) |
| `OLS BRS` supine (ms/mmHg) | 9.12 (0.869) | -0.014 (0.500, -0.011) | -0.029 (0.467, -0.018) |
| `OLS BRS` standing (ms/mmHg) | 3.77 (0.861) | +0.009 (0.497, -0.019) | +0.003 (0.490, -0.019) |
| Lag-0 `r(ΔSBP, ΔIBI)` supine | +0.510 (0.498) | 0.000 (0.498, -0.008) | -0.001 (0.469, +0.044) |
| Lag-0 `r(ΔSBP, ΔIBI)` standing | +0.416 (0.677) | +0.001 (0.497, -0.014) | +0.001 (0.491, -0.010) |
| `BEI` supine | 0.550 (0.583) | 0.245 (0.605, +0.494) | — |
| `BEI` standing | 0.544 (0.714) | 0.299 (0.670, +0.571) | — |
| Sequence BRS supine slope | 16.33 (0.954) | 16.60 (0.927, +0.946) | — |
| `< 40°` agreement (supine / standing) | Reference | **50/50 (100.0%) / 48/50 (95.9%)** | **50/50 (100.0%) / 47/50 (93.3%)** |

Deterministic half-window circular shift (`IBI`): supine `< 40°` agreement `50/50` (`ρ = 0.794`, AUC `0.841` vs `0.929` obs); standing `< 40°` agreement `48/50` (`ρ = 0.902`, AUC `0.913` vs `0.901` obs).

## 4. Unshifted Coupling & Raw Physiological Differences (`n = 36` Paired Patients vs `n = 14` Controls)

Two-sample 80% statistical power (`α = 0.05`, two-sided) at `n = 36` vs `14` is `Cohen's d = 0.901`.

| Metric | Patients mean ± SD (`n = 36`) | Controls mean ± SD (`n = 14`) | Cohen's d | Mann-Whitney U p | AUROC |
|---|---:|---:|---:|---:|---:|
| Lag-0 `r(ΔSBP, ΔIBI)` supine | +0.50 ± 0.24 | +0.53 ± 0.12 | -0.16 | 0.991 | 0.498 |
| Lag-1 `r(ΔSBP, ΔIBI)` supine | +0.13 ± 0.30 | -0.01 ± 0.31 | +0.46 | 0.133 | 0.639 |
| Resting HR supine (bpm) | 73.30 ± 9.08 | 58.41 ± 7.00 | +1.74 | 7.35e-6 | 0.913 |
| `SDNN` supine (ms) | 40.16 ± 14.70 | 84.00 ± 16.05 | -2.91 | 2.28e-7 | 0.976 |
| `RMSSD` supine (ms) | 34.12 ± 23.32 | 79.55 ± 19.52 | -2.03 | 4.40e-6 | 0.923 |
| Sequence BRS supine (ms/mmHg) | 11.80 ± 6.35 | 27.97 ± 6.86 | -2.49 | 7.93e-7 | 0.954 |
| `OLS BRS` supine (ms/mmHg) | 7.00 ± 6.07 | 14.56 ± 4.28 | -1.34 | 6.12e-5 | 0.869 |
| `OLS BRS` standing (ms/mmHg) | 2.73 ± 2.25 | 6.43 ± 2.62 | -1.57 | 8.80e-5 | 0.861 |
