# Baraniuk, Barnden et al. (2024, *Sci Rep*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC11538523` XML (`DOI 10.1038/s41598-024-75651-3`) and Springer `41598_2024_75651_MOESM1_ESM.xlsx` (15,354 trials across 135 participants). No small counts or range ends are printed.

## 1. Exact GLM Reproduction & Cluster-Corrected (DEFF) Group Contrasts

Fitting the authors' SPSS univariate GLM (`Rt ~ C(Group) * C(prestimulus) * C(Stimulus) + Time`) reproduces SOM Table S1 residual df = 15,326 and MSE = 0.4537 (printed 0.454), and SOM Table S2 estimated marginal means (HC = 1.368 s, ME = 1.595 s, LC = 1.680 s). Using exact group trial averages (HC = 107.8, ME = 116.3, LC = 117.4, overall m = 113.7 trials/subject), component-wise design effects `DEFF_g = 1 + (m_g - 1) * ICC` and participant-level degrees of freedom `df_subj = N_1 + N_2 - 2` give:

| Contrast | EMM diff (s) | Naive SE (s) | Naive p | `df_subj` | p at `ICC = 0.20` (`DEFF ~ 23.5×`) | p at `ICC = 0.35` (`DEFF ~ 40.5×`) | p at `ICC = 0.50` (`DEFF ~ 57.4×`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `LC - ME` | +0.085 | 0.016 | 2.37e-7 (pub 6.9e-7) | 90 | 0.296 (NS) | 0.425 (NS) | 0.503 (NS) |
| `ME - HC` | +0.227 | 0.012 | 3.40e-73 | 114 | 0.00024 | 0.00452 | 0.0165 |
| `LC - HC` | +0.313 | 0.018 | 3.87e-68 | 60 | 0.00064 | 0.00787 | 0.0244 |

## 2. Practice-Slope Contrasts (Table 2 `df = 8` Check & DEFF Correction)

- **Table 2 p-value provenance:** Fitting `log10(Rt) ~ log10(Time)` separately within each of the 9 `prestimulus × Stimulus` pairings and running a paired t-test across the 9 pairings (df = 8, treating trial-type cells rather than people as independent replicates) reproduces Table 2 closely: `LC vs ME` t = 6.40, p = 0.00021 (printed 0.00020); `LC vs HC` t = 3.37, p = 0.0097 (printed 0.010).
- **Cluster-adjusted power-curve slopes (`log10(Rt) ~ log10(Time)`):**

| Contrast | Slope diff | Naive p | p (`ICC = 0.05`) | p (`ICC = 0.10`) | p (`ICC = 0.20`) | p (`ICC = 0.35`) |
|---|---:|---:|---:|---:|---:|---:|
| `LC - ME` | -0.0518 | 4.00e-7 | 0.055 | 0.157 | 0.305 | 0.434 |
| `LC - HC` | -0.0455 | 1.27e-5 | 0.096 | 0.219 | 0.373 | 0.496 |
| `ME - HC` | +0.0064 | 0.416 | 0.751 | 0.816 | 0.866 | 0.898 |

## 3. Bin-by-Bin Reverse-Stroop Confounding Audit (`Incongruent - Congruent`)

Across all 15,354 trials, `Incongruent (I)` trials occurred +20.7 seconds later than `Congruent (C)` trials (p = 1.91e-5) due to a quasi-fixed stimulus presentation schedule. Adjusting overall `I - C` for the nonlinear practice curve (`logTime + Time + Time^2 + Time^3 + Group`) shifts the effect from -0.0394 s (p = 0.0052) to -0.0216 s (naive p = 0.114) even before cluster correction (with prestimulus: -0.0218 s, naive p = 0.105).

| Bin | `Time(I - C)` (s) | Time shift p | `pre = 'i'` in C vs I | Raw `I - C` (s, p) | Adjusted `I - C` (s, p)\* |
|---:|---:|---:|---|---:|---:|
| 1 | +14.1 | 2.13e-11 | 46.3% vs 29.2% | -0.110 (0.0045) | -0.004 (0.919) |
| 2 | +13.4 | 1.24e-12 | 12.2% vs 37.0% | +0.233 (1.96e-12) | +0.153 (2.71e-5) |
| 3 | +12.7 | 6.58e-12 | 37.1% vs 38.7% | -0.129 (0.00035) | -0.149 (4.07e-5) |
| 4 | +1.6 | 0.417 | 28.8% vs 35.0% | -0.104 (0.00081) | -0.110 (0.00047) |
| 5 | +5.9 | 0.00137 | 42.3% vs 28.3% | -0.081 (0.0128) | -0.050 (0.129) |
| 6 | +4.9 | 0.0373 | 25.7% vs 24.8% | +0.015 (0.650) | -0.001 (0.986) |

\*Within-bin regression `Rt ~ is_I + Time + logTime + C(prestimulus) + C(Group)` (naive unclustered p-values).

## 4. Cohort Pooling, Age Imbalance & Statistical Power (`MDE80`)

- **Protocol pooling:** 2016 cohort (27 HC, 18 ME ICC, 24 ME Fukuda; 0 LC) completed one continuous 900-second run (120 stimuli); 2023 cohort (16 HC, 31 ME ICC, 19 LC) completed two 450-second runs (55 stimuli each) separated by a 90-second rest break. Consequently, 21.1% of LC trials fall in Bin 6 versus 16.1% HC and 15.8% ME (mean Time 450.2 s LC vs 426.6 s HC and 424.7 s ME).
- **Unadjusted age gaps:** Pooled ages are HC 41.5 ± 13.3 yr, ME 45.3 ± 11.3 yr, LC 47.9 ± 13.3 yr. Within the 2023 wave, LC is +9.0 years older than 2023 HC (47.9 ± 13.3 vs 38.9 ± 12.6 yr, Welch t = 2.05, p = 0.0483).
- **Fast-trial sensitivity:** 18 of 15,354 trials (0.12%) are faster than 0.3 seconds; excluding them leaves model MSE (0.4537 vs 0.4534) and group means virtually unchanged.
- **Exact subject-level power (`MDE80`, two-sided alpha = 0.05, 80% power):** `LC vs ME` (19 vs 73) = 0.73 SD; `ME vs HC` (73 vs 43) = 0.54 SD; `LC vs HC` (19 vs 43) = 0.78 SD.
