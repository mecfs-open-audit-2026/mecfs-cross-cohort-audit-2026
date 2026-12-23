# Azcue et al. (2026, *Scientific Reports*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13334049` JATS XML (`DOI 10.1038/s41598-026-49131-9`) and `MOESM1` (`41598_2026_49131_MOESM1_ESM.docx`). No individual-level participant data are publicly deposited. Zero sex counts with complements below five, healthy-control `β1R` counts below five, small missingness counts below five, implied single-participant `E/I` outlier values, or email addresses are printed.

## 1. Benjamini–Hochberg FDR & Skew Audit Across All 7 Continuous Autoantibodies (`df = 2, 186`)

| Autoantibody | PCC Mean (SD) (`n = 96`) | ME/CFS Mean (SD) (`n = 59`) | HCs Mean (SD) (`n = 36`) | Printed ANCOVA `F` | Exact `p(2, 186)` | BH-FDR `q` (m = 7) | Max CV (`SD/Mean`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `M1R` | 5.32 (2.90) | 5.26 (2.94) | 5.91 (2.87) | 1.20 | 0.3035 | 0.4249 | 55.9% |
| `M2R` | 6.42 (5.14) | 6.89 (6.95) | 7.56 (2.74) | 1.35 | 0.2618 | 0.4249 | 100.9% |
| `M3R` | 11.70 (26.53) | 9.28 (8.77)* | 11.75 (17.69)* | 0.03 | 0.9705 | 0.9705 | 226.8% |
| `M4R` | 9.87 (11.04) | 9.28 (8.77)* | 11.75 (17.69)* | 2.52 | 0.0832 | 0.2912 | 150.6% |
| `α1R` | 8.32 (6.22) | 12.35 (24.88) | 8.67 (7.23) | 1.29 | 0.2777 | 0.4249 | 201.5% |
| `β1R` | 10.84 (12.21) | 9.93 (10.70) | 11.11 (10.09) | 0.18 | 0.8354 | 0.9705 | 112.6% |
| `β2R` | 11.35 (11.94) | 22.92 (43.62) | 9.57 (8.52) | 3.15* | 0.0451 | 0.2912 | 190.3% |

*ME/CFS and HC cells are digit-for-digit identical across `M3R` and `M4R` despite `F = 0.03` versus `2.52`.

- **`β2R` variance ratio and post-hoc column shift:** The ME/CFS-to-HC variance ratio is `(43.62 / 8.52)^2 = 26.21×`, strongly violating ANCOVA homoscedasticity. Table 1 prints `β2R` post-hoc p-values as `PCC vs HCs = 0.031`, `ME/CFS vs HCs = 0.033`, and `PCC vs ME/CFS = (blank)`. Directly comparing printed means gives `PCC vs HCs` difference `+1.78` (unadjusted LSD `p = 0.7258`, Welch `p = 0.3441`), `ME/CFS vs HCs` difference `+13.35` (LSD `p = 0.0159`, Welch `p = 0.0259`), and `ME/CFS vs PCC` difference `+11.57` (LSD `p = 0.0076`, Welch `p = 0.0507`), matching prose stating ME/CFS exceeded both PCC and HCs and indicating a one-column leftward shift in Table 1.

## 2. CellTrend "Pathological" Cutoff Positivity Audit

| Antibody | PCC (`n = 96`) | ME/CFS (`n = 59`) | HCs (`n = 36`) | Exact binary `χ²(2)`, `p` | Audit note |
|---|---:|---:|---:|---:|---|
| `M4R` | 21.9% (21/96) | 18.6% (11/59) | **58.3% (21/36)** | `20.89`, `2.91e-5` | Matches printed `χ² = 20.89`, `p <= 0.001` (PCC vs HC `16.04`, ME/CFS vs HC `15.77`), but **inverted**: HCs are ~3× higher than patients; direction omitted from Abstract |
| `α1R` | 56.3% (54/96) | 55.9% (33/59) | **58.3% (21/36)** | `0.06`, `0.9708` | Majority of healthy controls classify as "pathological" |
| `M3R` | 19.8% (19/96) | 18.6% (11/59) | 16.7% (6/36) | `0.17`, `0.9187` | Binary positivity is null; printed `χ² = 12.48, p = 0.014` matches `df = 4` (`p = 0.0141`, 3×3 including unreported borderline counts) |
| `β2R` | 21.5% | 27.5% | 13.9% | — | `21.5%` and `27.5%` cannot equal exact integers over `96` or `59`, indicating undisclosed per-assay missingness |

*(Healthy-control `β1R` pathological positivity is omitted here because the corresponding count is below five.)*

## 3. Additional Table 1 Discrepancies & Outlier Check

- **Supine vs Tilt copied `F`-values:** Table 1 prints `sBP F = 0.05`, `dBP F = 0.16`, and `HR F = 13.26***` identically in both the Supine and Mean values (Tilt) blocks despite completely different means and SDs (unadjusted one-way `F` for HR changes from `8.32` Supine to `11.40` Tilt, and `PCC vs ME/CFS` changes from `<= 0.001` to `0.039`).
- **Mathematically impossible significance stars:** `Visual memory` prints `F = 1.94***`, whose exact `p(2, 185)` is `0.1466` (even at `df2 = ∞`, `p = 0.1437`). `Visuoconstructive ability` prints `F = 2.47*`, whose exact `p(2, 185)` is `0.0874`.
- **Other Table 1 post-hoc anomalies:** `Visuospatial perception` (`F = 7.86***`) leaves all three post-hoc cells blank; `BRS mean` (`F = 2.39, p = 0.0944`) and `ΔsBP phase II late` (`F = 2.30, p = 0.1031`) print post-hocs `0.040` and `0.049` despite null omnibus F-tests; `General cognition` (`-0.18` vs `-0.21`) and `Verbal fluency` (`-0.22` vs `-0.24`) print `PCC vs ME/CFS <= 0.001` despite near-identical group means.
- **Uncleaned control `E/I ratio` outlier:** Table 1 prints `E/I ratio` as `1.27 (0.13)` in PCC and `1.26 (0.14)` in ME/CFS versus `3.64 (13.80)` in HCs — an SD more than 100 times larger than either patient group, indicating an uncleaned extreme outlier in the control data.

## 4. Subgroup Regressions (`df2 = 186`) & Undisclosed Missingness

Results prints residual `df2 = 186` (the full-cohort 3-group ANCOVA residual df, `191 - 3 - 2 = 186`) nine times on within-subgroup stepwise regressions (`n = 96, 59, 36`). Back-solving `df2 = F · k · (1 - R²) / R²` reproduces the printed p-values closely — indicating that SPSS computed regressions on smaller missingness-depleted subgroups while `df2 = 186` was copied into the text:

| Subgroup model | Printed `F`, `R²`, `p` | Back-solved `p` from `(R², k, F)` | Implied missingness |
|---|---:|---:|---:|
| PCC `β2R` vs `COMPASS-31` correlation | `r = 0.27, p = 0.048` (`p = 0.0078` at `n = 96`) | Matches about half the PCC subgroup | ~44% of PCC (`n = 96`) |
| PCC BRS (`M4R` + age, `k = 2`) | `F_{2,186} = 5.31, R² = 0.152, p = 0.008` | `0.0076` | ~35% of PCC |
| PCC HFnu-RRI (`M4R` + sex, `k = 2`) | `F_{2,186} = 8.21, R² = 0.218, p = 0.001` | `0.0007` | ~36% of PCC |
| PCC LF-dBP (`M4R`, `k = 1`) | `F_{2,186} = 25.67, R² = 0.300, p = 0.001` | `< 0.0001` | ~36% of PCC |
| ME/CFS `ΔHR` (`M1R` + `β1R`, `k = 2`) | `F_{4,186} = 7.36, R² = 0.308, p = 0.002` | `0.0023` | ~39% of ME/CFS (`n = 59`) |
| ME/CFS Visuospatial (`β2R`, `k = 1`) | `F_{2,186} = 6.74, R² = 0.133, p = 0.013` | `0.0128` | ~22% of ME/CFS |

## 5. Author Disclosures & Exact Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC13334049`):** Exploratory design with no a priori sample size calculation and *"no correction for multiple comparisons"*; ELISA binding does *"not directly assess functional receptor activity"*; PCA showed *"no clear separation between PCC, ME/CFS, and HCs"*; *"absolute differences in AAb titers between groups were modest, and substantial overlap was observed"*; *"medication use was not systematically controlled for"*.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, exact noncentral-t, rounded to 1 decimal):** ME/CFS (`59`) vs HCs (`36`) `MDE80 ≈ 0.6 SD`; PCC (`96`) vs HCs (`36`) `≈ 0.6 SD`.
