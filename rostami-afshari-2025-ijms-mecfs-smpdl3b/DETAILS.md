# Rostami-Afshari, Armstrong, Moreau et al. (2025, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from the PMC JATS XML (`PMC12470165`, `DOI 10.3390/ijms26188882`) and MDPI Supplementary Information PDF (`ijms-26-08882-s001.zip` -> `ijms-3802051-SI.pdf`). No individual-level participant data are deposited. Zero raw participant IDs and zero `< 5` cell counts are printed (the Table S1 control allergy denominator bug is reported strictly via denominators and percentages).

## 1. Author Disclosures vs. Independent Mathematical Audit

| Audit item | Paper (`PMC12470165`) statement or disclosure | Independent verification (`reproduce.py`) | Assessment |
|---|---|---|---|
| Table 5 lipid endophenotype FDRs & strata | Three plasma `SMPDL3B` strata (`<15`, `16–46`, `>=47` ng/mL) with printed FDR values | `5 / 6` middle-stratum FDRs exceed `1.0` (`1.013`–`2.463`); `50 / (FDR / p)` yields exact integers `5, 6, 20, 29, 30, 45` (unsorted, uncapped `p × 50 / rank`); non-monotonic FDRs in Low and High; undefined gaps `[15, 16)` and `(46, 47)`; back-calculated strata `~8–9`, `36`, `10`; null `X` vs `Y/X` rank correlation `-0.687` | Broken FDR calculation, tiny strata, and mechanical coupling |
| Table 2 kidney-clearance regression | `R² = 0.644`, `Adjusted R² = 0.6002`; Table 2 prints `F(6, 48) = 14.47`, Section 2.3 prints `F(6, 49) = 14.47` | Outcome (BSA-adjusted Cockcroft–Gault) regressed on its own inputs (`Creatinine`, `Age`, `Sex`; Monte Carlo linear `R² = 0.807`); exact `F` requires `df = (6, 48)` (`14.4719` vs `14.7734` at `df = 49`); `1,5-AG` 95% CI upper bound truncated to `0.0001 = B` (true `0.000193`) | Deterministic circularity, `df` mismatch, and truncated CI |
| NMR creatinine scale & sex-formula gap | Clearance `60.171 ± 1.85` vs `69.466 ± 5.07` (MWU `p = 0.035`); `SMPDL3B` ratio `2.641 ± 0.32` vs `4.552 ± 0.96` (`p = 0.021`); sex skew disclosed in Section 4.1 | NMR creatinine (`116` vs `110 µmol/L`, `p = 0.364`) is ~30%–50% above typical clinical enzymatic values; CG `-15.45%` female constant (`-18.6%` BSA-adjusted) + sex/age/BMI/Cr differences predict `58.1` vs `64.1` (`-9.4%` vs observed `-13.4%`); Welch `p = 0.101` (clearance) and `0.075` (ratio) | Uncalibrated creatinine & sex scaling explain most of the clearance gap |
| Tables 1, 3, 4, S1, and S2 checks | Discussion discloses cross-sectional design, modest subgroup power, lack of renal biopsy/imaging, and NSAID trend (`p = 0.112`) | Table 3 `0 / 18` BH-FDR (`min q = 0.0675`); Table 4 `7 / 8` Welch `p < 0.05` (`L-Kynurenine p = 0.111`), non-monotonic `adj p` (`L-Glutamine` `0.048` vs `L-Kynurenine` `0.047`); Table S2 duration means (`13` F, `14` M) give weighted `13.34` yr (`> 10.87`); Table S1 HC allergy prints `7.1%` (divided by `56` instead of `16`, true `25.0%`); BMI `25.0` vs `25.0` exact `p = 1.00` (printed `0.60`) | Multiple table arithmetic, denominator, and testing errors |

Verbatim author disclosures credited:
- Cross-sectional design & subgroup power (Section 3): *"First, the cross-sectional design precludes causal inference and limits our ability to determine the temporal onset of renal alterations. Second, although comprehensive, its size, particularly for subgroup analyses, may limit statistical power."*
- No direct tissue validation (Section 3): *"Third, while SMPDL3B levels were measured in plasma and urine, direct tissue-based validation (e.g., via renal biopsy or advanced imaging) was not feasible..."*
- NSAID trend (Section 3): *"Fourth, while NSAID use was not a statistically significant confounder in our sample (p = 0.112), the observed trend suggests that this factor warrants further investigation in larger, more powered studies."*
- Sex skew (Section 4.1): *"Although ME has a significant prevalence among females, both female and male participants were studied, which led to a skewed sample size (with more female patients)."*

## 2. Table 5 Forensic FDR Reconstruction & Exact Strata Checks

### 2A. Intermediate Stratum (`16–46 ng/mL`, back-calculated `n = 36`)

Dividing `50` by each row's printed `FDR / p` ratio recovers exact unsorted integers, demonstrating uncapped `p × 50 / rank`:

| Lipid | Printed `r` | Printed `p` | Printed `FDR` | `FDR > 1.0` | `50 / (FDR / p)` | Implied integer rank | Back-calculated `n` (t-approx `p`) |
|---|---:|---:|---:|:---:|---:|---:|---|
| `Cer(d18:1/24:1)` | `+0.003` | `0.985` | **`2.463`** | Yes | `20.00` | `20` | `36–42` (`0.986` at `n = 36`) |
| `LPC(P-18:1)` | `+0.089` | `0.608` | **`1.013`** | Yes | `30.01` | `30` | `36` (`0.606`) |
| `PC(P-34:2)` | `+0.079` | `0.647` | `0.719` | No | `44.99` | `45` | `36` (`0.647`) |
| `SM 40:2` | `-0.029` | `0.867` | **`1.495`** | Yes | `29.00` | `29` | `36` (`0.867`) |
| `SM 42:2` | `+0.218` | `0.201` | **`2.010`** | Yes | `5.00` | `5` | `36` (`0.202`) |
| `SM 44:3` | `+0.235` | `0.167` | **`1.392`** | Yes | `6.00` | `6` | `36` (`0.168`) |

### 2B. Low (`<15 ng/mL`) and High (`>=47 ng/mL`) Strata

- **Low (`<15 ng/mL`, back-calculated `n ~ 8–9`):** `LPC(P-18:1)` and `PC(P-34:2)` share identical `(r = 0.726, p = 0.035)` yet print different FDRs (`0.045` vs `0.043`); `SM 42:2` has a smaller `p = 0.023` yet a larger printed `FDR = 0.049` than `PC(P-34:2)` (`p = 0.035, FDR = 0.043`).
- **High (`>=47 ng/mL`, exact `n = 10`):** For `n = 10` without ties, Spearman's denominator is `n(n² - 1)/6 = 165`. Multiplying `165 × (1 - |r|)` across all six rows yields `[48.02, 37.95, 36.13, 46.04, 19.96, 48.02]` — six exact even integers `[48, 38, 36, 46, 20, 48]`. `Cer(d18:1/24:1)` and `SM 44:3` share identical `(r = -0.709, p = 0.027)` yet print different FDRs (`0.029` vs `0.027`).
- **Mechanical `X` vs `Y/X` coupling:** Under independent equal-CV lognormal variables (`n = 50,000` draw in `reproduce.py`), `Spearman(X, Y/X) = -0.687` (analytical equal-variance Gaussian log-scale limit `-1/sqrt(2) = -0.707`).

## 3. Table 2 Multiple Linear Regression Verification (`df = (6, 48)` vs `(6, 49)`)

- Exact overall `F` from `R² = 0.644` and `k = 6`: `F(6, 48) = 14.4719` (`adj R² = 0.5995`, matching Table 2's `F(6, 48) = 14.47`, `adj R² = 0.6002`), whereas `F(6, 49) = 14.7734` (contradicting Section 2.3 text's `F(6, 49) = 14.47`).
- Monte Carlo circularity test (`n = 10,000` synthetic adults matching Table 1/S2 distributions): linearly regressing BSA-adjusted Cockcroft–Gault clearance on `Creatinine + Age + Sex` alone yields `R² = 0.807` (`beta_Cr = -548.7`, `beta_Age = -0.679`, `beta_Sex = +12.49`).

| Table 2 Predictor | Printed `B` | Printed `SE` | Printed `t` | `p` (`df = 48`) | Partial `R²` | Exact 95% CI (`df = 48`) | Printed 95% CI |
|---|---:|---:|---:|---:|---:|---|---|
| Intercept | `110` | `10.05` | `+10.940` | `<0.0001` | `71.4%` | `[89.74, 130.15]` | `89.75 to 130.2` |
| Creatinine (mM) | `-328.6` | `63.62` | `-5.166` | `<0.0001` | `35.7%` | `[-456.58, -200.74]` | `-456.5 to -200.7` |
| Ratio SMPDL3B (U/P) | `1.087` | `0.513` | `+2.118` | `0.0394` | `8.5%` | `[0.0551, 2.118]` | `0.055 to 2.118` |
| `1,5-Anhydrosorbitol` | `0.0001` | `3.96e-5` | `+2.860` | `0.0063` | `14.6%` | `[3.364e-5, 0.000193]` | `3.364e-5 to 0.0001` *(truncated)* |
| Age | `-0.586` | `0.125` | `-4.693` | `<0.0001` | `31.5%` | `[-0.838, -0.335]` | `-0.837 to -0.335` |
| Illness duration | `0.161` | `0.097` | `+1.665` | `0.1024` | `5.5%` | `[-0.0335, 0.3565]` | `-0.033 to 0.355` |
| Sex | `4.456` | `2.717` | `+1.640` | `0.1075` | `5.3%` | `[-1.007, 9.919]` | `-1.006 to 9.919` |

## 4. Section 2.2, Table 3, Table 4, and Demographic Checks

### 4A. Section 2.2 Two-Sample Checks (`ME n = 56` vs `HC n = 16`)

| Metric | `ME` mean ± SEM | `HC` mean ± SEM | `SD_HC / SD_ME` | Student `p` | Welch `p` (`df`) | Printed MWU `p` |
|---|---|---|---:|---:|---:|---:|
| Plasma Creatinine (`mM`) | `0.116 ± 0.003` | `0.110 ± 0.010` | `1.78×` | `0.4388` | `0.5727` (`17.8`) | `0.364` |
| Urinary/Plasma `SMPDL3B` ratio | `2.641 ± 0.32` | `4.552 ± 0.96` | `1.60×` | `0.0174` | `0.0748` (`18.5`) | `0.021` |
| Estimated Renal Clearance (`mL/min/1.73 m²`) | `60.171 ± 1.85` | `69.466 ± 5.07` | `1.46×` | `0.0374` | `0.1011` (`19.2`) | `0.035` |

### 4B. Table 4 Plasma Metabolites (`ME n = 56` vs `HC n = 16`)

| Metabolite | Printed `t-Test p` | Recomputed Student `p` | Welch `p` | `SD_HC / SD_ME` | Printed `Adjusted p` | 8-row BH (`Welch`) |
|---|---:|---:|---:|---:|---:|---:|
| `Succinic acid` | `7.68e-6` | `7.67e-6` | `0.0036` | `2.03×` | `0.002` | `0.0143` |
| `Benzoic acid` | `0.001` | `5.51e-4` | `0.0142` | `1.72×` | `0.006` | `0.0303` |
| `Phenyllactic acid` | `0.001` | `6.11e-4` | `0.0366` | `2.65×` | `0.005` | `0.0520` |
| `1,5-Anhydrosorbitol` | `0.012` | `0.0116` | `0.0151` | `0.99×` | `0.035` | `0.0303` |
| `L-Tryptophan` | `0.032` | `0.0322` | `0.0455` | `1.06×` | `0.046` | `0.0520` |
| `L-Glutamine` | `0.035` | `0.0355` | `0.0438` | `1.01×` | `0.048` *(> Kyn)* | `0.0520` |
| `L-Kynurenine` | `0.042` | `0.0424` | **`0.1111`** | `1.48×` | `0.047` *(< Gln)* | `0.1111` |
| `Citrate` (NMR) | `0.0015` | `1.56e-5` | `0.0002` | `1.07×` | `0.045` *(mixed assay)* | `0.0014` |

### 4C. Table 3, Table 1/S1/S2, and Exact Power (`MDE80`, two-sided `alpha = 0.05`, 80% power)

- **Table 3 (`18` Spearman tests):** `10 / 18` nominal `p <= 0.05`, **`0 / 18`** pass BH-FDR `q < 0.05` (smallest `q = 0.0675`).
- **Table 1 vs Table S2 illness duration:** Table 1 prints `10.87 ± 1.9` yr (`n = 56`); Table S2 prints `13 ± 2.2` yr (`n = 37` F) and `14 ± 3.4` yr (`n = 19` M) -> exact weighted mean `13.34` yr (worst-case integer rounding minimum `12.84` yr).
- **Table 1 BMI:** `25.0 ± 0.7` vs `25.0 ± 1.1` prints `p = 0.60`; exact Student/Welch `p = 1.000` (worst-case 1-decimal rounding `p >= 0.946`).
- **Table S1 HC allergy denominator:** Dividing the control count by `56` gives `7.14%` (printed `7.1%`); dividing by the control denominator `16` gives `25.0%`.
- **Exact noncentral-t `MDE80`:** `ME (56)` vs `HC (16)`: `d = 0.805`; `ME_F (37)` vs `ME_M (19)`: `d = 0.805`; `HC_F (8)` vs `HC_M (8)`: `d = 1.507`; correlation `MDE80 |r|`: `n = 56` (`0.367`), `n = 16` (`0.651`), `n = 10` (`0.785`), `n = 9` (`0.816`).
