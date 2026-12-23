# Saito, Shahbaz, Luo, Osman, Li, Elahi et al. (2024, *Front Immunol*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `PMC10830702` XML (`DOI 10.3389/fimmu.2024.1341843`) and `DataSheet_2.xlsx` (2,075 peak pairs × 75 biological samples + 6 pooled QCs). Because `DataSheet_1.pdf` states no join key linking participant rows to `DataSheet_2.xlsx` sample columns, this audit does not attach person-level demographics, hospital stays, or sampling dates from `DataSheet_1.pdf`; all adjusted models control strictly for analytical Plate and Injection Order recorded directly in `DataSheet_2.xlsx`. Zero raw subject IDs or small-cell counts are printed. Cytokine, ATP, anti-CaSR, and symptom-correlation datasets (Figures 6–7) are not deposited and are not tested.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC10830702`) statement or disclosure | Independent verification (`DataSheet_2.xlsx`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Analytical precision, run balance & non-acute `PC1` | Text reports `2,584` detected metabolites; univariate tests run without FDR adjustment | `DataSheet_2.xlsx` has `2,075` peak pairs (`171` Tier-1); tight QC (`median CV = 6.62%` all / `4.98%` Tier-1), balanced plate (`p = 1.000`) and injection order (`p = 0.992`), yet non-acute `PC1` (`20.1%` var) tracks Plate (`p = 2.10e-6`) and Injection Order (`rho = -0.357, p = 0.0052`), not disease (`p = 0.403`) | Strong QC precision, but technical variance leads `PC1` |
| Pre-pandemic `HC` storage & proteolysis confound | Results note once that `HC` were *"mainly recruited pre-COVID-19 pandemic"*; not mentioned in Limitations; `R vs HC` read as 12-month post-COVID effect | `R vs HC` yields **more** BH-FDR hits (`216/2,075` all, `35/171` Tier-1) than `LC vs HC` (`147/12`) or `LC vs R` (`139/12`); `R vs HC` and `LC vs HC` correlate `r = 0.779` all / `0.865` Tier-1 (`97.1%` same sign); `HC` shows `6.2×` `Glutamine` loss (`p = 8.09e-4`), `26/110` dipeptides `FDR < 0.05`, and `4.3×` `Thymine` excess (`p = 1.01e-6`) | Multi-year `-80 °C` storage degradation drives control contrasts |
| Headline `Serine` & text contradictions | Abstract/Discussion claim reduced `sarcosine` and `serine` in `LC` vs both `HC` and `R`; Discussion denies `LC vs R` taurine/glutathione/methionine changes reported in Results | `Serine` (`No=169`) is null in `LC vs R` (`log2FC = -0.218, p = 0.153, q = 0.361`; Plate+Inj `p = 0.080, q = 0.284`), significant only vs pre-pandemic `HC` (`p = 5.7e-4, q = 0.014`); `Taurine` (`No=43`) is nominal in `LC vs R` (`p = 0.030, q = 0.166`) and flat in `LC vs HC` (`p = 0.642`); `Thymine` is `4.3×` lower (not higher) in `R vs HC`; `Ornithine` absent from Tier-1 | `Serine` fails vs recovered controls; Results-vs-Discussion inversions |
| Unrecorded tube/handling factor (`IDA` & `5-OH-Ectoine`) | Methods omit blood-collection tube/anticoagulant; authors disclose single-center cross-sectional design, Wuhan strain, unequal group sizes, female skew, and no lipidomics | `Aspartic Acid` (`No=231, RTErr = 23.6 s`) and `Sarcosine` (`No=562`) correlate `r = 0.73–0.97` with Tier-2 `Iminodiacetic acid` (`No=261`) and `5-Hydroxyectoine` (`No=437`) within every cohort separately (`HC` alone `r = 0.946`, `0.969`, `0.824`; `175/2,075` features `|r| > 0.7` with `IDA` in `HC`); `LC` and `Acute ICU` match on `IDA` (`p = 0.522`); conditioning on `IDA` removes `Aspartic Acid` (`p = 0.175`, vs flat `0.3 s` `Isomer 1` `p = 0.848`) and cuts `Sarcosine` `60%`; orthogonal `Xanthine` (`r = -0.014` in `LC`, `RTErr = 28.9 s`, Plate+Inj `q = 0.0495`) stays open | Consistent with unrecorded collection-tube or sample-handling factor; exact cause undocumented |

Verbatim author disclosures credited:
- Pre-pandemic controls (Results `s2_1` only): *"HCs were HIV, HCV, and HB seronegative, and mainly recruited pre-COVID-19 pandemic."*
- Design & scope limitations (Discussion): *"This is a single-centered study, therefore, similar studies in larger cohorts of LC patients with ME/CFS are needed. ... This study was done on patients infected with the Wuhan strain of SARS-CoV-2... the limited representation of males with LC compared to females in our cohort prevented us from observing any significant differences. Moreover, we encountered difficulties in recruiting an equal number of study subjects for each group due to participants availability. ... Our metabolomic analyses did not include lipids..."*

## 2. Pairwise Differential Analysis & Storage Markers (`DataSheet_2.xlsx`)

| Contrast (`n1` vs `n2`) | All `2,075` `BH q < 0.05` | Tier-1 (`171`) `BH q < 0.05` | Tier-1 `5-fold OOF LogReg AUROC` | Primary driver |
|---|---:|---:|---:|---|
| `R (15)` vs `HC (15)` | **`216`** | **`35`** | `0.800` | Pre-pandemic `HC` storage & proteolysis |
| `LC (30)` vs `HC (15)` | `147` | `12` | — | Mixed `HC` storage + `IDA` cluster |
| `LC (30)` vs `R (15)` | `139` | `12` | `0.913` (`PLS2 0.918`) | Drops to `0.802` / `0.682` removing `IDA` correlates |

- Storage markers in `R vs HC`: `Glutamine` (`No=108`) `+2.625 log2` (`6.2×`, Welch `p = 8.09e-4, q = 0.0070`); `Glutamic Acid` (`No=189`) `-0.622 log2` (`1.5×`, `p = 0.0113, q = 0.0523`); `Thymine` (`No=911`) `-2.103 log2` (`4.3×` higher in `HC`, `p = 1.01e-6, q = 0.0002`); `26 / 110` Tier-1/2 dipeptides pass `BH q < 0.05`.

## 3. Headline & Candidate Tier-1 Metabolites (`LC`, `R`, `HC`)

| Metabolite (`No`, `RTErr`) | `LC vs R` `log2FC` (`p`, `q`) | `Plate + InjOrder` `b` (`p`, `q`) | `LC vs HC` `log2FC` (`p`, `q`) | `R vs HC` `log2FC` (`p`) |
|---|---|---|---|---|
| `Serine` (`169`, `5.2 s`) | `-0.218` (`0.153`, `0.361`) | `-0.203` (`0.0801`, `0.284`) | `-0.387` (`5.7e-4`, `0.0139`) | `-0.169` (`0.255`) |
| `Taurine` (`43`, `25.0 s`) | `-0.377` (`0.0298`, `0.166`) | `-0.365` (`0.00974`, `0.085`) | `-0.075` (`0.642`, `0.819`) | `+0.302` (`0.114`) |
| `Sarcosine` (`562`, `6.0 s`) | `-1.036` (`8.65e-9`, `1.48e-6`) | `-1.029` (`1.16e-12`, `1.98e-10`) | `-0.743` (`3.14e-5`, `0.00148`) | `+0.293` (`0.0832`) |
| `Aspartic Acid` (`231`, `23.6 s`) | `-0.915` (`2.03e-8`, `1.73e-6`) | `-0.910` (`4.74e-9`, `4.06e-7`) | `-0.777` (`1.50e-5`, `0.00129`) | `+0.138` (`0.376`) |
| `Isomer 1 of Aspartic Acid` (`195`, `0.3 s`) | `-0.035` (`0.848`, `0.929`) | `-0.030` (`0.855`, `0.949`) | `-0.556` (`0.0146`, `0.132`) | `-0.521` (`0.0390`) |
| `Xanthine` (`488`, `28.9 s`) | `+0.546` (`4.70e-4`, `0.0100`) | `+0.545` (`0.00235`, `0.0495`) | `+0.468` (`0.00191`, `0.0297`) | `-0.078` (`0.560`) |

## 4. Within-Cohort `Iminodiacetic Acid` (`No=261`) / `5-Hydroxyectoine` (`No=437`) Co-Variation & Conditioning

| Cohort (`n`) | `r(Sarcosine, IDA)` | `r(Sarcosine, 5-OH-Ectoine)` | `r(Aspartic Acid, IDA)` | `r(Xanthine, IDA)` |
|---|---:|---:|---:|---:|
| Healthy Controls `HC` (`15`) | **`+0.946`** | **`+0.969`** | **`+0.824`** | `+0.180` |
| Recovered `R` (`15`) | `+0.807` | `+0.820` | `+0.876` | `+0.404` |
| Long COVID `LC` (`30`) | `+0.731` | `+0.655` | `+0.898` | `-0.014` |
| Acute ICU `A` (`15`) | `+0.621` | `+0.585` | `+0.904` | `+0.294` |

- **Conditional OLS (`LC vs R`, `n = 45`) controlling for `Iminodiacetic acid` (`No=261`):**
  - `Aspartic Acid` (`No=231`): unadjusted `-0.915` (`p = 6.31e-8`) -> adjusted **`+0.144` (`p = 0.175`)**, `beta_IDA = +0.848` (`p = 4.34e-16, R² = 0.897`).
  - `Sarcosine` (`No=562`): unadjusted `-1.036` (`p = 8.97e-13`) -> adjusted **`-0.412` (`p = 0.00142`)**, `beta_IDA = +0.499` (`p = 6.69e-8, R² = 0.851`) — `60%` of the gap accounted for by `IDA`.
  - `Xanthine` (`No=488`): unadjusted `+0.546` (`p = 0.00198`) -> adjusted **`+0.623` (`p = 0.0279`)**, `beta_IDA = +0.062` (`p = 0.724, R² = 0.204`) — orthogonal to `IDA`.
- **Clinic `LC` vs `Acute ICU` on `IDA`:** `log2FC = +0.098`, Welch `p = 0.522` (indistinguishable).
- **5-fold OOF `LC vs R` LogReg AUROC:** All `171` Tier-1 = `0.913` -> excluding `14` features with `|r(IDA)| > 0.5` = `0.802` -> excluding `58` features with `|r(IDA)| > 0.3` = `0.682`.
- **Exact noncentral-t `MDE80` (`alpha = 0.05`, 80% power):** `LC (30)` vs `R (15)` nominal `d = 0.906` SD (`Bonferroni-171` `d = 1.528` SD); `R (15)` vs `HC (15)` nominal `d = 1.060` SD.
