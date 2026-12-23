# Saito, Shahbaz, Luo, Osman, Li, Elahi et al. (2024, *Front Immunol*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unstarred figure below is recomputed live by `reproduce.py` directly from `PMC10830702` XML (`DOI 10.3389/fimmu.2024.1341843`) and `DataSheet_2.xlsx` (2,075 peak pairs × 75 biological samples + 6 pooled QCs). Because `DataSheet_1.pdf` states no join key linking participant rows to `DataSheet_2.xlsx` sample columns, this audit does not attach person-level demographics, hospital stays, or sampling dates from `DataSheet_1.pdf`; all adjusted models control strictly for analytical Plate and Injection Order recorded directly in `DataSheet_2.xlsx`. Zero raw subject IDs or small-cell counts are printed. Cytokine, ATP, anti-CaSR, and symptom-correlation datasets (Figures 6–7) are not deposited and are not tested.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC10830702`) statement or disclosure | Independent verification (`DataSheet_2.xlsx`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Analytical precision, run balance & non-acute `PC1` | Text reports `2,584` detected metabolites; univariate tests run without FDR adjustment | `DataSheet_2.xlsx` has `2,075` peak pairs (`171` Tier-1); tight QC (`median CV = 6.62%` all / `4.98%` Tier-1) and balanced plate (`p = 1.000`) and injection order (`p = 0.992`), arguing against a run artefact without settling storage\*; non-acute `PC1` (`20.1%` var) is associated with Plate (`p = 2.10e-6`) and Injection Order (`rho = -0.357, p = 0.0052`), not group (`p = 0.403`); adjusting for both raises hit counts\* | Tight QC and balanced runs; adjusting for plate and order raises hit counts |
| Mainly pre-pandemic healthy controls (`HC`) | Results note once: *"HCs were HIV, HCV, and HB seronegative, and mainly recruited pre-COVID-19 pandemic"*; collection/storage sentence: *"Plasma samples were collected following centrifugation of fresh blood samples and kept frozen at -80 until use"*; no `HC` collection date or storage duration in article text | `R vs HC` yields more Tier-1 hits (`35/171`) than `LC vs HC` (`12`) or `LC vs R` (`12`; all-row counts `216 / 147 / 139` with log2 vs `105 / 102 / 108`\* without log); `HC` differs from all 3 other groups in the same direction in `46` rows vs `17` `R` / `6` `LC`\*, and `58%`\* of `R vs HC` recur in `LC vs HC`; `r = 0.865` Tier-1 (`97.1%` same sign) is partly built in by shared controls (median `r = 0.61`\* and `89%`\* same sign from sharing alone); `26/110` dipeptides pass FDR (`15` higher, `11` lower in `HC`\*, median `1.9×`\*, two reaching `7×`\*) | Healthy-control comparisons cannot be separated from mainly pre-pandemic recruitment |
| `Serine` & Results-vs-Discussion / sheet discrepancies | Abstract names no comparison group; Results list serine vs `HC` only (omitting it in `LC vs R`); one Discussion sentence says *"compared to both HCs and the R group"*; Discussion denies `LC vs R` taurine/glutathione/methionine changes stated in Results | Table does not show the stated serine difference vs `R` (`-0.218`, 95% CI `-0.52` to `+0.09`\*, `p = 0.153, q = 0.361`; Plate+Inj `p = 0.080, q = 0.284`), only vs `HC` (`p = 5.7e-4, q = 0.014`); `Taurine` (`No=43`) is nominal in `LC vs R` (`p = 0.030, q = 0.166`) and flat in `LC vs HC` (`p = 0.642`); Results text states opposite `R vs HC` direction to computed sheet values for all 3 of glutamine, glutamate, and thymine (left open); `Ornithine` absent from Tier-1 | One Discussion sentence on serine unsupported (Results already omit it there); text-vs-sheet direction conflict open |
| Putative Tier-2 `IDA` (`No=261`) / `5-OH-Ectoine` (`No=437`) co-movement | Article names no blood-collection tube or anticoagulant; authors disclose single-center cross-sectional design, Wuhan strain, unequal group sizes, female skew, and no lipidomics | `Aspartic Acid` (`No=231, RTErr = 23.6 s`) and `Sarcosine` (`No=562`) correlate `r = 0.59–0.97` with Tier-2 `IDA` and `5-Hydroxyectoine` (matched by mass and predicted RT only) within every group (`0.82–0.90` for aspartate with `IDA`, `0.59–0.73` for sarcosine in two groups); `LC` vs `Acute ICU` on `IDA` `p = 0.522`. Conditioning on `IDA` leaves `Aspartic Acid` not visible (`p = 0.175`) and reduces `Sarcosine` by `60%` (`p = 0.0014` remains), while `Xanthine` (`RTErr = 28.9 s`, Plate+Inj `q = 0.0495`) is unrelated (`r = -0.014` in `LC`). Specificity & injected-effect controls show conditioning cannot prove artefact vs real shared difference (see Section 4) | Sarcosine and xanthine remain altered in `LC vs R`; unrecorded handling difference possible, untested |

Verbatim author disclosures credited:
- Pre-pandemic recruitment & plasma freezing (Results `s2_1` & Methods): *"HCs were HIV, HCV, and HB seronegative, and mainly recruited pre-COVID-19 pandemic."* / *"Plasma samples were collected following centrifugation of fresh blood samples and kept frozen at -80 until use."*
- Tier-2 library definition (`DataSheet_2.xlsx`): *"Tier 2 library (Linked ID library) contains accurate mass and predicted retention time information."*
- Design & scope limitations (Discussion): *"This is a single-centered study, therefore, similar studies in larger cohorts of LC patients with ME/CFS are needed. ... This study was done on patients infected with the Wuhan strain of SARS-CoV-2... the limited representation of males with LC compared to females in our cohort prevented us from observing any significant differences. Moreover, we encountered difficulties in recruiting an equal number of study subjects for each group due to participants availability. ... Our metabolomic analyses did not include lipids..."*

## 2. Pairwise Differential Analysis & Healthy-Control Contrast Notes (`DataSheet_2.xlsx`)

| Contrast (`n1` vs `n2`) | All `2,075` `BH q < 0.05` (log2) | All `2,075` without log\* | Tier-1 (`171`) `BH q < 0.05` | Tier-1 `5-fold OOF LogReg AUROC` | Interpretation note |
|---|---:|---:|---:|---:|---|
| `R (15)` vs `HC (15)` | `216` | `105`\* | `35` | `0.800` | Mainly pre-pandemic `HC` recruitment cannot be separated from sample age, handling, or other group differences |
| `LC (30)` vs `HC (15)` | `147` | `102`\* | `12` | — | Shares `HC` group (`58%`\* of `R vs HC` hits recur; sharing alone induces median `r = 0.61`\* and `89%`\* same sign) |
| `LC (30)` vs `R (15)` | `139` | `108`\* | `12` | `0.913` (`PLS2 0.918`; 200-split median `0.93`\*) | Sarcosine and xanthine remain altered; `IDA`-filter classifier drop matches dropping top group-separating rows (Section 4) |

- **Three-compound Results-text vs computed-direction conflict (`R vs HC`):** Computed from `DataSheet_2.xlsx`: `Glutamine` (`No=108`) `+2.625 log2` (`6.2×` higher in `R`, Welch `p = 8.09e-4, q = 0.0070`); `Glutamic Acid` (`No=189`) `-0.622 log2` (`1.5×` lower in `R`, `p = 0.0113, q = 0.0523`); `Thymine` (`No=911`) `-2.103 log2` (`4.3×` lower in `R`, `p = 1.01e-6, q = 0.0002`). The article's Results text states the opposite direction for all three (glutamate and thymine *"increased"*, glutamine *"reduced in the plasma of R group"*); which is right is left open.
- **Dipeptides in `R vs HC`:** `26 / 110` Tier-1/2 dipeptides pass `BH q < 0.05` (`15` higher and `11` lower in `HC`\*, median `1.9`-fold\*, two reaching `7`-fold\*).
- **Group-specific direction across all four groups:** `HC` differs from all three other groups in the same direction in `46` rows, versus `17` for `R` and `6` for `LC`\*.

## 3. Headline & Candidate Tier-1 Metabolites (`LC`, `R`, `HC`)

| Metabolite (`No`, `RTErr`) | `LC vs R` `log2FC` (`p`, `q`) | `Plate + InjOrder` `b` (`p`, `q`) | `LC vs HC` `log2FC` (`p`, `q`) | `R vs HC` `log2FC` (`p`) |
|---|---|---|---|---|
| `Serine` (`169`, `5.2 s`) | `-0.218` (`0.153`, `0.361`; CI `-0.52` to `+0.09`\*) | `-0.203` (`0.0801`, `0.284`) | `-0.387` (`5.7e-4`, `0.0139`) | `-0.169` (`0.255`) |
| `Taurine` (`43`, `25.0 s`) | `-0.377` (`0.0298`, `0.166`) | `-0.365` (`0.00974`, `0.085`) | `-0.075` (`0.642`, `0.819`) | `+0.302` (`0.114`) |
| `Sarcosine` (`562`, `6.0 s`) | `-1.036` (`8.65e-9`, `1.48e-6`) | `-1.029` (`1.16e-12`, `1.98e-10`) | `-0.743` (`3.14e-5`, `0.00148`) | `+0.293` (`0.0832`) |
| `Aspartic Acid` (`231`, `23.6 s`) | `-0.915` (`2.03e-8`, `1.73e-6`) | `-0.910` (`4.74e-9`, `4.06e-7`) | `-0.777` (`1.50e-5`, `0.00129`) | `+0.138` (`0.376`) |
| `Isomer 1 of Aspartic Acid` (`195`, `0.3 s`) | `-0.035` (`0.848`, `0.929`) | `-0.030` (`0.855`, `0.949`) | `-0.556` (`0.0146`, `0.132`) | `-0.521` (`0.0390`) |
| `Xanthine` (`488`, `28.9 s`) | `+0.546` (`4.70e-4`, `0.0100`) | `+0.545` (`0.00235`, `0.0495`) | `+0.468` (`0.00191`, `0.0297`) | `-0.078` (`0.560`) |

## 4. Within-Cohort Putative Tier-2 `Iminodiacetic Acid` (`No=261`) / `5-Hydroxyectoine` (`No=437`) Co-Variation, Conditioning & Controls

Correlations range from `0.59` to `0.97` across all four cohorts (tight `0.82` to `0.90` for aspartic acid with `IDA`; moderate `0.59` to `0.73` for sarcosine in `LC` and `A`):

| Cohort (`n`) | `r(Sarcosine, IDA)` | `r(Sarcosine, 5-OH-Ectoine)` | `r(Aspartic Acid, IDA)` | `r(Xanthine, IDA)` |
|---|---:|---:|---:|---:|
| Healthy Controls `HC` (`15`) | `+0.946` | `+0.969` | `+0.824` | `+0.180` |
| Recovered `R` (`15`) | `+0.807` | `+0.820` | `+0.876` | `+0.404` |
| Long COVID `LC` (`30`) | `+0.731` | `+0.655` | `+0.898` | `-0.014` |
| Acute ICU `A` (`15`) | `+0.621` | `+0.585` | `+0.904` | `+0.294` |

- **Conditional OLS (`LC vs R`, `n = 45`) adjusting for putative Tier-2 `Iminodiacetic acid` (`No=261`):**
  - `Aspartic Acid` (`No=231`): unadjusted `-0.915` (`p = 6.31e-8`) -> adjusted `+0.144` (`p = 0.175`), `beta_IDA = +0.848` (`p = 4.34e-16, R² = 0.897`) — not visible after adjustment.
  - `Sarcosine` (`No=562`): unadjusted `-1.036` (`p = 8.97e-13`) -> adjusted `-0.412` (`p = 0.00142`), `beta_IDA = +0.499` (`p = 6.69e-8, R² = 0.851`) — reduced by `60%` but remains.
  - `Xanthine` (`No=488`): unadjusted `+0.546` (`p = 0.00198`) -> adjusted `+0.623` (`p = 0.0279`), `beta_IDA = +0.062` (`p = 0.724, R² = 0.204`) — unrelated to `IDA`.
- **Why conditioning cannot separate an artefact from a real shared difference:**
  - *Specificity:* No other of the `2,073` rows removes as much as `IDA` (`116%` of aspartate and `60%` of sarcosine, versus next best `88%` and `50%`\*).
  - *Injected-effect & reverse controls:* `IDA`'s standardized `LC vs R` difference is the second largest of `2,075` rows\*. Under shuffled labels with a real proportional effect injected into the metabolite and `IDA`, the same adjustment removes `79%` (`65%` to `93%`)\* of aspartate and `50%`\* of sarcosine. Reversing the regression (added after seeing results), adjusting `IDA` for sarcosine removes `84%`\* of `IDA`'s own difference, and adjusting for aspartate removes `69%`\* while `IDA`'s difference remains (`p = 0.0002`\*).
- **Clinic `LC` vs `Acute ICU` on `IDA`:** `log2FC = +0.098`, Welch `p = 0.522`.
- **5-fold OOF `LC vs R` LogReg AUROC sensitivity & control:** Single-split values in `reproduce.py`: all `171` Tier-1 = `0.913` -> excluding `14` features with `|r(IDA)| > 0.5` = `0.802` -> excluding `58` features with `|r(IDA)| > 0.3` = `0.682`. Across `200` splits, the medians are `0.93`, `0.83`, and `0.75`\* (`0.682` is a low draw). Because `39` of those `58` dropped features are among the `58` that best separate `LC` and `R`\*, dropping the top group-separating rows directly produces a similar drop (median `0.77`\* vs `0.74`\*, while dropping rows with little group difference leaves `0.93`\*; comparison sets chosen after seeing results).
- **Exact noncentral-t `MDE80` (`alpha = 0.05`, 80% power):** `LC (30)` vs `R (15)` nominal `d = 0.906` SD (`Bonferroni-171` `d = 1.528` SD); `R (15)` vs `HC (15)` nominal `d = 1.060` SD.

\*Figure from a separate independent re-derivation on the same public deposit; not printed by `reproduce.py`.
