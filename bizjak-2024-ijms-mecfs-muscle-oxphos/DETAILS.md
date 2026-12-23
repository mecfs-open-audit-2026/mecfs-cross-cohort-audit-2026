# Bizjak, Steinacker et al. (2024, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every test below is recomputed live by `reproduce.py` directly from `PMC10855807` XML (`DOI 10.3390/ijms25031675`) and `Raw data_COME_IJMS.xlsx` (`COME_DATA_complete_IJMS` sheet: 15 CFS, 15 PCS, and 13 controls measured before the pandemic *"based on data from Buck et al. [40]"*; zero healthy EM controls). To protect participant privacy against back-solving small missing-data remainders, zero raw participant IDs, small-cell (`< 5`) sex or subgroup counts, raw `mean ± SD` pairs beside test statistics, exact sex-test or illness-duration p-values, or individual height endpoints are printed, and all OXPHOS and EM p/q-values are rounded to one significant digit.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC10855807`) statement or disclosure | Independent verification (`Raw data_COME_IJMS.xlsx`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Pre-pandemic controls & no EM controls | Section 4.1 notes controls *"based on data from Buck et al. [40]"* (*"a previous study of our working group"*); Strengths/Limitations explicitly notes pre-pandemic timing as a strength and zero EM healthy controls | Confirmed verbatim; earlier-period assay confounding remains open for PCS Complex I, and EM cannot separate which syndrome deviates from healthy muscle | Transparently disclosed; limits interpretation |
| PCS Complex I (`CA_I`) | Reported lower Complex I in PCS vs. earlier controls | `g = -1.30` (Student `p ≈ 0.004`, `BH q ≈ 0.02`, Holm-3 `p ≈ 0.01`); Age+Sex+BMI OLS `beta = -20.19, p ≈ 0.002, q ≈ 0.01`; `CA_I/CA_II p ≈ 0.0008`, `CA_I/CA_IV p ≈ 0.005` | Remains after our adjustments (controls measured in an earlier period) |
| ME/CFS OXPHOS & omnibus MANOVA | Results name PCS only for Complex I and note null omnibus MANOVA (`Wilks' Λ = 0.592, p < 0.081`); Discussion adds *"(although not statistically significant)"*; Abstract/Conclusions speak of both populations | `0 / 5` OXPHOS measures reach `p < 0.05` in CFS vs. CON (`CA_I g = -0.60, p ≈ 0.2`, Age+Sex+BMI `p ≈ 0.2, q ≈ 0.9`); unadjusted MANOVA `Wilks' Λ = 0.581, p ≈ 0.06`; adjusted `Λ = 0.534, p ≈ 0.06` | PCS-only vs. both-groups mismatch visible in the text; underpowered null for ME/CFS |
| EM BH-FDR, cristae labels & duration link | Results cites higher intermyofibrillar (`2.97 vs 1.69`) and subsarcolemmal (`2.70 vs 1.56`) cristae and subsarcolemmal size in PCS; suggests inactivity/duration drives CFS cristae loss | Unadjusted Welch BH-FDR: `2 / 22` (`CriSco_S_m q ≈ 0.01`, `CriSco_I_m q ≈ 0.02`); Age+Sex+BMI OLS BH-FDR: `0 / 22` (`min q ≈ 0.2`); printed labels are the reverse of the workbook's column names (`CriSco_I1..10` means `2.70 vs 1.56`, `CriSco_S1..10` means `2.97 vs 1.69`), if the suffixes mean what they appear to; time-since-diagnosis correlations not significant (`p > 0.3`) | Zero adjusted EM FDR hits, reversed labels & null duration link |
| Control sex, height & sample-size reporting | Methods & Table 1 list control sex split (controls with respiration data described separately from Methods); Table S2 footnote states EM sample counts | The workbook's control sex split differs from Methods and the table (`CON vs PCS` sex balance differs, `p < 0.05`); implausible height entries appear; OXPHOS data are missing for some controls; for EM, the analysed number is not the stated number | Multiple spreadsheet vs. text discrepancies |

Verbatim author disclosures credited:
- No EM controls (Strengths and Limitations): *"Due to the lack of an EM control group, the mean size and shape of CFS and PCS can only be compared between the respective syndromes."*
- Pre-pandemic timing (Strengths and Limitations): *"the OXPHOS samples of the control group that were measured before the pandemic onset give valuable insights…"*
- Prior-study control source (Section 4.1): *"Healthy age-matched unfit individuals (N = 13...) were used as control group based on data from Buck et al. [40]..."* (*"a previous study of our working group"*).
- Results & Discussion Complex I wording: Results — *"lower complex I activity of PCS compared to age-matched healthy controls. There was no difference in maximal coupled or uncoupled activity, or in complex II and complex IV activity between the groups"*; Discussion — *"Complex I activity was decreased in PCS and ME/CFS patients (although not statistically significant)"*; Abstract — *"Both CFS and PCS exhibit increased fatigue and impaired mitochondrial function"*; Conclusions — *"mitochondrial capacity is impaired in both populations"*.
- Null omnibus MANOVA (Results): *"However, a one-way MANOVA showed no significant difference between healthy controls, patients with CFS, and patients with PCS (X2 (10) = 16.71, p < 0.081; Wilk’s Λ = 0.592)."*
- Respirometry scope (Discussion): *"A general consideration that has to be taken into account is that only the oxygen consumption of mitochondria has been measured and, therefore, this cannot provide any information about the efficiency of the respiratory chain."*

## 2. Full 5-Measure OXPHOS Respirometry Matrix

Raw group `mean ± SD` pairs are omitted and all `p`- and `q`-values are rounded to one significant digit (`≈`) so analysed group sizes where data are missing for some controls cannot be back-solved.

| Contrast | Measure | Hedges' `g` | Student `p` (`BH q5`) | Welch `p` (`BH q5`) | Holm-3 `p` | Age+Sex+BMI `beta` (`p`, `BH q5`) |
|---|---|---:|---:|---:|---:|---:|
| **PCS vs. CON** | **`CA_I`** | **`-1.30`** | **`≈ 0.004`** (`≈ 0.02`) | **`≈ 0.009`** (`≈ 0.05`) | **`≈ 0.01`** | **`-20.19`** (**`≈ 0.002`**, **`≈ 0.01`**) |
| PCS vs. CON | `MA_uncoupled` | `-0.77` | `≈ 0.06` (`≈ 0.1`) | `≈ 0.04` (`≈ 0.09`) | `≈ 0.2` | `-21.13` (`≈ 0.07`, `≈ 0.2`) |
| PCS vs. CON | `MA_Coupled` | `-0.71` | `≈ 0.09` (`≈ 0.1`) | `≈ 0.06` (`≈ 0.09`) | `≈ 0.3` | `-17.30` (`≈ 0.1`, `≈ 0.2`) |
| PCS vs. CON | `CA_II` | `-0.23` | `≈ 0.6` (`≈ 0.7`) | `≈ 0.5` (`≈ 0.6`) | `≈ 1` | `-5.91` (`≈ 0.4`, `≈ 0.5`) |
| PCS vs. CON | `CA_IV` | `-0.16` | `≈ 0.7` (`≈ 0.7`) | `≈ 0.6` (`≈ 0.6`) | `≈ 1` | `-13.28` (`≈ 0.6`, `≈ 0.6`) |
| **CFS vs. CON** | `CA_I` | `-0.60` | `≈ 0.2` (`≈ 0.8`) | `≈ 0.1` (`≈ 0.7`) | `≈ 0.3` | `-8.26` (`≈ 0.2`, `≈ 0.9`) |
| CFS vs. CON | `MA_Coupled` | `-0.19` | `≈ 0.6` (`≈ 1`) | `≈ 0.6` (`≈ 1`) | `≈ 0.6` | `-3.03` (`≈ 0.7`, `≈ 0.9`) |
| CFS vs. CON | `MA_uncoupled` | `-0.11` | `≈ 0.8` (`≈ 1`) | `≈ 0.8` (`≈ 1`) | `≈ 0.8` | `-1.30` (`≈ 0.9`, `≈ 0.9`) |
| CFS vs. CON | `CA_II` | `+0.02` | `≈ 1` (`≈ 1`) | `≈ 1` (`≈ 1`) | `≈ 1` | `+2.27` (`≈ 0.7`, `≈ 0.9`) |
| CFS vs. CON | `CA_IV` | `-0.09` | `≈ 0.8` (`≈ 1`) | `≈ 0.8` (`≈ 1`) | `≈ 1` | `-5.92` (`≈ 0.7`, `≈ 0.9`) |
| **CFS vs. PCS** | `CA_I` | `+0.54` | `≈ 0.1` (`≈ 0.3`) | `≈ 0.1` (`≈ 0.3`) | `≈ 0.3` | `+14.52` (`≈ 0.02`, `≈ 0.1`) |

- Pooled 3-group Age+Sex+BMI OLS for `CA_I` (reference = `CON`): `PCS beta = -19.40` (`p ≈ 0.003`), `CFS beta = -8.36` (`p ≈ 0.1`). Pooled sex effect on `CA_I`: Welch `p ≈ 0.6`.
- Internal ratio means (no SDs printed): `CA_I / CA_II` (`CON = 1.111`, `CFS = 0.808` `p ≈ 0.1`, `PCS = 0.593` `p ≈ 0.0008`); `CA_I / CA_IV` (`CON = 0.311`, `CFS = 0.237` `p ≈ 0.1`, `PCS = 0.188` `p ≈ 0.005`).

## 3. Highlighted Electron Microscopy Metrics (22 Total, CFS vs. PCS, Zero Healthy Controls)

Raw group `mean ± SD` pairs are omitted and all `p`- and `q`-values are rounded to one significant digit (`≈`).

| Column | Description | Hedges' `g` (PCS vs. CFS) | Welch `p` (`BH q22`) | Age+Sex+BMI `p` (`BH q22`) |
|---|---|---:|---:|---:|
| `CriSco_S_m` | Cristae score, `_S` column (printed as intermyofibrillar in text) | `+1.51` | `≈ 0.0004` (`≈ 0.01`) | `≈ 0.008` (`≈ 0.2`) |
| `CriSco_I_m` | Cristae score, `_I` column (printed as subsarcolemmal in text) | `+1.34` | `≈ 0.002` (`≈ 0.02`) | `≈ 0.01` (`≈ 0.2`) |
| `Diameter_S_m` | Perimeter, subsarcolemmal | `+0.87` | `≈ 0.03` (`≈ 0.1`) | `≈ 0.1` (`≈ 0.3`) |
| `miD_S_m` | Feret diameter, subsarcolemmal | `+0.83` | `≈ 0.04` (`≈ 0.1`) | `≈ 0.06` (`≈ 0.3`) |
| `Vol_S_m` | Volume fraction, subsarcolemmal | `+0.83` | `≈ 0.04` (`≈ 0.1`) | `≈ 0.2` (`≈ 0.3`) |
| `Vol_Askel_Mus_G` | Mitochondrial volume % of muscle (total) | `+0.80` | `≈ 0.04` (`≈ 0.1`) | `≈ 0.08` (`≈ 0.3`) |
| `Vol_Askel_Mus_S` | Mitochondrial volume % of muscle (subsarcolemmal) | `+0.80` | `≈ 0.05` (`≈ 0.1`) | `≈ 0.2` (`≈ 0.3`) |
| `AreaMitoTotal_S_m` | Total area, subsarcolemmal | `+0.78` | `≈ 0.05` (`≈ 0.1`) | `≈ 0.2` (`≈ 0.3`) |

- Raw 10-image replicate mean verification (means only — no SDs, effect sizes, or p-values; printed labels are the reverse of the workbook's column names, if the suffixes mean what they appear to): `CriSco_I1..10` mean = `1.56` (CFS) vs `2.70` (PCS); `CriSco_S1..10` mean = `1.69` (CFS) vs `2.97` (PCS).
- Illness duration (`Time from diagnosis to biospsy`) Spearman correlations with `CriSco_I_m`, `CriSco_S_m`, and `CA_I`: all not significant (`p > 0.3`).
- Exact noncentral-t `MDE80` (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`) at published arm totals: `15 vs 13` nominal `d = 1.103 SD`, Bonferroni-5 `1.384 SD` (larger where data are missing); `15 vs 15` nominal `d = 1.060 SD`, Bonferroni-5 `1.327 SD`, Bonferroni-22 `1.552 SD`.
