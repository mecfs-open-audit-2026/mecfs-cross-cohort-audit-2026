# Bizjak, Steinacker et al. (2024, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every test below is recomputed live by `reproduce.py` directly from `PMC10855807` XML (`DOI 10.3390/ijms25031675`) and `Raw data_COME_IJMS.xlsx` (`COME_DATA_complete_IJMS` sheet: 15 CFS, 15 PCS, and 13 pre-pandemic historical controls; zero healthy EM controls). Zero raw participant IDs, small-cell (`< 5`) sex or subset counts, subtraction-recoverable subset remainders, or individual height endpoints are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | Paper (`PMC10855807`) statement or disclosure | Independent verification (`Raw data_COME_IJMS.xlsx`, `reproduce.py`) | Assessment |
|---|---|---|---|
| Pre-pandemic controls & no EM controls | Section 4.1 & Strengths/Limitations explicitly disclose historical `Buck et al.` controls and zero EM healthy controls | Confirmed verbatim; historical era confounding remains open for PCS Complex I, and EM cannot separate which syndrome deviates from healthy muscle | Transparently disclosed; limits interpretation |
| PCS Complex I (`CA_I`) | Reported lower Complex I in PCS vs. historical controls | `15.86 ± 10.87` vs `31.77 ± 13.41` (`g = -1.30`, Student `p = 0.0043`, `BH q = 0.0215`, Holm-3 `p = 0.0129`); Age+Sex+BMI OLS `beta = -20.19, p = 0.0025, q = 0.0125`; `CA_I/CA_II p = 0.0008`, `CA_I/CA_IV p = 0.0048` | Holds up & strengthens under adjustment |
| ME/CFS OXPHOS & omnibus MANOVA | Results notes null omnibus MANOVA (`Wilks' Λ = 0.592, p < 0.081`), yet Abstract/Discussion/Conclusions claim impaired OXPHOS / Complex I in *both* CFS and PCS | `0 / 5` OXPHOS measures reach `p < 0.05` in CFS vs. CON (`CA_I g = -0.60, p = 0.152`, Age+Sex+BMI `p = 0.214, q = 0.883`); unadjusted MANOVA `Wilks' Λ = 0.5807, p = 0.0568`; adjusted `Λ = 0.5342, p = 0.0640` | ME/CFS OXPHOS claim unsupported (underpowered null) |
| EM BH-FDR, cristae swap & duration link | Results cites higher intermyofibrillar (`2.97 vs 1.69`) and subsarcolemmal (`2.70 vs 1.56`) cristae and subsarcolemmal size in PCS; suggests inactivity/duration drives CFS cristae loss | Unadjusted Welch BH-FDR: `2 / 22` (`CriSco_S_m q = 0.0098`, `CriSco_I_m q = 0.0208`); Age+Sex+BMI OLS BH-FDR: `0 / 22` (`min q = 0.1546`); **Results swaps labels** (`CriSco_I1..10` = `2.70 vs 1.56`, `CriSco_S1..10` = `2.97 vs 1.69`); time-since-diagnosis null (`rho = +0.190, p = 0.344` & `rho = -0.064, p = 0.750`) | Zero adjusted EM FDR hits, swapped labels & null duration link |
| Control sex, height & sample-size reporting | Methods & Table 1: `HC (7f/6m)`; Table S2 footnote: `15` per group | Workbook historical controls are predominantly male (`CON vs PCS` sex Fisher `p = 0.0163`, 3-group `chi2 p = 0.0280`); implausible height entries present; partial CON OXPHOS subset and slightly fewer analyzed EM biopsies than `15` per group | Multiple spreadsheet vs. text discrepancies |

Verbatim author disclosures credited:
- No EM controls (Strengths and Limitations): *"Due to the lack of an EM control group, the mean size and shape of CFS and PCS can only be compared between the respective syndromes."*
- Historical pre-pandemic controls (Section 4.1): *"Healthy age-matched unfit individuals (N = 13...) were used as control group based on data from Buck et al. [40]..."*
- Null omnibus MANOVA (Results): *"However, a one-way MANOVA showed no significant difference between healthy controls, patients with CFS, and patients with PCS (X2 (10) = 16.71, p < 0.081; Wilk’s Λ = 0.592)."*
- Respirometry scope (Discussion): *"A general consideration that has to be taken into account is that only the oxygen consumption of mitochondria has been measured and, therefore, this cannot provide any information about the efficiency of the respiratory chain."*

## 2. Full 5-Measure OXPHOS Respirometry Matrix

| Contrast | Measure | Mean ± SD (Group A vs. B) | Hedges' `g` | Student `p` (`BH q5`) | Welch `p` (`BH q5`) | Holm-3 `p` | Age+Sex+BMI `beta` (`p`, `BH q5`) |
|---|---|---|---:|---:|---:|---:|---:|
| **PCS vs. CON** | **`CA_I`** | `15.86 ± 10.87` vs `31.77 ± 13.41` | **`-1.30`** | **`0.0043`** (`0.0215`) | **`0.0091`** (`0.0455`) | **`0.0129`** | **`-20.19`** (**`0.0025`**, **`0.0125`**) |
| PCS vs. CON | `MA_uncoupled` | `39.61 ± 24.73` vs `57.12 ± 16.52` | `-0.77` | `0.0623` (`0.1440`) | `0.0448` (`0.0945`) | `0.1868` | `-21.13` (`0.0708`, `0.1771`) |
| PCS vs. CON | `MA_Coupled` | `36.43 ± 24.19` vs `51.47 ± 13.00` | `-0.71` | `0.0864` (`0.1440`) | `0.0567` (`0.0945`) | `0.2591` | `-17.30` (`0.1151`, `0.1918`) |
| PCS vs. CON | `CA_II` | `27.63 ± 17.17` vs `31.26 ± 12.27` | `-0.23` | `0.5701` (`0.6861`) | `0.5437` (`0.6353`) | `1.0000` | `-5.91` (`0.4230`, `0.5288`) |
| PCS vs. CON | `CA_IV` | `94.32 ± 68.36` vs `103.57 ± 23.75` | `-0.16` | `0.6861` (`0.6861`) | `0.6353` (`0.6353`) | `1.0000` | `-13.28` (`0.6493`, `0.6493`) |
| **CFS vs. CON** | `CA_I` | `22.98 ± 14.42` vs `31.77 ± 13.41` | `-0.60` | `0.1523` (`0.7616`) | `0.1481` (`0.7406`) | `0.2757` | `-8.26` (`0.2140`, `0.8826`) |
| CFS vs. CON | `MA_Coupled` | `47.77 ± 22.10` vs `51.47 ± 13.00` | `-0.19` | `0.6390` (`0.9653`) | `0.6040` (`0.9632`) | `0.6390` | `-3.03` (`0.7208`, `0.8826`) |
| CFS vs. CON | `MA_uncoupled` | `54.72 ± 22.33` vs `57.12 ± 16.52` | `-0.11` | `0.7769` (`0.9653`) | `0.7655` (`0.9632`) | `0.7769` | `-1.30` (`0.8826`, `0.8826`) |
| CFS vs. CON | `CA_II` | `31.53 ± 16.61` vs `31.26 ± 12.27` | `+0.02` | `0.9653` (`0.9653`) | `0.9632` (`0.9632`) | `1.0000` | `+2.27` (`0.6736`, `0.8826`) |
| CFS vs. CON | `CA_IV` | `100.18 ± 41.23` vs `103.57 ± 23.75` | `-0.09` | `0.8165` (`0.9653`) | `0.7967` (`0.9632`) | `1.0000` | `-5.92` (`0.7189`, `0.8826`) |
| **CFS vs. PCS** | `CA_I` | `22.98 ± 14.42` vs `15.86 ± 10.87` | `+0.54` | `0.1379` (`0.3187`) | `0.1387` (`0.3188`) | `0.2757` | `+14.52` (`0.0194`, `0.0969`) |

- Pooled 3-group Age+Sex+BMI OLS for `CA_I` (reference = `CON`): `PCS beta = -19.40` (`p = 0.0027`), `CFS beta = -8.36` (`p = 0.1447`). Pooled sex effect on `CA_I`: Welch `p = 0.5797`.
- Internal ratios: `CA_I / CA_II` (`CON = 1.111`, `CFS = 0.808` `p = 0.1241`, `PCS = 0.593` `p = 0.0008`); `CA_I / CA_IV` (`CON = 0.311`, `CFS = 0.237` `p = 0.1350`, `PCS = 0.188` `p = 0.0048`).

## 3. Highlighted Electron Microscopy Metrics (22 Total, CFS vs. PCS, Zero Healthy Controls)

| Column | Description | CFS Mean ± SD | PCS Mean ± SD | Hedges' `g` (PCS vs. CFS) | Welch `p` (`BH q22`) | Age+Sex+BMI `p` (`BH q22`) |
|---|---|---:|---:|---:|---:|---:|
| `CriSco_S_m` | Cristae score, **subsarcolemmal** (misprinted as intermyofibrillar in text) | `1.69 ± 0.82` | `2.97 ± 0.82` | `+1.51` | `0.00045` (`0.0098`) | `0.0085` (`0.1546`) |
| `CriSco_I_m` | Cristae score, **intermyofibrillar** (misprinted as subsarcolemmal in text) | `1.56 ± 0.69` | `2.70 ± 0.96` | `+1.34` | `0.00189` (`0.0208`) | `0.0141` (`0.1546`) |
| `Diameter_S_m` | Perimeter, subsarcolemmal | `1.11 ± 0.17` | `1.27 ± 0.20` | `+0.87` | `0.02935` (`0.1336`) | `0.1008` (`0.2985`) |
| `miD_S_m` | Feret diameter, subsarcolemmal | `0.43 ± 0.07` | `0.50 ± 0.08` | `+0.83` | `0.03664` (`0.1336`) | `0.0618` (`0.2985`) |
| `Vol_S_m` | Volume fraction, subsarcolemmal | `0.08 ± 0.04` | `0.13 ± 0.07` | `+0.83` | `0.03984` (`0.1336`) | `0.2226` (`0.3206`) |
| `Vol_Askel_Mus_G` | Mitochondrial volume % of muscle (total) | `0.07 ± 0.03` | `0.09 ± 0.03` | `+0.80` | `0.04293` (`0.1336`) | `0.0807` (`0.2985`) |
| `Vol_Askel_Mus_S` | Mitochondrial volume % of muscle (subsarcolemmal) | `0.08 ± 0.04` | `0.12 ± 0.05` | `+0.80` | `0.04507` (`0.1336`) | `0.1664` (`0.2985`) |
| `AreaMitoTotal_S_m` | Total area, subsarcolemmal | `0.98 ± 0.55` | `1.47 ± 0.66` | `+0.78` | `0.04859` (`0.1336`) | `0.1747` (`0.2985`) |

- Raw 10-image replicate verification: `CriSco_I1..10` mean = `1.56 ± 0.69` (CFS) vs `2.70 ± 0.96` (PCS); `CriSco_S1..10` mean = `1.69 ± 0.82` (CFS) vs `2.97 ± 0.82` (PCS).
- Exact noncentral-t `MDE80` (`80%` power, two-sided `alpha = 0.05`, `nct.sf + finite_neg_tail`) at published arm totals: `15 vs 13` nominal `d = 1.103 SD`, Bonferroni-5 `1.384 SD` (larger on analyzed subsets with missing data); `15 vs 15` nominal `d = 1.060 SD`, Bonferroni-5 `1.327 SD`, Bonferroni-22 `1.552 SD`.
