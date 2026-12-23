# Nunes, Pretorius, Kell et al. (2024, *Cardiovasc Diabetol*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Sections 1–2 are recomputed live by `reproduce.py` directly from `PMC11253362` XML (`DOI 10.1186/s12933-024-02315-x`) and Springer `12933_2024_2315_MOESM1_ESM.xlsx`. Section 3 summarizes independent external open-cohort cross-checks (separate from `reproduce.py`). No small counts or range ends are printed.

## 1. All 11 Peptide Rows Passing MSstats Shiny 5% FDR (`MOESM1` vs Skyline)

| Protein (UniProt) | Peptide (`Shiny Results`) | m/z range | MSstats Log2FC | MSstats FC | MSstats adj p | Skyline FC (unadj p) | Audit note |
|---|---|---|---:|---:|---:|---|---|
| `THBS1` (`P07996`) | `GPDPSSPAFR` | 355–555 | +2.1063 | 4.306× | 0.0037 | 3.55× (0.00009) | Platelet alpha-granule marker |
| `THBS1` (`P07996`) | `TIVTTLQDSIR` | 555–755 | +1.8760 | 3.671× | 0.0208 | 3.31× (0.0002) | Platelet alpha-granule marker |
| `THBS1` (`P07996`) | `IEDAN[+1]LIPPVPDDKFQDLVDAVR` | 755–955 | +2.4059 | 5.300× | 0.0040 | 3.53× (0.0003) | Deamidated (`N[+1]`) platelet marker |
| `THBS1` (`P07996`) | `IEDANLIPPVPDDKFQDLVDAVR` | 755–955 | +2.6439 | 6.250× | 0.0040 | 3.77× (0.0001) | Platelet alpha-granule marker |
| `PF4` (`P02776`) | `HITSLEVIK` | 355–555 | +1.7760 | 3.425× | 0.0006 | 3.11× (0.00009) | Single-peptide platelet marker |
| `APOB` (`P04114`) | `M[+16]DMTFSK` | 355–555 | +2.8290 | 7.106× | 0.0004 | 5.65× (0.0001) | Methionine-oxidized (`M[+16]`), omitted from Table 2 |
| `APOB` (`P04114`) | `TLQGIPQM[+16]IGEVIR` | 355–555 | +1.0960 | 2.138× | 0.0220 | 1.95–1.99× (0.0018–0.0037) | Methionine-oxidized (`M[+16]`), omitted from Table 2 |
| `APOB` (`P04114`) | `QSM[+16]TLSSEVQIPDFDVDLGTILR` | 755–955 | +1.0451 | 2.064× | 0.0192 | 1.94× (0.0037) | Methionine-oxidized (`M[+16]`), omitted from Table 2 |
| `FCN3` (`O75636`) | `YGIDWASGR` | 355–555 | +0.6481 | 1.567× | 0.0168 | 0.65× (0.0006) | Direction flips between Skyline (down) and MSstats (up; `1/0.65 = 1.538`) |
| `C9` (`P02748`) | `ISEGLPALEFPNEK` | 755–955 | -2.5767 | 0.168× | 0.0040 | 0.17× (0.0001) | Single-peptide complement hit |
| `C1S` (`P09871`) | `MLTPEHVFIHPGWK` | 755–955 | -1009 (typo) | 0.497× | 0.0080 | 0.50× (0.0003) | Single-peptide hit; `log2(0.497) = -1.009` |

## 2. Skyline Unadjusted Sheet Breakdown & Table 2 Attrition

- **Skyline 3 m/z sheets (`355-555 mz`, `555-755`, `755-955`):** 137 total rows (78 + 23 + 36) comprising 136 human peptide rows across 46 unique UniProt accessions (47 printed protein labels because `O75636` appears as both `Ficolin-3` and `Ficolin`) plus 1 non-human HHV6-H UL29 peptide (`LANLEEQEDLVEK`, FC = 0.72×, unadjusted p = 0.0033). All 137 rows have unadjusted p < 0.05 (max p = 0.0482), with no adjusted p-value column and no denominator of total tested peptides.
- **Internal direction conflict:** Complement C3 (`P01024`) has 8 nominal Skyline peptides pointing in opposite directions (FC 0.54× to 5.71×).
- **Table 2 proteins failing MSstats Shiny 5% FDR (4 of 9):** Vitamin K-dependent protein S (`PROS1`, `P07225`), lactotransferrin (`LTF`, `P02788`), protein S100-A9 (`S100A9`, `P06702`), and immunoglobulin heavy constant gamma 1 (`IGHG1`, `P01857`).
- **Cohort age & power:** N = 25 (15 ME/CFS, mean age 48.9 ± 14.9 years; 10 controls, mean age 59.3 ± 7.5 years; controls +10.4 years older, Student p = 0.054, Welch p = 0.031). Two-sided MDE80 (alpha = 0.05) is 1.19 SD nominally and 2.09 SD Bonferroni-adjusted across 136 peptides.

## 3. Independent Open-Cohort External Cross-Check (Context Only)

Cross-check across four independent public ME/CFS SomaScan cohorts (total N = 311: Cornell Germain plasma 78/51, Columbia Che/Lipkin plasma 36/34, Bergen Hoel serum 50/29, NIH Walitt serum 15/18) and a UK Olink Explore 3072 Long COVID plasma cohort (N = 102: 51 vs 51, *Nat Immunol* 2025, Zenodo 14772494), summarized here for biological context:

| Gene | Nunes Table 2 / Shiny direction | 4-cohort ME/CFS meta beta (p) | 2-plasma ME/CFS meta raw beta (p) | 2-plasma meta adjusted for `PF4 + PPBP` (p) |
|---|---|---:|---:|---:|
| `THBS1` | Up | -0.367 SD (p = 0.0013) | -0.306 SD (p = 0.032) | -0.056 SD (p = 0.40) |
| `PF4` | Up | -0.255 SD (p = 0.026) | -0.256 SD (p = 0.074) | — (adjustment covariate) |
| `APOB` | Up (`M[+16]` only, omitted from Table 2) | +0.281 SD (p = 0.014) | +0.121 SD (p = 0.40) | +0.067 SD (p = 0.64) |
| `FCN3` | Down in Skyline / Up in Shiny | +0.052 SD (p = 0.66) | +0.001 SD (p = 0.996) | -0.033 SD (p = 0.82) |
| `C9` | Down | +0.021 SD (p = 0.85) | -0.061 SD (p = 0.67) | -0.046 SD (p = 0.75) |
| `C1S` | Down | +0.103 SD (p = 0.40) | -0.019 SD (p = 0.89) | +0.028 SD (p = 0.84) |
| `PROS1` | Down (fails 5% FDR) | +0.013 SD (p = 0.91) | +0.023 SD (p = 0.87) | +0.075 SD (p = 0.61) |
| `LTF` | Up (fails 5% FDR) | -0.267 SD (p = 0.017) | +0.043 SD (p = 0.77) | +0.062 SD (p = 0.66) |
| `S100A9` | Up (fails 5% FDR) | -0.094 SD (p = 0.42) | -0.037 SD (p = 0.80) | -0.086 SD (p = 0.55) |
| `IGHG1` | Up (fails 5% FDR) | -0.286 SD (p = 0.018) | -0.409 SD (p = 0.0039) | -0.408 SD (p = 0.0041) |

In both independent plasma cohorts, `THBS1` tracks platelet alpha-granule proteins tightly (Cornell r = 0.844 with `PF4` and 0.858 with `PPBP`; Columbia r = 0.896 and 0.918). In UK Olink 3072 Long COVID plasma (N = 102), 0 of 16 tested proteins pass FDR (`PF4` +0.202 SD, p = 0.31, FDR = 0.62; `C9` nominal -0.405 SD, p = 0.040, FDR = 0.36; `APOB` -0.15 SD, p = 0.45).

## 4. Author Disclosures Credited

The authors transparently noted in `PMC11253362` Study Limitations: small sample size, need for bed-bound/sedentary disease controls (such as post-bone-fracture patients), unmeasured pre- and post-menopausal physiology, high plasma dynamic range limiting low-abundance and viral protein detection, and single-peptide detection for `PF4`.
