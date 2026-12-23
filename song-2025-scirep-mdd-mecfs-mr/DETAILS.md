# Song, Hou, Wu & Zhu (2025, *Scientific Reports*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Sections 1–3 are recomputed live by `reproduce.py` directly from `PMC11707087` XML (`DOI 10.1038/s41598-025-85217-6`), `41598_2025_85217_MOESM1_ESM.csv`, Locke et al. (2015) GIANT European BMI (`SNP_gwas_mc_merge_nogc.tbl.uniq.gz`), and Howard et al. (2019) top 10,000 depression variants (`GCST007342`). Section 4 documents the optional external check (`--decodeme-dir`) using local DecodeME, Howard et al. (2019) full-genome, UKB BMI, and Pan-UKB summary files. All data are aggregate GWAS summary statistics (zero individual-level records).

## 1. Author Disclosures, Text Search & File Forensics

Verbatim author disclosures credited from `PMC11707087` XML:
- Self-reported outcome (Methods & Discussion): *"ME/CFS was confirmed based on patient-reported diagnoses."* / *"the inclusion of some non-cancer illness codes and self-reported cases of ME/CFS may have introduced data bias and potential inaccuracies in our estimates."*
- Ancestry scope (Discussion): *"Additionally, all GWAS data were derived from European populations; hence, the generalizability of our results to other global populations is limited."*
- Open harmonized table: depositing `41598_2025_85217_MOESM1_ESM.csv` allowed direct four-decimal verification of the IVW, Egger, and Q statistics.
- Uncapped article text check: the article never mentions body mass index, obesity, a covariate, or a multivariable model (excluding a described analysis requiring BMI; an undescribed analysis cannot be excluded, and how the BMI table came to be used or whether another depression analysis exists is not known).

File forensics on `41598_2025_85217_MOESM1_ESM.csv` (57 rows):
- `mr_keep == TRUE`: 52 variants; `mr_keep == FALSE`: 5 ambiguous palindromic variants dropped (including `FTO` `rs1558902` and `BDNF` `rs2049045`), despite prose describing 57 instruments.
- Local textfile metadata: `id.exposure = eKm2YM`, `id.outcome = QlsOj1`, `samplesize.outcome` is `NA` in all 57 rows — indicating local file imports rather than OpenGWAS API queries by trait ID.
- Trailing spreadsheet columns (cols 32–34; article text prints *"F > 10"* while the deposited `F` column runs up to 3,179):
  - Col 32 header is literal Excel error `#VALUE!`, storing `R² = 2 * EAF * (1 - EAF) * beta²` (`max |diff| = 4.97e-10`).
  - Col 33 (`Unnamed: 33`) stores Wald `F = (beta / se)²` (`max |diff| = 3.87e-8`, range 29.96–696.28, median 41.87).
  - Col 34 (`F`, range 120.81–3,179.48, median 221.55) matches `R² * (1 - R²) * (963,132 - 2)` to `max |diff| = 3.75e-7` — multiplying by `(1 - R²)` instead of dividing and plugging `N = 500,199 + 462,933 = 963,132` (500,199 is the sum of two printed depression sample-size parts, plus 462,933 from UK Biobank) into a GIANT BMI file (median N = 321,510).

## 2. MR Reproduction & Approximate Linear-Probability Scale Conversion (k = 52)

`ukb-b-8961` (2,076 cases / 462,933 total; case prevalence `mu = 0.00448445`) is a BOLT-LMM linear-probability GWAS whose `beta.outcome` is an absolute risk difference. Approximate conversion to log-odds ratios multiplies slopes and SEs by `1 / (mu * (1 - mu)) = 224.00×`.

| Estimator (k = 52, `mr_keep == TRUE`) | Paper printed OR [95% CI], p | Recomputed naive `exp(b_LPM)` [95% CI], p | Approximate converted log-OR [95% CI] (224.00×, BMI variants) |
|---|---|---|---|
| IVW (multiplicative RE) | 0.9992 [0.9974–1.0010], p = 0.3743 | 0.9992 [0.9974, 1.0010], p = 0.3742 | 0.8348 [0.5606, 1.2432] (about 0.84 [0.56 to 1.24]; b = -0.1806, SE = 0.2032) |
| IVW Cochran's Q (df = 51) | Q = 65.7700, p = 0.0799 | Q = 65.7697, p = 0.0799 | — |
| MR-Egger slope | 1.0036 [0.9983–1.0089], p = 0.1854 | 1.0036 [0.9983, 1.0089], p = 0.1855 | 2.2463 [0.6893, 7.3207] |
| MR-Egger Cochran's Q (df = 50) | Q = 62.0144, p = 0.1185 | Q = 62.0144, p = 0.1185 | — |
| MR-Egger intercept | p = 0.3785 | int = -1.223e-4, p_t = 0.0880 (0.088\*; p_z = 0.0819) | Does not match printed 0.3785 |
| Weighted median | 1.0006 [0.9982–1.0030], p = 0.6289 | 1.0005 [0.9981, 1.0029], p = 0.6950 (1.0006\* in independent check) | 1.1132 [0.6514, 1.9021] |
| Simple mode | 1.0016 [0.9963–1.0070], p = 0.5481 | 1.0017 [0.9966, 1.0067], p = 0.5240 | 1.4483 [0.4671, 4.4901] |
| Weighted mode | 1.0008 [0.9972–1.0045], p = 0.6548 | 1.0009 [0.9970, 1.0048], p = 0.6522 | 1.2240 [0.5108, 2.9334] |

- **Exact 80% statistical power (`MDE80`, two-sided alpha = 0.05 on approximate log-OR SE = 0.2032):** exact noncentral-t (df = 51, `nct.sf + finite_neg_tail`) requires OR >= 1.787 (or <= 0.560) per SD exposure; normal approximation gives OR >= 1.767 (or <= 0.566).

## 3. Live Exposure-Identity Check (GIANT 2015 BMI vs. Howard 2019 MDD)

- **Locke et al. (2015) GIANT European BMI (`SNP_gwas_mc_merge_nogc.tbl.uniq.gz`, median N = 321,510):** 57 of 57 exact\* (same effect allele; effect size, SE, and EAF equal at every printed decimal; r(beta) = 1.000000, max |beta diff| = 0.0, max |se diff| = 0.0, max |eaf diff| = 0.0; 57/57 p < 5e-8).
- **Howard et al. (2019) MDD top 10,000 clumped SNPs (`GCST007342`, p <= 0.0028, 137 GWS):** 0 of 57 overlap.
- **Independent negative-control trait (GIANT waist–hip ratio in the same file format):** 0 of 57 exact, r = -0.07\*.

| Top deposited SNP | Classic BMI locus | `MOESM1` beta (SE, p) | GIANT 2015 EUR BMI beta (SE, p) | `mr_keep` |
|---|---|---:|---:|:---:|
| `rs1558902` | `FTO` | +0.0818 (0.0031, 1.93e-153) | +0.0818 (0.0031, 7.51e-153) | `FALSE` |
| `rs663129` | `MC4R` | +0.0557 (0.0036, 5.34e-54) | +0.0557 (0.0036, 8.80e-53) | `TRUE` |
| `rs13021737` | `TMEM18` | -0.0601 (0.0040, 5.04e-51) | -0.0601 (0.0040, 1.11e-50) | `TRUE` |
| `rs10938397` | `GNPDA2` | -0.0402 (0.0031, 1.86e-38) | -0.0402 (0.0031, 3.20e-38) | `TRUE` |
| `rs543874` | `SEC16B` | +0.0482 (0.0039, 4.36e-35) | +0.0482 (0.0039, 2.62e-35) | `TRUE` |
| `rs2207139` | `TFAP2B` | +0.0447 (0.0040, 5.41e-29) | +0.0447 (0.0040, 4.13e-29) | `TRUE` |
| `rs2049045` | `BDNF` | +0.0425 (0.0039, 1.19e-27) | +0.0425 (0.0039, 2.48e-27) | `FALSE` |
| `rs3101336` | `NEGR1` | -0.0334 (0.0031, 4.56e-27) | -0.0334 (0.0031, 2.66e-26) | `TRUE` |

## 4. Optional External Check (`--decodeme-dir`, Separate Local-Data Check)

Not executed by default when running `reproduce.py` from public downloads alone; uses a different exposure table and different outcome studies, reproducible by passing `--decodeme-dir` (plus optional `--plink-dir` and `--panukb-file`) pointing to DecodeME (15,579 cases / 259,909 controls), Howard et al. (2019) full-genome MDD (`N_eff = 449,856`), UKB BMI (N = 359,983), and Pan-UKB `20002-1482`.

- **Full-genome trait correlation across the 57 deposited SNPs:**
  - vs. UKB BMI (N = 359,983): 57 of 57 matched, 57 of 57 same sign, 57 of 57 p < 0.05, 50 of 57 p < 5e-8, r(Z) = 0.9857 (p = 2.95e-44).
  - vs. Howard 2019 MDD (`N_eff = 449,856`): 57 of 57 matched, 0 exact\*, r(Z) = 0.1490 (p = 0.2686; r = 0.149\*), only 1 of 57 genome-wide significant\* (`NEGR1` `rs3101336`, a pleiotropic BMI/depression locus), 21 of 57 p < 0.05, median |Z| = 1.23 (vs 6.47 in `MOESM1`).

| External MR test (`--decodeme-dir`) | Instruments (k) | IVW OR [95% CI] or beta | p_RE | Sensitivity / directionality notes |
|---|---:|---|---:|---|
| Paper's 52 BMI SNPs -> DecodeME `ME_all` | 50 | OR = 1.008 [0.824, 1.234] | 0.9356 | `ME_inf` OR = 0.989 (p = 0.917), `ME_noninf` OR = 1.091 (p = 0.542) |
| Howard 2019 MDD (`1000G EUR` LD-clump) -> DecodeME `ME_all` | 39 | OR = 2.498 [2.007, 3.109] | 2.38e-16 | WMed OR = 2.322 (p = 1.78e-10), Egger int p = 0.512, Steiger 25/39 (OR = 1.652, p = 1.69e-7) |
| Howard 2019 MDD (`10 Mb` distance clump) -> DecodeME `ME_all` | 35 | OR = 2.422 [1.938, 3.027] | 7.20e-15 | WMed OR = 2.305 (p = 5.21e-10), Egger int p = 0.759, Steiger 23/35 (OR = 1.666, p = 2.82e-7) |
| Independent check: Howard 2019 MDD -> DecodeME\* | 43\* | OR = 2.35 [1.94, 2.85]\* | — | Heterogeneity p = 7e-4\* |
| Howard 2019 MDD (`1000G EUR` LD-clump) -> Pan-UKB `20002-1482` | 41 | OR = 1.734 [1.184, 2.539] | 0.0047 | Egger int p = 0.045; full UKB sample overlap |
| Reverse MR: DecodeME (p < 5e-8) -> Howard 2019 MDD | 5 | b = +0.1025 (SE = 0.0304) | 7.36e-4 | Bidirectional; DecodeME (p < 1e-6, k = 18) -> MDD b = +0.1120 (p = 4.49e-7) |
| Reverse MR: DecodeME (p < 5e-8) -> UKB BMI | 5 | b = -0.0217 (SE = 0.0373) | 0.5615 | Null (p < 1e-6, k = 19: b = +0.0269, p = 0.361) |

**Interpretation limit:** Bidirectional positive MR (`DecodeME -> Howard MDD`), high heterogeneity (Q = 79.2, p = 1.0e-4; p = 7e-4\*), 14 of 39 variants failing Steiger directionality, and shared UK Biobank controls between Howard et al. (2019) and DecodeME/Pan-UKB mean these results reflect shared genetic liability, pleiotropy, and overlap — not proof of unidirectional causal progression from depression to ME/CFS.

\*Independent re-derivation on the same public files; exact script outputs are reproduced by `reproduce.py`.
