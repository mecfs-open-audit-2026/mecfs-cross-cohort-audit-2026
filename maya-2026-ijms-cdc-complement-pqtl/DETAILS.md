# Maya, Unger, Lin & Rajeevan / CDC (2026, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every default check below is recomputed live by `reproduce.py` from `PMC12898610` JATS XML (`DOI 10.3390/ijms27031574`) and MDPI supplementary archive (`ijms-27-01574-s001.zip` -> `Supplementary_Tables_IJMS_Complement.xlsx`, Sheets `S2–S11` and `S13`). Optional DecodeME lookups (`--decodeme-dir`) stream `ME_all.parquet` (`15,579` ME/CFS cases / `259,909` controls). Zero small demographic or genotype counts (`< 5` or zero-male cells), zero small-cell complements, and zero individual illness-duration ranges are printed.

## 1. Full pQTL Scan Across `S2–S11` (`10` Traits × `9,146` SNPs = `91,460` Tests)

Using exact truncated-tail Benjamini–Hochberg FDR (`m = 9,146` within-trait; `m = 91,460` study-wide) and Bonferroni (`p < 5.47e-6` within-trait; `p < 5.47e-7` study-wide):

| Sheet / Trait | `p < 0.05` (Null `457.3`) | `p < 0.01` (Null `91.5`) | Smallest `p` (Top SNP / Gene) | Within-trait Bonf `< 0.05` | Within-trait BH `< 5%` | Study-wide BH `< 5%` |
|---|---:|---:|---|---:|---:|---:|
| `S2` (`log2_Bb`) | `464` | `100` | `7.96e-5` (`rs2705881` `CASP3`) | `0` | `0` | `0` |
| `S3` (`log2_BbC3`) | `428` | `83` | `3.53e-5` (`rs6055670` `PLCB1`) | `0` | `0` | `0` |
| `S4` (`log2_C3`) | `480` | `95` | `1.73e-4` (`rs17759529` `DPP4`) | `0` | `0` | `0` |
| `S5` (`log2_C3a`) | `469` | `89` | `8.48e-5` (`rs12207951` `MICB`) | `0` | `0` | `0` |
| `S6` (`log2_C5a`) | `453` | `99` | **`1.61e-27`** (`rs17611` `C5`) | **`8`** | **`11`** | **`8`** |
| `S7` (`log2_CRP`) | `493` | `98` | `8.09e-5` (`rs10096719` `MSR1`) | `0` | `0` | `0` |
| `S8` (`log2_FactorB`) | `454` | `92` | `1.64e-4` (`rs7129006` `GAS2`) | `0` | `0` | `0` |
| `S9` (`log2_FactorD`) | `456` | `97` | `3.00e-4` (`rs2455069` `CD33`) | `0` | `0` | `0` |
| `S10` (`log2_FactorH`) | `464` | `82` | `6.17e-5` (`rs4503649` `ALOX5AP`) | `0` | `0` | `0` |
| `S11` (`log2_SC5b9`) | `500` | `79` | `2.43e-5` (`rs6056037` `PLCB1`) | `0` | `0` | `0` |
| **Total (`91,460` tests)** | **`4,661`** (null `4,573.0`) | **`914`** (null `914.6`) | `3,192` unique SNPs `p < 0.05` | **`8`** | **`11`** | **`8`** |

All `8` study-wide survivors are `log2_C5a` variants at the known chr9 `C5`/`TRAF1` positive-control locus (`rs17611` plus 7 LD proxies). Across all `82,314` non-`C5a` tests, **`0 / 82,314`** survive Bonferroni or 5% BH-FDR.

## 2. Table 3 (`16` Highlighted SNPs): Multiple Testing & Optional DecodeME Replication

Aligned to the paper's stated ME/CFS risk allele (`--decodeme-dir`, `15,579` cases / `259,909` controls):

| SNP (`Gene`) | Claimed risk allele | Paper trait | Excel pQTL `p` | Within-trait BH `q` | Study-wide BH `q` | DecodeME `OR` | DecodeME `Z` | DecodeME `P` | Same direction? |
|---|---|---|---|---:|---:|---:|---:|---:|:---:|
| `rs9332739` (`C2`) | `C` | `log2_BbC3` | `1.93e-4` | `0.353` | `0.609` | `1.031` | `+1.02` | `0.309` | Yes (null) |
| `rs4151667` (`CFB`, LD twin) | `T` | `log2_BbC3` | `1.93e-4` | `0.353` | `0.609` | `1.036` | `+1.16` | `0.247` | Yes (null) |
| `rs641153` (`CFB`) | `C` | `log2_FactorB` | `5.08e-4` | `0.763` | `0.782` | `0.992` | `-0.39` | `0.694` | No (null) |
| `rs7529589` (`CFH`) | `G` | `log2_FactorH` | `0.0201` | `0.968` | `0.974` | **`0.973`** | `-2.14` | **`0.0326`** | **Opposite** |
| `rs1061147` (`CFH`) | `G` | `log2_Bb` | `0.0146` | `0.925` | `0.968` | **`0.972`** | `-2.15` | **`0.0314`** | **Opposite** |
| `rs800292` (`CFH`) | `T` | `log2_Bb` | `0.00284` | `0.901` | `0.968` | **`0.962`** | `-2.57` | **`0.0103`** | **Opposite** |
| `rs1061170` (`CFH`) | `T` | `log2_Bb` | `0.0250` | `0.943` | `0.979` | **`0.972`** | `-2.17` | **`0.0302`** | **Opposite** |
| `rs10801555` (`CFH`) | `G` | `log2_Bb` | `0.0136` | `0.925` | `0.968` | **`0.972`** | `-2.19` | **`0.0285`** | **Opposite** |
| `rs3774268` (`MASP1`) | `T` | `log2_BbC3` | `0.00334` | `0.920` | `0.968` | `1.004` | `+0.22` | `0.824` | Yes (null) |
| `rs6115` (`SERPINA5`) | `G` | `log2_BbC3` | `0.0466` | `1.000` | `0.981` | `1.009` | `+0.66` | `0.511` | Yes (null) |
| `rs6108` (`SERPINA5`) | `A` | `log2_C3` | `0.0259` | `0.946` | `0.981` | `1.003` | `+0.25` | `0.803` | Yes (null) |
| `rs3020729` (`CD8A`) | `T` | `log2_CRP` | `0.00832` | `0.829` | `0.968` | `1.017` | `+0.98` | `0.329` | Yes (null) |
| `rs2277680` (`CXCL16`) | `G` | `log2_FactorH` | `0.0242` | `0.968` | `0.977` | `0.990` | `-0.82` | `0.414` | No (null) |
| `rs2014012` (`PDE4D`) | `A` | `log2_C3a` | `0.0356` | `0.970` | `0.981` | `0.992` | `-0.62` | `0.536` | No (null) |
| `rs1801058` (`GRK4`, non-comp) | `C` | `log2_C3` | `0.0338` | `0.946` | `0.981` | `1.044` | `+3.30` | `9.51e-4` | Yes |
| `rs9550987` (`TNFRSF19`) | `T` | `log2_C3` | `0.0106` | `0.924` | `0.968` | `0.989` | `-0.74` | `0.461` | No (null) |

Summary: `7 / 16` match risk direction (binomial `p = 0.804`); `0 / 11` complement-cascade variants replicate; all `5 / 5` `CFH` SNPs point opposite (`p = 0.010–0.033`).

## 3. Figure 4B–4D Mathematical Coupling, Table 5 UKB Overlap & Table 4 ROC Checks

- **Algebraic coupling (`S13_SNPs_OR_Beta`):** In the same `N = 171` cohort (`pi = 50 / 171`), plasma `C3` is elevated in cases (`+0.151` log2 adjusted, Table 2), and Section 4.3.6 explicitly omits disease status from the pQTL regression (`log2 Protein ~ SNP + Covariate`). Under zero true SNP effect (`beta_true = 0`), the induced slope `beta_induced = Delta_C3 * [pi * (1 - pi) * (p_case - p_ctrl)] / [p_bar * (1 - p_bar)]` matches **`26 / 27`** `S13` signs and correlates with observed `S13` `C3` betas at `r = +0.9320`, **`R² = 0.8687` (`p = 1.61e-12`)** (noting `S13` betas are on the `log10` scale: median `S4 / S13 = 3.3219 = log2(10)`).
- **DecodeME re-test of Figure 4B–4D (`--decodeme-dir`):** Replacing same-cohort ORs with independent DecodeME ORs (minor-allele aligned) collapses:
  - **Fig 4B (`C3`, `26/27` matched):** `R² = 0.8590` -> **`0.0311`** (`r = -0.176`, `p = 0.389`).
  - **Fig 4C (`Bb`, `29/30` matched):** `R² = 0.3284` -> **`0.0238`** (`r = -0.154`, `p = 0.424`).
  - **Fig 4D (`Bb` complement, `5/6` matched; `rs10801555` and `rs7529589` are LD twins):** `R² = 0.9653` -> **`0.0052`** (`r = +0.072`, `p = 0.908`).
- **Table 5 UKB overlap:** Taking the top 50 SNPs per sheet across the 9 measured proteins gives `410` unique SNPs (`437` across all 10 sheets) × `4` UKB endpoints = `1,640–1,748` lookups -> **`16.4–17.5` expected** at `p <= 0.01` vs **`6` observed** (`5` independent loci, as `rs9332739` and `rs4151667` are LD duplicates). `CFH rs800292` has UKB `OR = 0.754 (0.61–0.94, p = 0.010)` for minor allele `A` (`T` minus strand), which is protective — opposite to Table 3's claimed risk allele and matching DecodeME (`OR = 0.962, p = 0.0103`). `0 / 6` Table 5 variants replicate in the paper's claimed risk direction in DecodeME.
- **Table 4 / Fig 5A ROC screening:** All complement-group pQTL genotype strata were screened in-sample for `AUC > 0.75, p < 0.05, n >= 15` without cross-validation or holdout. In the highlighted `CFShet` (`n = 26`) vs `NFhet` (`n = 45`) contrast, BMI differs by `+3.11 kg/m²` (`29.88` vs `26.77`), the sex distribution differs between the strata (`p < 0.05`), and Figure 5A prints sex counts for `NFhet` summing to `50` rather than `45`.

## 4. Author Disclosures & Exact Statistical Power (`MDE80`)

Verbatim author disclosures credited from `PMC12898610`:
- Cohort size, diversity, cross-sectional limits & DecodeME recommendation (*Discussion*): *"Limitations include the relatively small number of ME/CFS patients, lack of racial diversity, and cross-sectional data. Further study is required to evaluate the generalizability of our findings. Future studies should expand this approach genome- and proteome-wide and leverage resources such as the DecodeME or SearchMECFS biorepository to explore stratification strategies across diverse populations."*

Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):
- `ME/CFS (50) vs NF (121)`: `MDE80 d = 0.474 SD` (`0.621 SD` Bonferroni-10 traits).
- `CFShet (26) vs NFhet (45)`: `MDE80 d = 0.700 SD`.
