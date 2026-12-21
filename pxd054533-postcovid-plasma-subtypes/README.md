# Liu, Yang et al. (`PXD054533` / `PMC11984345`, *J Med Virol* 2025) — Post-COVID Plasma Proteomic Subtypes & Imputation Audit

- **Publication & Proteomics Deposit:** Liu, Yang et al., *Journal of Medical Virology* (2025), [`PMC11984345`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11984345/), iProX/ProteomeXchange [`PXD054533`](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD054533) (`442` clinical plasma DIA LC-MS/MS draws across `663` proteins and `19` clinical symptoms at acute hospitalization [`HO`], `6`-month [`F1`], and `12`-month [`F2`] follow-up).
- **Public Upstream Data (Auto-Downloaded Live, `~8 s`, `~4 MB`):** Open-access PMC supplementary Excel workbooks (`JMV-97-e70203-s010.xlsx` [protein matrix], `s011.xlsx` [Table S9 NMF signatures], `s013.xlsx` [clinical symptoms], and `s014.xlsx` [NMF subtypes `S1`/`S2`/`S3`]) fetched directly from the official NCBI PMC Open Access S3 mirror (`PMC11984345.1/`). Zero raw donor or sample identifiers are printed.

---

## Plain-English Summary

Liu, Yang et al. (*J Med Virol*, 2025) profiled `442` clinical plasma DIA LC-MS/MS runs (`663` proteins) across acute COVID-19 (`HO`), `6`-month (`F1`), `12`-month (`F2`) follow-up, and `22` healthy controls (`HC`), defining three NMF proteomic subtypes (`S1`, `S2`, `S3` — labeling `S3` a `"long COVID"` subtype) and reporting `12`-month complement/coagulation persistence (`C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, `F10`). Auditing the released supplementary matrices directly reveals four compounding methodological issues: (1) **repeated longitudinal draws (`442` runs come from `226` unique donors: `160` paired `6m↔12m` `JYT` donors [`320` draws], `44` longitudinal `SC` donors [`100` draws], and `22` unannotated `HC` donors lacking Age/Sex metadata)** were pooled into NMF clustering and group comparisons as if independent; (2) **`12.75%` of all matrix entries (`37,351 / 293,046` cells across `424 / 663` proteins) are imputed to a single global-matrix minimum (`1.781140`, roughly `12–20` `log2` units below measured medians)**; (3) **the published `S1/S2/S3` NMF subtypes track ex-vivo platelet-lysis markers and missingness fraction almost identically** — `PC1` (`18.7%` variance) correlates `rho = +0.969` with `PLT_score` and `rho = -0.940` with `frac_imputed`, **a donor-grouped `5`-fold CV logistic classifier using `PLT_score + frac_imputed` alone predicts `S3` with `AUC = 0.974`** (`82.6%` [`114/138`] of Table S9 subtype signature proteins have `|rho_PLT| > 0.50`), and **`0 / 21` subtype-vs-symptom associations survive `BH-FDR < 0.05` after adjusting for Age, Sex, Acute Severity, Follow-up, and Cohort (`min q = 0.388`)**; and (4) **in clean within-convalescent follow-up screens (`F1 n = 196`, `F2 n = 181`) after replacing the `1.781140` floor values with `NaN`, `0 / 663` genuine non-imputed plasma proteins survive `BH-FDR < 0.05` for Fatigue, Muscle Weakness, or Multi-Symptom Long COVID** (`CSF1R` in `F2_Fatigue` carries `0/51` vs `21/130` floor-imputed cells at `1.781140`, with non-imputed `MWU p = 0.988`, `FullQC p = 0.959`), while the headline `12`-month complement/coagulation proteins (`C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, `F10`) are elevated similarly in **asymptomatic recovered donors (`0` symptoms)** vs `HC` (`+0.61` to `+1.28 SD`) and null between symptomatic and asymptomatic convalescents (`p = 0.167–0.916`). *(Research use only — not clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files (`PMC11984345` S3 workbooks):**
  - **Donor structure:** `442` plasma draws (`22 HC`, `43 HO`, `196 F1`, `181 F2`) map to `226` unique donors (`160` paired `JYT` donors across `F1+F2`, `44` longitudinal `SC` donors across `HO/F1/F2`, and `22` unannotated `HC` donors with no Age or Sex metadata).
  - **Global-minimum floor imputation:** `37,351 / 293,046` (`12.75%`) cells equal the exact global minimum `1.781140` across `424 / 663` proteins (`407` with `>= 2` ties, `376` with `>= 5` ties).
  - **NMF subtypes (`S1/S2/S3`, `n = 420` patient draws):** `PC1` (`18.7%` variance) correlates `rho = +0.969` with `PLT_score` and `-0.940` with `frac_imputed`. From `S1` to `S3`, mean `PLT_score` drops from `+0.585` to `-1.026` while `frac_imputed` rises `3.5×` from `6.3%` to `22.2%`. Donor-grouped `5`-fold CV logistic regression predicts `S3` from `PLT_score + frac_imputed` alone with **`AUC = 0.9741`** (`0.9738` with 6 QC metrics; `S1` vs rest `0.9450`), `114 / 138` (`82.6%`) of Table S9 signature proteins have `|rho_PLT| > 0.50` (`median |rho_PLT| = 0.684`), and **`0 / 21`** symptom outcomes survive `BH-FDR < 0.05` across `S1/S2/S3` after adjusting for `Age + Sex + Acute Severity + Follow-up + Cohort` (`min q_S3_adj = 0.388`).
  - **Non-imputed within-convalescent symptom screens (`F1 n = 196`, `F2 n = 181`):** Replacing `1.781140` with `NaN` yields **`0 / 663` BH-FDR `< 0.05`** for `F1_Fatigue` (`min q = 0.982`), `F2_Fatigue` (`0.991`), `F1_MuscleWeak` (`0.925`), `F2_MuscleWeak` (`0.424`), `F1_Multi3Sym` (`0.559`), `F2_Multi3Sym` (`0.886`), and `F2_SymCount` (`0.998`) (and `CSF1R` has `0/51` vs `21/130` floor-imputed cells with non-imputed `MWU p = 0.988, FullQC p = 0.959`).
  - **`F2 vs HC` confounding & asymptomatic control check:** Across the `663` proteins, raw `F2 vs HC` shifts align strongly with platelet correlation (`rho = -0.770`) and missingness (`rho = +0.704`), sweat/skin contaminant `DCD` drops `-1.03 SD` in `F2 vs HC` (and shifts `+0.74 SD, p = 0.0016` between `SC` and `JYT` at `12m`), and headline `C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, and `F10` are elevated in `F2_Asymptomatic (0 symptoms)` vs `HC` (`+0.61` to `+1.28 SD`) while showing no difference between symptomatic and asymptomatic `F2` donors (`p = 0.167–0.916`) alongside substantial inter-site `SC vs JYT` offsets at `12m` (`CFHR1 +0.99 SD, p < 1e-5`; `F10 +0.84 SD, p = 0.0020`).
- **Remains open (not established by this check):**
  - The raw `55.3 GB` Spectronaut `.sne` archive on iProX is not re-searched here; this audit evaluates the authors' deposited `663 × 442` quantification matrix and clinical/subtype tables.
  - Because `HC` donors lack deposited Age and Sex metadata and differ systematically in platelet contamination and missingness from `F1`/`F2`, this dataset cannot determine whether modest complement elevations represent post-COVID convalescence, demographic differences, or pre-analytical collection-site differences (`SC` vs `JYT` vs `HC`); however, within convalescents (`F1`/`F2`), those proteins do not distinguish symptomatic Long COVID from asymptomatic recovery.

## Specific Questions for Authors / Reviewers

1. **Platelet contamination & missingness in NMF `S1/S2/S3`:** Given that `PLT_score + frac_imputed` alone predicts `S3` with donor-grouped CV `AUC = 0.974` and `82.6%` of Table S9 signature proteins have `|rho_PLT| > 0.50`, do any NMF clusters or clinical symptom differences persist after restricting to one draw per donor, removing global-minimum (`1.781140`) floor imputations, and adjusting for platelet/handling covariates?
2. **Symptomatic vs asymptomatic `12`-month convalescents:** Because `C1QA`, `C1QB`, `C2`, `CFH`, `CFHR1`, and `F10` are elevated similarly in `0`-symptom recovered donors versus `HC` (`+0.61` to `+1.28 SD`), show no difference between symptomatic and asymptomatic `12`-month donors (`p = 0.167–0.916`), and shift significantly between the `SC` and `JYT` sub-cohorts at the same timepoint, what links them specifically to symptomatic Long COVID rather than collection/cohort effects?
3. **Healthy control demographics:** What were the age, sex, and blood-processing protocols of the `22` `HC` donors whose demographics were omitted from `JMV-97-e70203-s013.xlsx`?

---

## Exact Numbers & Reproduction

| Audit Check (`PXD054533` / `PMC11984345`, `442` Draws / `663` Proteins) | Live-Computed Result |
|---|---|
| Unique donors vs pooled plasma draws | **`226` unique donors** (`160` paired `JYT` + `44` longitudinal `SC` + `22` unannotated `HC`) across **`442` draws** |
| Global-matrix-minimum floor imputation (`1.781140`) | **`37,351 / 293,046` cells (`12.75%`)** across `424 / 663` proteins (`407` with `>= 2` ties) |
| Donor-grouped `5`-fold CV AUC predicting `"S3"` from QC alone | **`AUC = 0.9741`** (`PLT_score + frac_imputed` alone; `0.9738` with 6 QC metrics; `S1` `0.9450`) |
| Table S9 NMF signature proteins (`138` proteins) platelet coupling | **`114 / 138` (`82.6%`)** have `|rho_PLT| > 0.50` (`median |rho_PLT| = 0.684`) |
| Covariate-adjusted `S1/S2/S3` symptom links (`21` outcomes, `F1+F2`) | **`0 / 21` BH-FDR `< 0.05`** (`min q_S3_adj = 0.388`) |
| Non-imputed within-convalescent screens (`F1 n = 196`, `F2 n = 181`) | **`0 / 663` genuine proteins `q < 0.05`** in `F1/F2` Fatigue (`min q = 0.982 / 0.991`), Muscle Weakness (`0.925 / 0.424`), Multi-3-Sym (`0.559 / 0.886`); `CSF1R` non-imputed `MWU p = 0.988` |
| Headline complement/coagulation (`C1QA/B`, `C2`, `CFH`, `CFHR1`, `F10`) | Elevated in `0`-symptom recovered vs `HC` (`+0.61` to `+1.28 SD`); **null in `F2_AnySym vs Asymp` (`p = 0.167–0.916`)** |

### Run

```bash
python pxd054533-postcovid-plasma-subtypes/reproduce.py
# Optional: --cache-dir /path/to/cache
```
