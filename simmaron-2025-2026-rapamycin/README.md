# Simmaron Research (2025 & 2026) — Low-Dose Rapamycin Phase I & Phase II ME/CFS Trials Audit

- **Publications:**
  - **Phase I (Oct 2025):** Ruan et al., *Journal of Translational Medicine* 2025;23:1066, DOI [`10.1186/s12967-025-07213-8`](https://doi.org/10.1186/s12967-025-07213-8) ([`PMC12538759`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12538759/))
  - **Phase II (Jul 10, 2026):** Gile, Kaufman, Gottschalk & Roy, *Journal of Translational Medicine* 2026, DOI [`10.1186/s12967-026-08575-3`](https://doi.org/10.1186/s12967-026-08575-3) ([`PMC13374298`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13374298/), `NCT06257420`)
- **Public Upstream Raw Data (Live-Downloaded by `reproduce.py`):**
  - Mendeley Data [`10.17632/k78d4cgcyx.1`](https://doi.org/10.17632/k78d4cgcyx.1) (`data_availability_ready.prism`, Phase I raw GraphPad Prism 10 IPD & JSON analyses).
  - Mendeley Data [`10.17632/tkgms4pmdz.3`](https://doi.org/10.17632/tkgms4pmdz.3) (`Revised and Updated Raw Data_06032026.zip`, Phase II raw GraphPad Prism 11 files, `Purine Metabolites Analysis.pdf`, and `JTM Review Response_Final_6.2.26.docx`).
  - Full-text JATS XMLs of `PMC12538759` & `PMC13374298` (NCBI PMC OA S3 / E-utilities).

**Bottom line:** Both uncontrolled open-label trials suffer severe statistical, reporting, and bioanalytical failures proven directly in the authors' own public Mendeley raw files — **yet both also contain genuine surviving biological signals that justify (rather than replace) a rigorous blinded placebo-controlled RCT**:
- **Phase I (2025):** Adaptive BKY FDR set **`P-threshold = 0.5238`** (promoting null SF-36 Bodily Pain `raw p = 0.1054` into `*q = 0.0101` + 7 null Dunnett p-values `0.0509–0.0944` into `*q < 0.05`); `5/5` T3 dropouts had T2 `PCS`/`MCS` silently copy-pasted as LOCF (`40 → 45`); `4` mutually contradictory responder counts appear for the same `40` completers; and `pSer258-ATG13` correlates with **`0/21`** clinical scales after BH-FDR (`min q = 0.695`) and shows **zero correlation with `ΔBECLIN-1` (`rho = +0.168, p = 0.358`)**. **Genuine surviving lead:** `pSer258-ATG13` dropped in `28/32 (87.5%, p = 2.86 × 10⁻⁶)` (confirming target engagement), and **`Δlog2(BECLIN-1)` survives strict BH-FDR (`q < 0.05`) AND leave-one-out robustness (`LOO max p ≤ 0.0315`) across `6 / 21` clinical scales** (`sss_oi rho = -0.590, q = 0.0127`)!
- **Phase II (Jul 2026):** Although Phase II enrolled a **genuinely de novo cohort (`0` baseline PCS overlap)** without Phase I's silent PCS LOCF bug and showed an open-label subject-level PBMC Reserve Capacity increase (`p = 0.0006`), the public Mendeley archive reveals: (1) **admitted omission of null objective daily step counts** verbatim in `JTM Review Response_Final_6.2.26.docx`; (2) **6 non-significant raw `p = 0.069–0.160` PRO endpoints promoted to bold `*q < 0.05`** via BKY FDR; (3) **complete plasma purine LC-MS assay failure (`0/6` spike recoveries passing FDA `85–115%`, `-257.5%` to `+2,641.7%` individual, exact `+500 ppb` IMP arithmetic blunder turning `249.7%` into `49.7%`, PDF concluding `"Recovery is not reliable"` vs Table 3 `"reliable (> 100%)"`, raw Prism `HPX N = 7` [`LOO max p = 0.112`] & `IMP/XMP N = 8` NOT `N = 9`, from unspun `K2EDTA` tubes shipped overnight via FedEx)**; and (4) **multi-assay pseudoreplication** (`269–270` Seahorse technical wells entered into ANOVA; `38` longitudinal points across `25` subjects where timepoint-demeaning collapses `4/5` clinical correlations, `PEM p = 0.661`; and IMPDH `N = 3/group` NOT `N = 6` × `8` kinetic reads where true `n = 3` ANOVA is **`F = 2.87, p = 0.133` NS** vs pseudoreplicated `p = 2.87 × 10⁻⁹`)!

---

## Live-Reproduced Findings (`python simmaron-2025-2026-rapamycin/reproduce.py`)

### Part 1 — Phase I Pilot (`PMC12538759`, Mendeley `k78d4cgcyx.1`)
1. **BKY Adaptive FDR (`results.json`):** `m = 23, m₀_hat = 2`, **`P-threshold = 0.5238`** → shrinks `SF-36 Bodily Pain` (`raw p = 0.1054`) `10.5×` to **`*q = 0.0101`** (`discovery = True`), and promotes `7` null Dunnett `p = 0.0509–0.0944` to `*q < 0.05`.
2. **Silent LOCF Copy-Paste (`PCS` / `MCS`):** `5` T3 dropouts with `NaN` on `PF` have exact T2 values duplicated into T3 (`PCS = 5/5`, `MCS = 5/5`), inflating T3 `N` from `40 → 45`.
3. **Four Incompatible Responder Breakdowns (`n = 40` completers):** `38/40` (Intro), `10/24/6` (Results), `17/18/5` (Discussion), `"Twenty (17)/Nine (18)/eleven (5)"` (Supp Fig 3) — vs recomputed MCID counts (`18` `≥2R`, `11` undefined `1R` gap, `8` partial, `3` non-responder).
4. **Biomarker Split (`pSer258-ATG13` Null vs Genuine `BECLIN-1` Survivor):**
   - `pSer258-ATG13`: target engagement confirmed (`28/32 = 87.5%` dropped, `Δlog2 = -2.58, p = 2.86 × 10⁻⁶`), **but `0 / 21` clinical scales survive BH-FDR (`min q = 0.6955`, `sss_pem LOO max p = 0.0920`)**, and `ΔBECLIN-1` vs `ΔpSer258-ATG13` is null (`rho = +0.168, p = 0.3584`).
   - **Genuine `Δlog2(BECLIN-1)` signal (`6 / 21` BH-FDR `q < 0.05` AND `LOO max p ≤ 0.0315`):** `sss_oi` (`rho = -0.590, q = 0.0127, LOO = 0.0020`), `mdf_pf` (`-0.484, q = 0.0402`), `sss_sleep` (`-0.484, q = 0.0402`), `mh` (`+0.467, q = 0.0402`), `mdf_ra` (`-0.465, q = 0.0402`), and `bas_result` (`+0.444, q = 0.0431, LOO = 0.0315`).

### Part 2 — Phase II Purine Study (`PMC13374298`, Mendeley `tkgms4pmdz.3`)
1. **Honest Clearances vs Phase I:** `0` exact 4-decimal baseline `PCS` matches (`70` vs `76` unique → de novo cohort); `0` silent PCS-only T3 LOCF rows.
2. **Concealed Null Objective Daily Step Counts (`JTM Review Response_Final_6.2.26.docx`):** Verbatim author quote extracted live: *"Average daily step counts were submitted by some participants; however, there were no significant changes in participants daily step counts."* Completely omitted from the published paper.
3. **Repeated BKY FDR Promotion (`PMC13374298` Tables 5 & 6, `32` endpoints):** **`6` non-significant raw `p ≥ 0.05` endpoints** promoted to bold `*q < 0.05` (`MFI Reduced Motivation p = 0.160 → q = 0.0441 [3.63×]`, `FUNCAP Home 0.112 → 0.0441`, `Personal Hygiene 0.1019 → 0.0428`, `SF-36 MCS 0.084 → 0.0360`, `RP 0.069 → 0.0290`, `Emotional Well-being 0.069 → 0.0376`; all `true BH q = 0.088–0.177` NS). Plus responder sum `26 + 31 + 5 = 62 ≠ 65` claimed completers (raw Prism T3 `n = 59` BAS, `60` SF-36, `63` FACIT).
4. **Catastrophic LC-MS Analytical Failure + `+500 ppb` Arithmetic Blunder (`Purine Metabolites Analysis.pdf` & `Purine LCMS data.prism`):**
   - **`0 / 6` spike recoveries (`250 ppb`) pass FDA `85–115%`** (individual range **`-257.5%` to `+2,641.7%`**; true means: `IMP BSL = 249.7%`, `IMP T3 = 83.9%`, `XMP BSL = 157.2%`, `XMP T3 = 185.4%`, `HPX BSL = 471.0%`, `HPX T3 = 1,576.4%`).
   - **Exact `+500 ppb` arithmetic error:** `(804.092 + 266.237) / 2 = 535.1645` was written in the PDF as `1035.1645`, converting `249.7%` into published `49.7%`.
   - **Direct contradiction of own validation PDF:** PDF concludes *"Recovery is not reliable"*, yet published Table 3 labels `>100%` recoveries `"reliable (> 100%)"`.
   - **Raw Prism IPD & pre-analytical artifact:** Raw `HXMP+bar` has **`N = 7`** (NOT `9`; `paired p = 0.047015`, **`LOO max p = 0.1116`**, `unpaired p = 0.2593`, `4/14` values `> 1,000 ppb` ceiling) and `IMP`/`XMP` have **`N = 8`** (NOT `9`); Methods confirms unspun `K2EDTA` whole-blood tubes were shipped overnight via FedEx (`12–24 h`), causing massive ex-vivo RBC hypoxanthine/IMP leakage (documented by their own Ref [45]).
5. **Multi-Assay Pseudoreplication (`Fig 3` Seahorse & `Fig 4N` IMPDH):**
   - **Seahorse `Fig 3B–C`:** Enters **`269–270` technical plate wells** (`HC = 90, BSL = 108–109, T1 = 32, T3 = 39`) directly into ANOVA instead of `48` subject-timepoints. *(Honest nuance: at the true subject level in `Fig 3F–K` [`20` BSL, `10` T1, `8` T3 across `25` unique subjects], open-label Reserve Capacity still rose `BSL -2.25 → T1 +2.83 → T3 +16.20`, subject ANOVA `F = 9.12, p = 0.0006`.)*
   - **Seahorse `Fig 3F–K` longitudinal pooling:** Timepoint-demeaning collapses **`4 / 5`** testable clinical correlations to null (`SSS PEM p = 0.0019 → 0.661`, `Fatigue p = 0.291`, `Sleep p = 0.340`, `OI p = 0.153`; `MFI p = 0.0433`).
   - **IMPDH `Fig 4N`:** Contains **`N = 3/group`** (NOT `N = 6`) × `8` kinetic reads (`60–81 min`). True `n = 3/group` ANOVA is **NON-SIGNIFICANT (`F = 2.87, p = 0.1333`; `BSL vs HC p = 0.2639`)** vs pseudoreplicated `24`/group ANOVA **`F = 26.51, p = 2.87 × 10⁻⁹`**!

---

## Run

```bash
python simmaron-2025-2026-rapamycin/reproduce.py
```
