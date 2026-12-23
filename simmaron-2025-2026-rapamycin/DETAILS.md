# Detailed Verification Notes: Simmaron Research (2025 & 2026) Rapamycin Trials

Complete raw-file verification numbers supporting [README.md](README.md).
Research use only; not clinical advice.

## Publications and Public Mendeley Data

- **Phase I (Oct 2025):** Ruan et al., *Journal of Translational Medicine*
  2025;23:1066, DOI
  [`10.1186/s12967-025-07213-8`](https://doi.org/10.1186/s12967-025-07213-8)
  ([`PMC12538759`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12538759/));
  Mendeley Data [`10.17632/k78d4cgcyx.1`](https://doi.org/10.17632/k78d4cgcyx.1)
  (`data_availability_ready.prism`, Phase I raw GraphPad Prism 10 IPD and JSON
  analyses).
- **Phase II (Jul 10, 2026):** Gile, Kaufman, Gottschalk & Roy, *Journal of
  Translational Medicine* 2026, DOI
  [`10.1186/s12967-026-08575-3`](https://doi.org/10.1186/s12967-026-08575-3)
  ([`PMC13374298`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13374298/),
  `NCT06257420`); Mendeley Data
  [`10.17632/tkgms4pmdz.3`](https://doi.org/10.17632/tkgms4pmdz.3)
  (`Revised and Updated Raw Data_06032026.zip`, Phase II GraphPad Prism 11
  files, `Purine Metabolites Analysis.pdf`, and
  `JTM Review Response_Final_6.2.26.docx`).

## Part 1 — Phase I Pilot (`PMC12538759`, Mendeley `k78d4cgcyx.1`)

1. **Uncontrolled design and declared two-stage BKY FDR (`results.json`):**
   Without a control arm, 21 of 23 open-label scales fall below p < 0.05
   unadjusted or under standard Benjamini-Hochberg (13 of 23 under Holm
   correction). The authors declared and applied two-stage BKY as designed
   (m = 23, `m0_hat = 2` assuming independence, P-threshold = 0.5238), yielding
   q = 0.0101 for `SF-36 Bodily Pain` (raw p = 0.1054) and q < 0.05 for 7
   Dunnett p = 0.0509–0.0944 endpoints. That q-value applies to the 22-test
   discovery set under independence rather than to each individual p > 0.05
   scale; under standard Benjamini-Hochberg, 0 of 8 of those p > 0.05 items
   pass.
2. **Undisclosed LOCF copy-paste (`PCS` / `MCS`):** 5 T3 dropouts with `NaN` on
   `PF` have exact T2 values duplicated into T3 (`PCS` 5 of 5, `MCS` 5 of 5),
   increasing T3 N from 40 to 45.
3. **Four incompatible responder breakdowns (n = 40 completers):** 95%
   (Introduction), 10/24/6 (Results), 17/18/5 (Discussion), and
   "Twenty (17)/Nine (18)/eleven (5)" (Supp Fig 3) — alongside an undefined
   intermediate MCID zone in recomputed responder tiers.
4. **Biomarker split (`pSer258-ATG13` vs `BECLIN-1`):**
   - `pSer258-ATG13`: target engagement confirmed (87.5% dropped,
     `Δlog2 = -2.58`, p = 2.86e-6), while 0 of 21 clinical scales survive
     BH-FDR (min q = 0.6955; `sss_pem` LOO max p = 0.0920), and `ΔBECLIN-1` vs
     `ΔpSer258-ATG13` is null (rho = +0.168, p = 0.3584).
   - Surviving `Δlog2(BECLIN-1)` correlations (6 of 21 pass BH-FDR q < 0.05
     and LOO max p <= 0.0315): `sss_oi` (rho = -0.590, q = 0.0127, LOO =
     0.0020), `mdf_pf` (-0.484, q = 0.0402), `sss_sleep` (-0.484, q = 0.0402),
     `mh` (+0.467, q = 0.0402), `mdf_ra` (-0.465, q = 0.0402), and `bas_result`
     (+0.444, q = 0.0431, LOO = 0.0315).

## Part 2 — Phase II Purine Study (`PMC13374298`, Mendeley `tkgms4pmdz.3`)

1. **Clearances vs Phase I:** 0 exact 4-decimal baseline `PCS` matches (70 vs
   76 unique values, confirming a de novo cohort) and 0 undisclosed PCS-only T3 LOCF
   rows.
2. **Omitted daily step-count subset (`JTM Review Response_Final_6.2.26.docx`):**
   Verbatim author quote extracted live: *"Average daily step counts were
   submitted by some participants; however, there were no significant changes
   in participants daily step counts."* Completely omitted from the published
   paper. Mixed wearable devices do not account for within-person change;
   because raw step counts are absent from the deposit, this establishes no
   significant change in a subset of unknown size rather than bounding the
   exact effect size.
3. **Two-stage BKY FDR on p >= 0.05 endpoints (`PMC13374298` Tables 5 & 6,
   32 endpoints):** 6 raw p >= 0.05 endpoints receive `*q < 0.05` under
   two-stage BKY while all 6 fail plain BH-FDR (q = 0.088–0.177):
   - `MFI Reduced Motivation`: p = 0.160 -> BKY q = 0.0441
   - `FUNCAP Home`: p = 0.112 -> BKY q = 0.0441
   - `Personal Hygiene`: p = 0.1019 -> BKY q = 0.0428
   - `SF-36 MCS`: p = 0.084 -> BKY q = 0.0360
   - `SF-36 RP`: p = 0.069 -> BKY q = 0.0290
   - `Emotional Well-being`: p = 0.069 -> BKY q = 0.0376
   Responder counts sum to fewer than the stated 65 completers, and raw Prism
   T3 sample sizes vary across questionnaires (`BAS`, `SF-36`, `FACIT`).
4. **Plasma purine LC-MS validation (`Purine Metabolites Analysis.pdf` and
   `Purine LCMS data.prism`):**
   - 0 of 6 spike recoveries (250 ppb) fall within FDA 85–115% (individual
     range -257.5% to +2,641.7%). True means: `IMP BSL` = 249.7%, `IMP T3` =
     83.9%, `XMP BSL` = 157.2%, `XMP T3` = 185.4%, `HPX BSL` = 471.0%,
     `HPX T3` = 1,576.4%.
   - Exact +500 ppb arithmetic error: (804.092 + 266.237) / 2 = 535.1645 was
     written in the PDF as 1035.1645, turning 249.7% into published 49.7%.
   - Validation PDF concludes *"Recovery is not reliable"*, whereas published
     Table 3 labels >100% recoveries `"reliable (> 100%)"`.
   - Raw Prism holds fewer paired samples for `HXMP+bar` (paired p = 0.047015,
     LOO max p = 0.1116, unpaired p = 0.2593, 28.6% of readings above the
     1,000 ppb ceiling) and `IMP`/`XMP` than the stated N = 9. Methods confirm
     unspun `K2EDTA` whole-blood tubes were shipped overnight via FedEx
     (12–24 h), causing ex-vivo red-cell hypoxanthine/IMP leakage (cited in
     the paper's own Ref [45]).
5. **Multi-assay pseudoreplication (`Fig 3` Seahorse and `Fig 4N` `IMPDH`):**
   - **Seahorse `Fig 3B-C`:** Enters 269–270 technical plate wells (`HC` = 90,
     `BSL` = 108–109, `T1` = 32, `T3` = 39) into ANOVA instead of 48
     subject-timepoints. At the subject level in `Fig 3F-K` (20 `BSL`, 10 `T1`,
     8 `T3` across 25 unique subjects), open-label Reserve Capacity still
     increased (`BSL` -2.25 -> `T1` +2.83 -> `T3` +16.20; subject ANOVA
     F = 9.12, p = 0.0006).
   - **Seahorse `Fig 3F-K` longitudinal pooling:** Timepoint-demeaning across
     38 longitudinal observations in 25 subjects attenuates 4 of 5 testable
     clinical correlations to null (`SSS PEM` p = 0.0019 -> 0.661, `Fatigue`
     p = 0.291, `Sleep` p = 0.340, `OI` p = 0.153; `MFI` p = 0.0433).
   - **`IMPDH` `Fig 4N`:** Contains fewer subjects per group than the stated
     N = 6, with repeated kinetic reads (60–81 min) entered as independent
     observations. True subject-level ANOVA is non-significant (F = 2.87,
     p = 0.1333; `BSL` vs `HC` p = 0.2639), compared to the pseudoreplicated
     repeated-reads ANOVA (F = 26.51, p = 2.87e-9).
