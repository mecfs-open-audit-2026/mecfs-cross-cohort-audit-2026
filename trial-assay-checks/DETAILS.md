# Detailed Verification Notes — Trial-Endpoint, `DSQ-SF`, Pyridostigmine, and `CD27` Checks

Technical supplement to [README.md](README.md). All figures below are computed by
[`reproduce.py`](reproduce.py) directly from open supplements and ClinicalTrials.gov.

## 1. Continuous vs Dichotomized `SF-36 PF` (`RituxME`, n = 112 of 151)

- Source: Fluge et al., *PLOS ONE* (2024), DOI `10.1371/journal.pone.0307484`, `S3 File`
  (download filename `pone.0307484.s004.xlsx`; `S4 File` in the article is a study
  protocol). The 112 participants with `Trial == 1` are the six-year follow-up
  participants out of 151 originally randomized.
- Leave-one-arm-out prediction of concurrent 18-month daily step-count change (4,000
  person-level bootstrap resamples):
  - Continuous `ΔSF-36 PF`: 29.80% MSE reduction (95% CI -1.3% to 50.6%).
  - Binary >= 10-point gain: 6.72% (95% CI -22.1% to 26.5%).
  - Signed -1/0/+1 coding (`|Δ| >= 10`): 2.57%.
  - Continuous minus binary (>= 10) gap: 23.09 percentage points (95% CI 1.3 to 44.2).
- Across held-out trial centers:
  - Continuous `ΔSF-36 PF`: 23.33% (95% CI 0.6% to 40.5%).
  - Binary >= 10-point gain: 5.79% (95% CI -7.6% to 19.5%).
  - Signed -1/0/+1 coding: 6.12%.
  - Continuous minus binary (>= 10) gap: 17.54 percentage points (95% CI 0.8 to 31.6).
- **Dichotomization baseline (by construction):** Simulating a purely linear continuous
  relationship using the actual covariates and `ΔSF-36 PF` scores (4,000 runs, arm held
  out) yields an expected continuous-minus-binary gap of 13.2 percentage points (95%
  range -0.3 to 27.0; 8.1% of linear-truth simulations reach the observed 23.1-point
  gap). About half the observed gap is expected from dichotomizing alone.
- **Alternative binary cut-points (arm held out):** `>= 5`: 7.0%, `>= 10`: 6.7%,
  `>= 15`: 15.5%, `>= 20`: 22.1%, `>= 25`: 13.4%, `>= 30`: 12.1%, `>= 35`: 14.8%,
  `>= 40`: 13.0%, `>= 50`: 5.8%. The 10-point cutoff performed worse than most
  alternative thresholds.
- Concurrent step-change MSE reduction is not equivalent to randomized trial power.

## 2. DePaul `DSQ-SF` SPSS Syntax vs Written Prose (n = 499)

- Source: Jason & Sunnquist, *Front Pediatr* (2018), DOI `10.3389/fped.2018.00330`
  (`Data_Sheet_3.docx`), evaluated on Froehlich et al., *Medicina* (2021), DOI
  `10.3390/medicina57070646` (`OSF qkrwz`).
- The embedded `DSQ-SF` SPSS syntax codes `> 0` on all 14 of 14 Canadian items and all
  7 of 7 IOM items, whereas the other three data sheets (`DSQ-1`, `DSQ-2`, pediatric)
  code `>= 2`.
- Classification counts in Froehlich et al. (n = 499):
  - Released SPSS `> 0` rule: `SF_Canadian` = 499/499 (100.00%), `SF_IOM` = 499/499 (100.00%).
  - 2018 Canadian `>= 2` prose: 403/499 (80.76%; 19.24 percentage-point pure threshold gap).
  - 2018 IOM `>= 2` prose: 423/499 (84.77%; 15.23 percentage-point gap).
  - 2019 two-domain rule: 371/499 (74.35%).
  - 2026 revised prose: 331/499 (66.33%).

## 3. Systrom Acute Pyridostigmine Exercise RCT (`NCT03674541`, N = 45)

- Randomization sex split: an all-female active arm versus an imbalanced placebo
  sex split (6 male participants allocated solely to placebo; Fisher p = 0.0092).
- Primary repeat-CPET `ΔVO2peak` (drug minus placebo) reconstructed from posted
  stratum summaries:
  - Women only (23 vs 16 — an exclusion of male placebo recipients that the team states in
    the registry and a conference abstract, but which the published abstract does not mention
    and the September 2020 analysis plan did not foresee): +13.3 vs -40.3 mL/min -> +53.6
    [95% CI +1.9, +105.3] mL/min, Welch p = 0.043.
  - All randomized (23 vs 22, ITT combining female and male placebo strata via within-
    plus between-stratum variance; male placebo +111.8 +/- 65.0 SE): +13.3 vs +1.2
    mL/min -> +12.1 [95% CI -49.4, +73.6] mL/min, Welch p = 0.690.
- Secondary endpoints across all 45 randomized participants:
  - Peak RAP: +0.664 [-0.400, +1.727] mm Hg (p = 0.2141).
  - Peak cardiac output: +0.045 [-0.635, +0.726] L/min (p = 0.8932).
  - Peak Borg fatigue: +0.427 [-0.233, +1.087] pts (p = 0.1981).
  - Peak-minus-rest RAP contrast (+1.436 [+0.086, +2.787] mm Hg, p = 0.0377) decomposes
    into +0.66 at peak and -0.77 mm Hg at rest; peak-minus-rest CO (+0.936 [-0.705,
    +2.578] L/min, p = 0.2564) decomposes into +0.05 at peak vs -0.89 L/min at rest.

## 4. `SomaScan 5412-53` (`CD27`) Cross-Mapping (Eldjarn 2023 & Kadoorie 2025)

- Sources: Eldjarn et al., *Nature* (2023), DOI `10.1038/s41586-023-06563-x` (`ST6`,
  `ST19`, `ST29`); China Kadoorie Biobank paired plasma, *Nature Communications* (2025),
  DOI `10.1038/s41467-025-56935-2` (reproduced in [`../somascan-aptamer-checks/`](../somascan-aptamer-checks/)).
- **`ST6` cross-platform correlation:** `SeqId.5412-53` (annotated `CD27`) correlates
  with Olink `CD27` at Spearman rho = -0.031 (p = 0.239, SMP-normalized) and **+0.078**
  (p = 0.003, non-SMP). Across all 2,023 matched pairs in `ST6`, 672 (33.2%) correlate
  below 0.1.
- **Published source disclosures:** Eldjarn et al. already assign `5412_53` confidence
  tier 3 (lowest confidence, no cis pQTL) in `ST29`, and Supplementary Data 1 of the
  China Kadoorie Biobank paper (*Nat Commun* 2025) already publishes the +0.025
  correlation between `5412-53` and Olink `CD27`.
- **`ST19` single-locus trans signal:** All 14 genetic association variants for `5412_53`
  sit at one trans locus (`chr3_395`, coding annotations `FETUB`, `HRG`, `KNG1`) with
  zero cis signals near `CD27` on chromosome 12. Across the surrounding 1.4 Mb window
  (`chr3:185.9–187.3 Mb`, covering the `HRG`/`KNG1`/`AHSG`/`FETUB` gene cluster), 170
  distinct aptamer assays share a signal. Thus the Eldjarn locus casts doubt on the
  `CD27` annotation without uniquely naming `HRG`.
- **Specific HRG link and biochemical limit:** Paired China Kadoorie Biobank plasma
  (n = 3,976) links `5412-53` specifically to `HRG` (+0.920 with SomaScan `4996-66`
  `HRG`, +0.412 [rank 1 of 2,168] with Olink `HRG`, vs +0.025 with Olink `CD27`).
  Correlation and genetics suggest what a reagent tracks, but do not prove physical
  binding without direct biochemical verification.
