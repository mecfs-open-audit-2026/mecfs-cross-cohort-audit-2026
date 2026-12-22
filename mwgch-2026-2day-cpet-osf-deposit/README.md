# Bomans et al. (*PLOS ONE* 2026; `PMC13367738` / `OSF:mwgch`) — 2-Day CPET vs. 2-Day 6MIST PEM Open-Data Verification & OSF Deposit Curation Audit

> **Research use only — not clinical advice.** This module verifies statistical and data-curation properties of a published physiological dataset; it does not diagnose, treat, or provide medical guidance.

- **Publication:** Bomans, Michotte, El M'Rabet, Jimenez Garcia, Leemans, Janssens, Hanon, De Waele, & Beckwée, *"Agreement and reliability between the two-day 6-minute incremental step test and two-day cardiopulmonary exercise test in post COVID-19 condition for assessing post-exertional malaise: The REVEAL-study"*, *PLOS ONE* (Jul 14, 2026), DOI [`10.1371/journal.pone.0353132`](https://doi.org/10.1371/journal.pone.0353132) ([`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/)).
- **Trial Registration:** [`NCT06933017`](https://clinicaltrials.gov/study/NCT06933017) (Universitair Ziekenhuis Brussel; cross-over comparison of 2-day CPET vs 2-day 6-minute incremental step test [6MIST] with 4-week washout in `N = 25` adults with post-COVID-19 condition and PEM; `n = 24` CPET `ΔVO2peak`, `n = 21` 6MIST `ΔVO2peak` and paired agreement sample).
- **Public Upstream Data (Auto-Downloaded Live, `~17–45 s` cold):** All six deposited Excel workbooks resolved live via the OSF API v2 for [`https://doi.org/10.17605/OSF.IO/MWGCH`](https://doi.org/10.17605/OSF.IO/MWGCH) (`Data_DSQPEM.xlsx`, `Data_LFOparameters_REVEAL.xlsx`, `Datasheet_VO2_deltas_CPET_6MIST.xlsx`, `Datasheet_RPE_alledeltas_ABS_REL.xlsx`, `Datasheet_RPFS_deltas_ABS_REL.xlsx`, `Datasheet_LIKERT_deltas_ABS_REL.xlsx`) plus live-parsed `Table 4` from [`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/) JATS XML. Zero participant identifiers or single-person extreme values are printed.

---

## Plain-English Summary

This module is a **constructive open-data verification and deposit-curation audit** of a transparently reported physiological study. Bomans et al. (*PLOS ONE*, Jul 14, 2026) tested whether a simpler two-day 6-minute incremental step test (`6MIST`) with wearable metabolic sensors could replace the gold-standard two-day cardiopulmonary exercise test (`CPET`) for assessing post-exertional malaise (`PEM`) in post-COVID-19 condition (`N = 25`, `n = 21` paired). The authors **honestly reported a negative primary finding** — contrary to their hypothesis, two-day `6MIST` showed near-zero agreement with two-day `CPET` on `ΔVO2peak` (`ICC(3,1) = 0.012`, limits of agreement `-844.21` to `+998.06 mL/min`) and neither protocol produced a statistically significant mean Day-1 to Day-2 `VO2peak` decline (while two-day `CPET` peak wattage decreased from `150.0` to `141.4 W`, Wilcoxon `p = 0.009`). They also transparently disclosed retrospective trial registration, non-randomized sequence allocation due to scheduling constraints, lack of a formal a priori power calculation, submaximal effort in some participants, and pre-CPET spirometry asymmetry.

Independently re-computing every published `Table 4` agreement metric directly from the deposited OSF `mwgch` workbooks verifies that **all `13 / 13` published rows reproduce to `<= 0.0005` on `ICC(3,1)`** (`11 / 13` directly from their labeled OSF columns, plus both mislabeled `RPFS` relative rows once the missing `Δ1 Relative` series is rebuilt from the same row of the same sheet), confirming the paper's core scientific conclusions. At the same time, the audit identifies **four concrete, easily fixable data-curation and reporting items** for an OSF v2 update:

1. **OSF `Datasheet_RPFS_deltas_ABS_REL.xlsx` column misalignment (all `13 / 13` published rows still reproduce):**
   - The columns labeled `Delta1_CPET_REL` and `Delta1_6MIST_REL` in the OSF Excel file actually contain the **`RPFS Δ2 Relative`** series, reproducing published Table 4 `RPFS Δ2 Relative` to 3 decimal places (`ICC(3,1) = 0.569 [0.193, 0.800]`, `SEM = 0.32`, `Bias = +0.147 ± 0.45`, `LoA -0.74 to +1.04`). Dividing `Delta2_ABS / Delta1_REL` recovers valid `0–10` baseline RPFS scores on `100%` of rows (`CPET` mean `5.49 ± 1.94`, identical to Table 3's `5.49 ± 1.94`; `6MIST` mean `6.30 ± 1.49` across `n = 21` vs Table 3 `6.01 ± 1.98`), whereas treating `Delta1_REL` as true `Δ1` yields `0–10` baselines in only `2/25` CPET and `1/21` 6MIST rows.
   - Using that same-row implied baseline (`Baseline = Delta2_ABS / Delta1_REL`), **rebuilding the missing `RPFS Δ1 Relative` series (`Delta1_ABS / Baseline`) directly from the same sheet reproduces published Table 4 `RPFS Δ1 Relative` exactly**: `n = 21`, **`ICC(3,1) = 0.245 [-0.198, 0.605]`**, `SEM = 0.42`, `Bias = -0.294 ± 0.600`, `LoA = -1.47 to +0.88` (published: `0.245 [-0.198, 0.605]`, `SEM = 0.42`, `Bias = -0.30 ± 0.60`, `LoA -1.47 to +0.88`). Thus **all `13 / 13` Table 4 rows reproduce**.
   - Meanwhile, the columns labeled `Delta2_CPET_REL` and `Delta2_6MIST_REL` hold values on the scale of raw questionnaire-mean score differences (`19/24` CPET and `21/22` 6MIST are exact multiples of `1/22` or `1/21`; means `-0.99 ± 1.72` and `-0.30 ± 2.39`), but they do not correspond to this sheet's own differences (`0/24` and `0/22` matches against `Delta2_ABS`, `r = -0.17, -0.07`; nor `Delta1_ABS` or `Delta1+Delta2`); we could not identify them. Running `ICC(3,1)` directly on those OSF columns yields **`-0.450 [-0.733, -0.034]` (`Spearman rho = -0.551, p = 0.0097`)** instead of published `+0.569`. The authors' companion Bland–Altman plots (`BA_RPFS_ABS_REL.docx`) match the published values, so the problem appears confined to the deposited sheet.
2. **Unlinked sheets and omitted raw Day 1 / Day 2 measurements (`4 / 6` OSF workbooks):** `Data_DSQPEM.xlsx` (which populates severity/frequency for `21` and `22` of `25` rows) and `Data_LFOparameters_REVEAL.xlsx` include participant IDs, whereas all four exercise/PEM delta sheets (`VO2`, `RPE`, `RPFS`, `LIKERT`) omit participant IDs and raw Day 1 / Day 2 measurements (and `CPET` peak wattage is not deposited), preventing secondary researchers from linking baseline `DSQ-PEM` or spirometry to Day-2 `VO2peak` drop without assuming unverified row alignment.
3. **One-tailed vs. two-tailed `ΔVO2peak` paired `t`-test p-values:** Methods state *"a paired t-test (two-tailed) was used"* (and explain the direction of subtraction by noting *"we expected the objective scores to decrease over time"*), whereas Results report `CPET p = 0.089` and `6MIST p = 0.361`. Exact **two-tailed** paired `t`-tests on the deposited OSF deltas give **`p = 0.1775`** (`t = +1.3910, n = 24`, Wilcoxon `p = 0.1515`) for 2-day CPET (`+53.17 ± 187.25 mL/min, 95% CI [-25.90, +132.24]`; `16/24 [66.7%]` declined vs `8/24 [33.3%]` increased) and **`p = 0.7224`** (`t = -0.3602, n = 21`, Wilcoxon `p = 0.7854`) for 2-day 6MIST (`-34.49 ± 438.79 mL/min, 95% CI [-234.23, +165.24]`). Because the 6MIST mean rose, a directional one-sided test for decline would give `p = 0.6388` (not `0.361`); the printed values equal the smaller tail in both tests (`0.0888`, `0.3612`), probably read from the one-sided column. Table 3 already reports correct two-sided 95% intervals (both crossing zero), and the conclusions do not change.
4. **Two minor Table 4 Bias sign typos & leave-one-out sensitivity in `RPFS Δ2 Relative`:** Published Table 4 prints `RPFS Δ1 Absolute Bias = +0.73` despite `LoA -3.60 to +2.13` (midpoint `-0.735`, matching OSF `-0.734`) and `Likert Δ2 Relative Bias = -0.02` despite `LoA -1.42 to +1.45` (midpoint `+0.015`, matching OSF `+0.016`). For `RPFS Δ2 Relative` (`ICC(3,1) = 0.569`, `Spearman rho = +0.338, p = 0.1344`), leaving out each of the `21` pairs in turn gives **`0.555` to `0.659`** (`20 / 21 >= 0.555`, median `0.570`), except for one pair without which `ICC(3,1)` falls to **`0.073 [-0.372, 0.490]`** (`Spearman rho = +0.233, p = 0.3227`). The absolute version of the same outcome (`RPFS Δ2 Absolute`, `0.513`) is more stable across all `23` omissions (`0.406` to `0.599`).

---

## What Is Verified vs. What Remains Open

- **Verified directly from OSF `mwgch` workbooks and `PMC13367738` JATS XML:**
  - **All `13 / 13` Table 4 metrics reproduce to `<= 0.0005` on `ICC(3,1)`:** `11 / 13` match directly from their labeled OSF columns (`VO2peak` `0.012`, `Bias = +76.92`, `LoA -844.21 to +998.06 mL/min`, `Spearman rho = +0.174, p = 0.451`; all `4 / 4` Borg `RPE` rows `0.511, 0.518, 0.715, 0.613`; all `4 / 4` neuromuscular `Likert` rows `0.180, -0.070, 0.340, 0.027`; both absolute `RPFS` rows `0.498, 0.513`). In `Datasheet_RPFS_deltas_ABS_REL.xlsx`, OSF `Delta1_REL` reproduces published `RPFS Δ2 Relative` (`0.569`, `Bias = +0.147`, `LoA -0.74 to +1.04`, implied baseline means `5.49 ± 1.94` CPET and `6.30 ± 1.49` 6MIST), and rebuilding `Delta1_ABS / (Delta2_ABS / Delta1_REL)` from the same sheet reproduces published `RPFS Δ1 Relative` (`n = 21, ICC = 0.245 [-0.198, 0.605], SEM = 0.42, Bias = -0.294 ± 0.600, LoA -1.47 to +0.88`).
  - **Unidentified `Delta2_REL` columns:** OSF `Delta2_REL` sits on the `1/22` or `1/21` questionnaire-mean grid (`19/24` CPET, `21/22` 6MIST; means `-0.99 ± 1.72` and `-0.30 ± 2.39`), matches this sheet's `Delta2_ABS` in `0/24` and `0/22` rows (`r = -0.17, -0.07`), and yields `ICC(3,1) = -0.450` (`rho = -0.551, p = 0.0097`).
  - **2-Day CPET & 6MIST `ΔVO2peak` (`n = 24` / `n = 21`):** CPET `+53.17 ± 187.25 mL/min` (`95% CI [-25.90, +132.24]`, two-tailed `p = 0.1775`, Wilcoxon `p = 0.1515`, smaller-tail `0.0888`; `16/24 [66.7%]` declined); 6MIST `-34.49 ± 438.79 mL/min` (`95% CI [-234.23, +165.24]`, two-tailed `p = 0.7224`, directional decline `p = 0.6388`, smaller-tail `0.3612`). Table 3 CIs are two-sided; conclusions do not change.
  - **Table 4 Bias sign typos & LOO range:** `RPFS Δ1 ABS` (`+0.73` vs `-0.734`) and `Likert Δ2 REL` (`-0.02` vs `+0.016`) confirmed by Table 4's own LoA midpoints. `RPFS Δ2 Relative` LOO spans `0.555–0.659` across `20/21` omissions and drops to `0.073 [-0.372, 0.490]` without one pair (`RPFS Δ2 Absolute`: `0.406–0.599`).
- **Remains open (not testable from the current OSF deposit):**
  - **Day-2 CPET peak wattage decline (`150.0` vs `141.4 W`, Wilcoxon `p = 0.009`):** Individual Day-1 and Day-2 wattage values (and ventilatory-threshold / RER maximal-effort flags) are not deposited on OSF, so wattage reproducibility and effort-stratified sensitivity checks remain open.
  - **Baseline predictors of Day-2 `VO2peak` decline:** Without linked data across workbooks (and with `DSQ-PEM` severity/frequency populated for `21` and `22` of `25` rows), whether baseline PEM burden or pulmonary function correlates with Day-2 `VO2peak` drop cannot be safely tested.

## Specific Questions for Authors / Reviewers

1. **OSF `mwgch` v2 update for `Datasheet_RPFS_deltas_ABS_REL.xlsx`:** Since all 13 Table 4 rows reproduce once the `RPFS` relative series are reconstructed, could the authors upload a corrected version of `Datasheet_RPFS_deltas_ABS_REL.xlsx` moving the current `Delta1_REL` columns to `Delta2_REL` and restoring the `Delta1_REL` columns matching Table 4 (`ICC = 0.245, Bias = -0.30`) and `BA_RPFS_ABS_REL.docx`?
2. **Linked analyses & Day-2 wattage:** Because the cohort comprises `25` participants from one hospital, could the authors share linked data (including raw Day 1 / Day 2 `VO2peak`, peak wattage, RER, and ventilatory-threshold measurements) under controlled access, or run baseline-predictor / effort-stratified sensitivity analyses themselves?
3. **Minor Table 4 & Results text errata:** Could the authors confirm whether `p = 0.089` (CPET) and `p = 0.361` (6MIST) were read from the one-sided p-value column (two-tailed `p = 0.1775` and `p = 0.7224`; Table 3 CIs are already two-sided), and note the sign typos on Table 4 Bias for `RPFS Δ1 Absolute` (`-0.73` vs `+0.73`) and `Likert Δ2 Relative` (`+0.02` vs `-0.02`)?

---

## Exact Numbers & Reproduction

### Side-by-Side Table 4 Verification (`PMC13367738` XML vs. OSF `mwgch`)

| Metric | Paired `n` | Paper `ICC(3,1)` | OSF `ICC(3,1)` | `\|Δ ICC\|` | Paper Bias | OSF Bias | OSF `95% LoA` | Verification Status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `VO2peak` (`ΔD1−D2`, mL/min) | `21` | `+0.012` | `+0.012` | `0.0003` | `+76.92` | `+76.922` | `[-844.21, +998.06]` | **EXACT MATCH** |
| `RPE Δ1 Absolute` | `22` | `+0.511` | `+0.511` | `0.0004` | `-2.50` | `-2.500` | `[-8.10, +3.10]` | **EXACT MATCH** |
| `RPE Δ1 Relative` | `22` | `+0.518` | `+0.518` | `0.0004` | `-0.22` | `-0.217` | `[-0.84, +0.41]` | **EXACT MATCH** |
| `RPE Δ2 Absolute` | `22` | `+0.715` | `+0.715` | `0.0001` | `+2.68` | `+2.682` | `[-1.61, +6.98]` | **EXACT MATCH** |
| `RPE Δ2 Relative` | `21` | `+0.613` | `+0.613` | `0.0002` | `+0.24` | `+0.241` | `[-0.28, +0.77]` | **EXACT MATCH** |
| `Likert Δ1 Absolute` | `24` | `+0.180` | `+0.180` | `0.0002` | `-0.63` | `-0.625` | `[-5.13, +3.88]` | **EXACT MATCH** |
| `Likert Δ1 Relative` | `22` | `-0.070` | `-0.070` | `0.0003` | `-0.16` | `-0.157` | `[-2.20, +1.89]` | **EXACT MATCH** |
| `Likert Δ2 Absolute` | `23` | `+0.340` | `+0.340` | `0.0005` | `-0.26` | `-0.261` | `[-3.82, +3.30]` | **EXACT MATCH** |
| `Likert Δ2 Relative` | `22` | `+0.027` | `+0.027` | `0.0001` | `-0.02` | `+0.016` | `[-1.42, +1.45]` | **MATCH ICC** *(Table 4 Bias sign typo)* |
| `RPFS Δ1 Absolute` | `22` | `+0.498` | `+0.498` | `0.0003` | `+0.73` | `-0.734` | `[-3.60, +2.13]` | **MATCH ICC** *(Table 4 Bias sign typo)* |
| **`RPFS Δ1 Relative`** *(rebuilt from same sheet)* | `21` | `+0.245` | **`+0.245`** *(labeled col: `+0.569`)* | `0.0001` | `-0.30` | **`-0.294`** | **`[-1.47, +0.88]`** | **REBUILT MATCH** *(missing from sheet; rebuilt via `Delta1_ABS / (Delta2_ABS / Delta1_REL)`)* |
| `RPFS Δ2 Absolute` | `23` | `+0.513` | `+0.513` | `0.0000` | `+0.50` | `+0.509` | `[-2.38, +3.40]` | **EXACT MATCH** |
| **`RPFS Δ2 Relative`** *(stored in `Delta1_REL`)* | `21` | `+0.569` | **`+0.569`** *(labeled col: `-0.450`)* | `0.0003` | `+0.15` | **`+0.147`** | **`[-0.74, +1.04]`** | **MATCH IN `Delta1_REL`** *(labeled `Delta2_REL` holds unidentified `1/22`-grid values)* |

### Run

```bash
python mwgch-2026-2day-cpet-osf-deposit/reproduce.py
# Optional: --cache-dir /path/to/cache
```
