# Bomans et al. (*PLOS ONE* 2026; `PMC13367738` / `OSF:mwgch`) — 2-Day CPET vs. 2-Day 6MIST PEM Open-Data Verification & OSF Deposit Curation Audit

- **Publication:** Bomans, Michotte, El M'Rabet, Jimenez Garcia, Leemans, Janssens, Hanon, De Waele, & Beckwée, *"Agreement and reliability between the two-day 6-minute incremental step test and two-day cardiopulmonary exercise test in post COVID-19 condition for assessing post-exertional malaise: The REVEAL-study"*, *PLOS ONE* (Jul 14, 2026), DOI [`10.1371/journal.pone.0353132`](https://doi.org/10.1371/journal.pone.0353132) ([`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/)).
- **Trial Registration:** [`NCT06933017`](https://clinicaltrials.gov/study/NCT06933017) (Universitair Ziekenhuis Brussel; cross-over comparison of 2-day CPET vs 2-day 6-minute incremental step test [6MIST] with 4-week washout in `N = 25` adults with post-COVID-19 condition and PEM; `n = 24` CPET `ΔVO2peak`, `n = 21` 6MIST `ΔVO2peak` and paired agreement sample).
- **Public Upstream Data (Auto-Downloaded Live, `~17 s` cold):** All six deposited Excel workbooks resolved live via the OSF API v2 for [`https://doi.org/10.17605/OSF.IO/MWGCH`](https://doi.org/10.17605/OSF.IO/MWGCH) (`Data_DSQPEM.xlsx`, `Data_LFOparameters_REVEAL.xlsx`, `Datasheet_VO2_deltas_CPET_6MIST.xlsx`, `Datasheet_RPE_alledeltas_ABS_REL.xlsx`, `Datasheet_RPFS_deltas_ABS_REL.xlsx`, `Datasheet_LIKERT_deltas_ABS_REL.xlsx`) plus live-parsed `Table 4` from [`PMC13367738`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13367738/) JATS XML. Zero participant identifiers are printed.

---

## Plain-English Summary

This module is a **constructive open-data verification and deposit-curation audit** of a transparently reported physiological study. Bomans et al. (*PLOS ONE*, Jul 14, 2026) tested whether a simpler two-day 6-minute incremental step test (`6MIST`) with wearable metabolic sensors could replace the gold-standard two-day cardiopulmonary exercise test (`CPET`) for assessing post-exertional malaise (`PEM`) in post-COVID-19 condition (`N = 25`, `n = 21` paired). The authors **honestly reported a negative primary finding** — contrary to their hypothesis, two-day `6MIST` showed near-zero agreement with two-day `CPET` on `ΔVO2peak` (`ICC(3,1) = 0.012`, limits of agreement `-844.21` to `+998.06 mL/min`) and neither protocol produced a statistically significant mean Day-1 to Day-2 `VO2peak` decline (while two-day `CPET` peak wattage decreased from `150.0` to `141.4 W`, Wilcoxon `p = 0.009`). They also transparently disclosed retrospective trial registration, non-randomized sequence allocation due to scheduling constraints, lack of a formal a priori power calculation, submaximal effort in some participants, and pre-CPET spirometry asymmetry.

Independently re-computing every published `Table 4` agreement metric directly from the deposited OSF `mwgch` workbooks verifies that **`11 / 13` published `ICC(3,1)` rows reproduce to within `<= 0.0005`** (including `ΔVO2peak`, all four Borg `RPE` rows, all four neuromuscular `Likert` rows, and both absolute `RPFS` rows), confirming the paper's core scientific conclusions. At the same time, the audit identifies **four concrete, easily fixable data-curation and reporting discrepancies** for a clean OSF v2 update:

1. **OSF `Datasheet_RPFS_deltas_ABS_REL.xlsx` column misalignment & un-normalized differences (actionable deposit fix):**
   - The columns labeled `Delta1_CPET_REL` and `Delta1_6MIST_REL` in the OSF Excel file actually contain the **`RPFS Δ2 Relative`** series, reproducing published Table 4 `RPFS Δ2 Relative` to 3 decimal places (`ICC(3,1) = 0.569 [0.193, 0.800]`, `SEM = 0.32`, `Bias = +0.147 ± 0.45`, `LoA -0.74 to +1.04`); dividing `Delta2_ABS / Delta1_REL` recovers valid `0–10` baseline RPFS scores on `100%` of rows (`CPET [1.45, 8.55]`, `median 6.27`; `6MIST [2.68, 8.48]`, `median 6.09`, matching Table 3 baselines `5.49` and `6.01`).
   - Meanwhile, the columns labeled `Delta2_CPET_REL` and `Delta2_6MIST_REL` do **not** contain relative ratios (`CPET` range `-4.00` to `+3.05`; `6MIST` range `-6.68` to `+7.48`, with `19/24` CPET and `21/22` 6MIST values being exact integer multiples of `1/22` or `1/21`, consistent with raw undivided 22-item RPFS score differences). Running `ICC(3,1)` on those OSF columns yields an **inverted negative `ICC(3,1) = -0.450 [-0.733, -0.034]` (`Spearman rho = -0.551, p = 0.0097`)** instead of published `+0.569`. Because the companion Bland–Altman plots uploaded to OSF (`BA_RPFS_ABS_REL.docx`) match the published Table 4 values, the authors' underlying SPSS dataset was clean and the shift occurred specifically during Excel preparation/upload to OSF.
2. **Missing participant IDs and raw Day 1 / Day 2 values in `4 / 6` OSF workbooks:** `Data_DSQPEM.xlsx` and `Data_LFOparameters_REVEAL.xlsx` include participant IDs (`N = 25`), whereas all four exercise/PEM delta sheets (`VO2`, `RPE`, `RPFS`, `LIKERT`) omit both participant IDs and raw Day 1 / Day 2 measurements (and `CPET` peak wattage is not deposited), preventing secondary researchers from safely linking baseline `DSQ-PEM` or spirometry to Day-2 `VO2peak` drop without assuming unverified row alignment.
3. **One-tailed vs. two-tailed `ΔVO2peak` paired `t`-test p-values:** Methods state *"a paired t-test (two-tailed) was used"*, whereas Results report `CPET p = 0.089` and `6MIST p = 0.361`. Exact **two-tailed** paired `t`-tests on the deposited OSF deltas give **`p = 0.1775`** (`t = +1.391, n = 24`, Wilcoxon `p = 0.1515`; **one-tailed `p = 0.0888`**) for 2-day CPET (`+53.17 ± 187.25 mL/min, 95% CI [-25.90, +132.24]`; `16/24 [66.7%]` declined vs `8/24 [33.3%]` increased) and **`p = 0.7224`** (`t = -0.360, n = 21`, Wilcoxon `p = 0.7854`; **one-tailed `p = 0.3612`**) for 2-day 6MIST (`-34.49 ± 438.79 mL/min`). Both remain non-significant; the published values match SPSS's adjacent one-sided column.
4. **Two minor Table 4 Bias sign typos & single-point leverage in `RPFS Δ2 Relative`:** Published Table 4 prints `RPFS Δ1 Absolute Bias = +0.73` despite `LoA -3.60 to +2.13` (exact midpoint `-0.735`, matching OSF `-0.734`) and `Likert Δ2 Relative Bias = -0.02` despite `LoA -1.42 to +1.45` (midpoint `+0.015`, matching OSF `+0.016`). Additionally, the moderate `RPFS Δ2 Relative` consistency (`ICC(3,1) = 0.569`, rank `Spearman rho = +0.338, p = 0.134`) is sensitive to a single high-leverage pair at the upper-right of published Fig. 8: excluding that single pair lowers `ICC(3,1)` from `0.569` to **`0.073 [-0.372, 0.490]`** (`Spearman rho = +0.233, p = 0.323`). *(Methodological analysis for scientific review only — not clinical or medical advice.)*

---

## What Is Verified vs. What Remains Open

- **Verified directly from OSF `mwgch` workbooks and `PMC13367738` JATS XML:**
  - **`11 / 13` Table 4 metrics reproduce cleanly:** `VO2peak` (`ICC = 0.012`, `Bias = +76.92`, `LoA -844.21 to +998.06 mL/min`, `Spearman rho = +0.174, p = 0.451`), all `4 / 4` Borg `RPE` rows (`0.511, 0.518, 0.715, 0.613`), all `4 / 4` neuromuscular `Likert` rows (`0.180, -0.070, 0.340, 0.027`), and both absolute `RPFS` rows (`0.498, 0.513`) match `PMC13367738` Table 4 to `<= 0.0005` on `ICC(3,1)`.
  - **2-Day CPET `ΔVO2peak` heterogeneity (`n = 24`):** Mean `D1 − D2 = +53.17 ± 187.25 mL/min` (`95% CI [-25.90, +132.24]`, exact two-tailed `p = 0.1775`, Wilcoxon `p = 0.1515`), with `16 / 24 (66.7%)` declining on Day 2 and `8 / 24 (33.3%)` increasing. 2-Day `6MIST` `ΔVO2peak` (`n = 21`) is `-34.49 ± 438.79 mL/min` (`95% CI [-234.23, +165.24]`, exact two-tailed `p = 0.7224`).
  - **Exact diagnosis of `Datasheet_RPFS_deltas_ABS_REL.xlsx`:** OSF `Delta1_REL` reproduces published `RPFS Δ2 Relative` (`0.569`, `Bias = +0.147`, `LoA -0.74 to +1.04`, `100%` implied baselines in `0–10`), whereas OSF `Delta2_REL` contains un-normalized `1/22`- or `1/21`-multiple score differences (`19/24` CPET, `21/22` 6MIST; range `-6.68` to `+7.48`) giving `ICC(3,1) = -0.450` (`rho = -0.551, p = 0.0097`).
  - **Table 4 transcription details:** Exact one-tailed vs two-tailed paired `t` p-values on `ΔVO2peak` (`0.089` vs `0.178`; `0.361` vs `0.722`) and two Bias sign typos (`RPFS Δ1 ABS +0.73` vs `-0.734`; `Likert Δ2 REL -0.02` vs `+0.016`) verified directly against Table 4's own LoA midpoints.
  - **Single-point leverage on `RPFS Δ2 Relative` (`n = 21`):** Dropping the single highest-average pair reduces `ICC(3,1)` from `0.569` to `0.073 [-0.372, 0.490]`.
- **Remains open (not testable from the current OSF deposit):**
  - **Published `RPFS Δ1 Relative` (`ICC = 0.245, Bias = -0.30`):** Because `RPFS Δ1 Relative` was overwritten by `RPFS Δ2 Relative` in `Datasheet_RPFS_deltas_ABS_REL.xlsx`, the true `Δ1 Relative` values cannot currently be independently recomputed from OSF without an updated deposit.
  - **Day-2 CPET peak wattage decline (`150.0` vs `141.4 W`, Wilcoxon `p = 0.009`):** Individual Day-1 and Day-2 wattage values (and ventilatory-threshold metrics / RER maximal-effort flags) are not deposited on OSF, so wattage reproducibility and effort-stratified sensitivity checks remain open.
  - **Donor-level predictors of Day-2 `VO2peak` decline:** Without harmonized anonymized participant IDs across all six OSF workbooks, whether baseline `DSQ-PEM` severity/frequency or pulmonary function correlates with Day-2 `VO2peak` drop cannot be safely tested.

## Specific Questions for Authors / Reviewers

1. **OSF `mwgch` v2 update for `Datasheet_RPFS_deltas_ABS_REL.xlsx`:** Could the authors upload a corrected version of `Datasheet_RPFS_deltas_ABS_REL.xlsx` moving the current `Delta1_REL` columns to `Delta2_REL` and restoring the true `Delta1_REL` columns matching Table 4 (`ICC = 0.245, Bias = -0.30`) and `BA_RPFS_ABS_REL.docx`?
2. **Harmonized anonymized IDs and raw Day 1 / Day 2 tables:** Could the authors add anonymized participant IDs across all six OSF sheets (matching `Data_DSQPEM.xlsx`) together with raw Day 1 / Day 2 `VO2peak`, peak wattage, RER, and ventilatory-threshold measurements so secondary meta-analyses can safely link baseline PEM burden to Day-2 physiological shifts?
3. **Minor Table 4 & Results text errata:** Could the authors confirm whether `p = 0.089` (CPET) and `p = 0.361` (6MIST) were transcribed from SPSS's one-sided p-value column (two-tailed `p = 0.178` and `p = 0.722`), and note the sign typos on Table 4 Bias for `RPFS Δ1 Absolute` (`-0.73` vs `+0.73`) and `Likert Δ2 Relative` (`+0.02` vs `-0.02`)?

---

## Exact Numbers & Reproduction

### Side-by-Side Table 4 Verification (`PMC13367738` XML vs. OSF `mwgch`)

| Metric | Paired `n` | Paper `ICC(3,1)` | OSF `ICC(3,1)` | `|Δ ICC|` | Paper Bias | OSF Bias | OSF `95% LoA` | Verification Status |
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
| **`RPFS Δ1 Relative`** | `21` | `+0.245` | **`+0.569`** | `0.3243` | `-0.30` | **`+0.147`** | **`[-0.74, +1.04]`** | **MISMATCH** *(contains `RPFS Δ2 REL`)* |
| `RPFS Δ2 Absolute` | `23` | `+0.513` | `+0.513` | `0.0000` | `+0.50` | `+0.509` | `[-2.38, +3.40]` | **EXACT MATCH** |
| **`RPFS Δ2 Relative`** | `21` | `+0.569` | **`-0.450`** | `1.0189` | `+0.15` | **`-0.782`** | **`[-7.44, +5.87]`** | **MISMATCH** *(un-normalized `1/22` diffs)* |

### Run

```bash
python mwgch-2026-2day-cpet-osf-deposit/reproduce.py
# Optional: --cache-dir /path/to/cache
```
