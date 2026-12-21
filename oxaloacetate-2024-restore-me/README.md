# Cash et al. (2024) — RESTORE ME Oxaloacetate RCT Raw Excel, Formula, and Endpoint Audit

- **Publications:**
  - **RESTORE ME (ME/CFS):** Cash et al., *Frontiers in Neurology* (2024), DOI [`10.3389/fneur.2024.1483876`](https://doi.org/10.3389/fneur.2024.1483876) ([`PMC11632837`](https://pmc.ncbi.nlm.nih.gov/articles/PMC11632837/)), ClinicalTrials.gov [`NCT05273372`](https://clinicaltrials.gov/study/NCT05273372)
  - **REGAIN (Long COVID sister RCT):** Vernon et al., *Frontiers in Neuroscience* (2025), DOI [`10.3389/fnins.2025.1627462`](https://doi.org/10.3389/fnins.2025.1627462) ([`PMC12313680`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12313680/)), ClinicalTrials.gov [`NCT05840237`](https://clinicaltrials.gov/study/NCT05840237)
- **Public Upstream Data:** Harvard Dataverse [`doi:10.7910/DVN/KBCE6H`](https://doi.org/10.7910/DVN/KBCE6H) (`Subgroup Analysis Chalder Fatigue Scale 8-9-2023.xlsx` and 3 scanned CRO SAS TFL outputs `t-eff-shift.sas` and `t-eff-resp.sas`), ClinicalTrials.gov v2 API, and PMC Open Access JATS XML.

**Bottom line:** Every statistical headline in the RESTORE ME oxaloacetate trial breaks down in the trial's own public Harvard Dataverse Excel file and CRO SAS printouts. The paper's `p = 0.057` trend comes from an undisclosed **one-tailed** Excel `T.TEST(...,1,2)` formula (true two-tailed completers `p = 0.1138`, ANCOVA `p = 0.2497`; ITT diff `+1.076` [95% CI `-0.85` to `+3.00` pts/11], `p = 0.2690`, ANCOVA `p = 0.4172`; baseline-fatigued `Base >= 4` ITT diff `0.25 pts/11`, `p = 0.7877`, ANCOVA `p = 0.6756` — note the wide ITT interval leaves modest benefit unexcluded, so this shows efficacy was not established rather than proven absent). The headline *"intergroup analysis `p = 0.0039`"* is actually a **within-group McNemar test** (`1/256`), whereas **placebo numerically outperformed oxaloacetate between groups** on shift to normal fatigue (`34.3%` vs `27.5%`, Fisher `p = 0.6184`). And the sole `p = 0.0441` Day-90 responder row (exact Fisher `p = 0.0564`, Bonferroni `×4 = 0.1763`) depends on coding `3` recovered control dropouts (`Final = 0`) as non-responders (ITT LOCF Fisher `p = 0.2500`).

---

## Live-Reproduced Findings

### 1. Undisclosed Outcome Switching (`NCT05273372` vs. Published Paper)
- **Registered primary (`NCT05273372`):** Chalder Fatigue Scale **0–33 Likert** score at 90 days; registered secondary outcomes include **Patient Global Impression of Change (PGIC)**. Methods also describe a 7-day ankle upright-activity wearable at all 4 visits.
- **Published paper (`PMC11632837`):** Drops the `0–33` Likert scale, `PGIC`, and ankle-wearable data without disclosure and reports **0–11 bimodal** Chalder scores only.
- **Sister RCT REGAIN (`PMC12313680`, Long COVID):** Where `0–33` Likert CFQ *was* reported, the primary endpoint was completely null (**OAA `-7.36 ± 1.40` vs Control `-6.63 ± 1.38`, `t = -0.38, p = 0.710, Cohen's d = -0.093`**), wearable UP Time was null, and PGIC was again omitted.

### 2. All `7/7` Excel `T.TEST` Formulas Are Undisclosed One-Tailed Tests (`tails = 1`)
Inspecting the live-downloaded Dataverse workbook (`data_only=False`) shows **all `7/7` `T.TEST` formulas hardcode `tails = 1`**:
- Completers OAA vs Control change (`Completer's Analysis` cell `H55`): `=_xlfn.T.TEST(D8:D36,H8:H44,1,2)` -> cached `0.056909` (**one-tailed**, reported in Results as `p = 0.057`; true two-tailed `p = 0.1138`).
- All-Patients Control vs Baseline (`All Patient Analysis` cell `C55`): `=_xlfn.T.TEST(B9:B48,C9:C48,1,1)` -> `0.032621` (one-tailed; true two-tailed `p = 0.0652`).

### 3. Recomputed Between-Group Primary Analysis & Baseline Floor Effect

| Population (Raw Dataverse Excel) | OAA Mean Change (SD) | Control Mean Change (SD) | Diff (`pts/11`) | 2-Tailed Student `p` | Welch `p` | MWU `p` | **ANCOVA (`Final ~ Arm + Base`) `p`** |
|---|---:|---:|---:|---:|---:|---:|---:|
| **All Patients ITT / LOCF** (`42` vs `40`) | `2.476 (4.080)` | `1.400 (4.667)` | `+1.076 [-0.85, +3.00]` | **`0.2690`** | `0.2707` | `0.4541` | **`0.4172`** (`β = -0.732`, HC3 `0.4149`) |
| **Completers Sheet** (`37` vs `29`*) | `2.946 (4.116)` | `1.138 (5.048)` | `+1.808` | **`0.1138`** | `0.1237` | `0.1648` | **`0.2497`** (`β = -1.190`, HC3 `0.2488`) |
| **Baseline-Fatigued (`Base >= 4`) — ITT** (`40` vs `34`) | `2.575` | `2.324` | **`+0.251`** | **`0.7877`** | `0.7864` | — | **`0.6756`** (`β = -0.389`, HC3 `0.6822`) |
| **Baseline-Fatigued (`Base >= 4`) — Completers** (`35` vs `23`) | `3.086` | `2.435` | `+0.651` | **`0.5560`** | `0.5535` | — | **`0.4000`** (`β = -0.920`, HC3 `0.4091`) |

*\*Internal count mismatch: paper text (`PMC11632837`) and the CRO SAS Completers Shift printout report `12` control withdrawals (`N = 28` completers), whereas the author's deposited Excel `Completer's Analysis` sheet contains `N = 29` controls (`11` withdrawals).*

- **Baseline floor effect:** `6/40` (`15.0%`; `6/29 = 20.7%` in Completers) of Control participants started below the Chalder bimodal caseness cutoff (`< 4`), including **`3` controls starting at `0/11`** (impossible to improve), versus `2/42` (`4.8%`, `1` at `0/11`) in OAA. Restricting to baseline-fatigued participants (`Base >= 4`) collapses the ITT mean gap to **`+0.251 pts/11` (`p = 0.7877`, ANCOVA `p = 0.6756`)**.

### 4. Headline *"Intergroup `p = 0.0039`"* Is Within-Group McNemar — Placebo Beat OAA Between Groups
- Footnote `[1]` of the CRO SAS Shift printouts (`t-eff-shift.sas` in `doi:10.7910/DVN/KBCE6H`) explicitly states that `p = 0.0039` (`2 × 0.5⁹ = 1/256 = 0.003906`) tests diagonal symmetry **within each treatment group** via exact McNemar's test — not between groups.
- **Actual between-group tests on those exact SAS shift tables:**
  - **Full Analysis Set (`Final <= 3` normal):** Placebo **`12/35 (34.3%)`** vs OAA **`11/40 (27.5%)`** (`Fisher p = 0.6184` — **Placebo higher**). Shift `Abnormal >3 -> Normal <=3`: Placebo `8/29 (27.6%)` vs OAA `9/38 (23.7%)` (`Fisher p = 0.7811` — **Placebo higher**).
  - **Completers Set (`Final <= 3` normal):** Placebo **`9/28 (32.1%)`** vs OAA **`11/37 (29.7%)`** (`Fisher p = 1.0000` — **Placebo higher**).
  - Directly from the raw Excel `All Patient Analysis` sheet: `Final <= 3` is Control `11/40 (27.5%)` vs OAA `11/42 (26.2%)` (`Fisher p = 1.0000`), and `Abn->Norm` is Control `8/34 (23.5%)` vs OAA `9/40 (22.5%)` (`Fisher p = 1.0000`).

### 5. Responder Cherry-Picking & Reclassification of `3` Recovered Control Dropouts
- The deposited CRO SAS Responder printout (`t-eff-resp.sas`) tests 4 endpoints, omitting 3 null rows from the paper: Day 30 `>=25%` (`19/42` vs `16/40`, `χ² p = 0.6317`), Day 60 `>=25%` (`18/42` vs `15/40`, `χ² p = 0.6210`), **Day 90 `>=25%`** (`17/42 [40.5%]` vs `8/40 [20.0%]`, uncorrected `χ² p = 0.0441`, **Yates `p = 0.0762`**, **exact Fisher `p = 0.0564`**, **Bonferroni `×4 p = 0.1763`**), and Sustained `<=3` (`8/42` vs `5/40`, `χ² p = 0.4171`).
- In the raw Excel `All Patient Analysis` vs `Completer's Analysis` comparison, **`3` Control dropouts achieved `Final = 0` (100% fatigue resolution)** and `>=25%` improvement (`0` OAA dropouts). Because `t-eff-resp.sas` coded missing Visit 4 assessments as non-responders, those `3` recovered controls were counted as failures; using the raw Excel ITT/LOCF sheet yields **OAA `17/42 (40.5%)` vs Control `11/40 (27.5%)`, exact Fisher `p = 0.2500`** (`Completers` sheet: `17/37 [45.9%]` vs `8/29 [27.6%]`, Fisher `p = 0.2008`).

---

## What This Does NOT Show

This audit evaluates the statistical validity of the published RESTORE ME efficacy claims using the trial's own public data and registry records. It does **not** prove oxaloacetate is biologically inert in every subgroup or assess unposted `0–33` Likert, PGIC, wearable, or biomarker datasets. Note also that RESTORE ME was unblinded mid-study following a control-arm death (Methods), limiting causal interpretation of self-reported endpoints regardless of analysis method. No individual participant identifiers are read or printed.

## Run

```bash
python oxaloacetate-2024-restore-me/reproduce.py
# Optional: --cache-dir /path/to/cache
```
