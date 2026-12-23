# Mancini, Cook, Yamazaki, Norweg & Natelson (2026, *J. Clin. Med.*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC13859084` JATS XML (`DOI 10.3390/jcm15239192`) and the ClinicalTrials.gov v2 API (`NCT04740736`). No individual-level participant data are publicly deposited. Zero sex counts below five or female complements, hypovolemic anemia complements below five, small Day-2 volume-transition counts, or zero-fraction denominators are printed.

## 1. Live ClinicalTrials.gov `NCT04740736` vs Published Paper (`PMC13859084`)

| Field | Live `NCT04740736` (*"Cardiovascular Analysis of PEM"*) | Published article (`PMC13859084`) | Audit finding |
|---|---|---|---|
| Trial linkage & grant | `NCT04740736`; Mount Sinai; NIH `R01NS117638`; `2021-08-31` to `2025-07-11` | Funding lists `NS117638`; dates `9/21–7/25`; `NCT04740736` absent | Uncited registration |
| Sample size | Actual enrollment `106` | `93` analyzed (`58` ME/CFS + `25` low-activity + `10` fit); no CONSORT flow | `13` enrolled participants unaccounted |
| Masking | `SINGLE (PARTICIPANT)` | Section 2.4: *"The patient and the investigators performing the exercise studies were blinded"* | Masking description discrepancy |
| Diagnostic criteria | `2015 IOM` case definition (age `25–60`) | Modified `1994 CDC` case definition | Diagnostic criteria shift |
| Primary CPET outcomes | `CPET testing: To assess VO2VT and peak VO2` | Highlights secondary `SV max` (`p = 0.0008`) and `CO max` (`p = 0.0099`); `Peak VO2` (`p = 0.051`) and `VO2@VT` (`p = 0.178`) are null | Primary CPET endpoints null |
| Informed consent | Uploaded `ICF_000.pdf` (`2025-04-28`) | Section 2.4 *"All patients provided informed consent"*; Back matter *"Informed Consent Statement: Not applicable."* | MDPI back-matter boilerplate slip |

## 2. Saline-vs-Sham RCT Reconciliation (`n = 10` per arm; Tables 5 & 6)

| Endpoint | Table 5 Sham (`D2 - D1`) | Table 5 Saline (`D2 - D1`) | Table 5 Raw DiD | Table 6 LMM Sham | Table 6 LMM Saline | Table 6 LMM DiD (`95% CI`, `p`) | Discrepancy (`T6 - T5`) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `SV max` (mL/beat) | `-6.50` (`76.9→70.4`) | `+12.70` (`73.9→86.6`) | `+19.20` | `-6.63` | `+13.00` | `+19.63` (`+9.65 to +29.62`, `0.0008`) | `+0.43` (consistent) |
| `CO max` (L/min) | **`-0.50`** (`10.5→10.0`) | `+1.30` (`10.5→11.8`) | **`+1.80`** | **`-1.16`** | `+1.37` | **`+2.53`** (`+0.69 to +4.37`, `0.0099`) | **`+0.73`** (Sham **2.32×** larger; Table 5 DiD at Table 6 `SE = 0.876`, `df = 18` gives `p = 0.0547`) |
| `Peak VO2` (mL/kg/min) | `-0.60` (`19.0→18.4`) | `+1.10` (`21.3→22.4`) | `+1.70` | `-0.66` | `+1.03` | `+1.69` (`-0.00 to +3.38`, `0.051`) | Abstract prints Saline `21.5 → 22.3` (`+0.80`) — 3-way mismatch; primary endpoint null |
| `VO2 pulse` (mL/beat) | `+0.10` | `+0.60` | `+0.50` | `+0.13` | `+0.59` | `+0.46` (`-0.08 to +0.99`, `0.088`) | `-0.04` (null) |
| `VO2 at VT` (mL/kg/min) | `-0.80` | `+0.20` | `+1.00` | `-0.82` | `+0.24` | `+1.06` (`-0.53 to +2.65`, `0.178`) | `+0.06` (null) |

- **Table 5 baseline randomization imbalances (`n = 10` vs `10`):** Sham started with higher BMI (`25.2 ± 2.8` vs `22.4 ± 3.0`, `t = +2.16`, `p = 0.0447`) and higher resting cardiac output (`CO rest 5.5 ± 1.8` vs `3.9 ± 1.1`, `t = +2.40`, `p = 0.0275`), alongside lower baseline Peak VO2 (`19.0 ± 3.4` vs `21.3 ± 4.8`, `p = 0.232`).
- **Pre-infusion autocorrection:** `8 of 20` (`40%`) Day-1 hypovolemic patients autocorrected to normovolemia on Day 2 *before* the infusion; Discussion notes these autocorrected patients *"had the largest gains in peak VO2 after receiving saline"*, confounding attribution to acute hypovolemia reversal.

## 3. Hematocrit Offset (`N = 58` ME/CFS) & Occult Anemia Audit

Pooling Table 4 across the three volume strata (`Normovolemic n = 24`, `Hypovolemic n = 20`, `Hypervolemic n = 14`) gives:

| Hematocrit measure | Normo (`n = 24`) | Hypo (`n = 20`) | Hyper (`n = 14`) | Exact pooled (`N = 58`) | Section 3.2 prose | Audit finding |
|---|---:|---:|---:|---:|---:|---|
| `Hct coulter` (%) | `41.1 ± 2.4` | `42.1 ± 2.4` | `43.2 ± 4.2` | `41.95 ± 2.99` | `42.1 ± 3.4` | Automated venous lab Hct (laboratory anemia was an exclusion criterion) |
| `HCT spun` (%) | `37.0 ± 3.1` | `36.3 ± 2.1` | `39.6 ± 4.5` | `37.39 ± 3.41` | Printed as *"normalized hematocrit"* (`37.3 ± 3.3`) | **`-4.57` pp** systematic offset below Coulter Hct |
| `HCT normalized` (`nHct`, %) | `37.1 ± 3.4` | `31.3 ± 3.0` | `45.4 ± 5.9` | **`37.10 ± 6.66`** | Not printed (`3.3%` SD is `2.02×` too small) | Daxor scales spun Hct (`37.0% → 37.1%` in Normo) against Coulter cutoffs (`< 36%` F / `< 41%` M), projecting `~37%` of normovolemic patients `< 36%` and mathematically coupling hypovolemia (`36.3% × 0.92 = 33.4% < 36%`). Healthy controls did not undergo blood-volume measurement. |

## 4. Core CPET Null, Table 3–4 Exact ANOVAs & Reporting Discrepancies

- **ME/CFS (`n = 58`) vs Low-Activity Controls (`n = 25`, Table 2):** Day-1 Peak VO2 `p = 0.419` (`d = -0.19`), Day-2 Peak VO2 `p = 0.694` (`d = -0.09`), Day-1 `VO2@VT p = 0.354`, Day-1 `SV max p = 0.923`, Day-1 `CO max p = 0.268`; Day-2 Peak HR `p = 0.014` (`d = -0.60`). Confirms authors' honest null finding and lack of Day-2 CPET deterioration.
- **Table 3 & Table 4 ANOVA mismatches (recomputed from printed means and SDs):**
  - Table 3 (`10, 25, 58`): `SV rest` exact `F = 0.454, p = 0.6363` (printed `0.224`); `Age` exact `p = 0.8948` (printed `0.974`).
  - Table 4 (`24, 20, 14`): `Peak VO2` verifies cleanly (`F = 6.551, p = 0.0028`, printed `0.003`); `VO2@VT` exact `p = 0.2668` (printed `0.407`); `Hct coulter` exact `p = 0.1083` (printed `0.197`); `CO max` exact `p = 0.1921` (printed `0.25`).
- **Cross-table, unit, and percentage discrepancies:** Day-1 low-activity control `SV max` shifts from `83.3 ± 19.0` (Table 2) to `82.6 ± 25.6` (Table 3); Table 5 labels `SV rest` and `SV max` in `(beats/min)` instead of `mL/beat`; Table 2 Borg Day-1 prints `18.1 ± ·5`; and low-activity control Godin activity categories (`48%, 22%, 30%`) cannot come from integer counts out of `n = 25` (where exact percentages are multiples of `4%`, making `22% = 5.5/25` and `30% = 7.5/25` impossible).

## 5. Author Disclosures & Exact Statistical Power (`MDE80`)

- **Author disclosures credited (`PMC13859084`):** *"Our study is limited by sample size. Moreover, our findings are limited by effects of gender and body size on various measurements such as peak VO2 and blood volume... Our study lacks data which would clarify the mechanism of this anemia."* Also honestly notes absence of Day-2 CPET decline and pre-infusion autocorrection in Discussion.
- **Statistical power (`80%` power, two-sided `alpha = 0.05`, exact noncentral-t, rounded to 1 decimal):** Saline-vs-sham RCT (`10` vs `10`) `MDE80 ≈ 1.3 SD`; ME/CFS (`58`) vs low-activity controls (`25`) `≈ 0.7 SD`.
