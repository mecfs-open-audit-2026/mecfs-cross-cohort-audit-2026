# Broadbent et al. (2025, *Eur. J. Appl. Physiol.*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed by `reproduce.py` directly from `PMC12423189` JATS XML (`DOI 10.1007/s00421-025-05759-5`) and ANZCTR `ACTRN12618001683224`. No individual-level data are deposited. No small counts or range ends are printed.

## 1. Key Post-Intervention Between-Group & Omitted DiD Sensitivity Checks (`n = 17` vs `15`)

| Outcome | INT Pre → Post | CON Pre → Post | Printed Post BG `p` | Recomputed Post Student / Welch `p` | DiD (`ΔINT - ΔCON`) | Welch DiD `p` at `r = 0.50 / 0.70 / 0.85` |
|---|---|---|---|---|---|---|
| `6MWT` distance (m) | `391.9 ± 105.5 → 445.7 ± 89.5` | `398.2 ± 115.4 → 417.8 ± 87.7` | `0.381` | `0.381` / `0.381` | `+34.2` | `0.350` / `0.238` / `0.112` (null) |
| Sit-to-Stand 60 s (reps) | `17.2 ± 7.6 → 23.0 ± 7.5` | `21.4 ± 10.3 → 21.5 ± 8.9` | `0.618` | `0.609` / `0.613` | `+5.7` | `0.077` / `0.026` / `0.003` (baseline gap `-4.2`) |
| `PEF` (L/s) | `6.2 ± 2.0 → 7.0 ± 1.9` | `6.6 ± 1.5 → 6.1 ± 1.6` | `0.166` | `0.161` / `0.156` | `+1.3` | `0.045` / `0.011` / `0.001` |
| Resting `DBP` (mmHg) | `79.4 ± 9.1 → 71.1 ± 10.5` | `74.9 ± 9.4 → 73.2 ± 11.9` | `0.603` | `0.600` / `0.603` | `-6.6` | `0.084` / `0.030` / `0.004` (baseline gap `+4.5`) |
| Sit–Reach (cm) | `-7.9 ± 12.5 → -4.0 ± 10.4` | `-1.0 ± 11.5 → +4.3 ± 10.7` | `0.034` | `0.034` / `0.034` | `-1.4` | Sole significant post test — favors CON |

- **Multiplicity across post-trial tests:** Across all `22` Table 2–3 physical/physiological outcomes, `0/22` favor INT and `0/22` pass 5% BH-FDR (min `q = 0.746`). Adding unblinded `FACIT` (`p = 0.003`, visible baseline median gap `~24.5` vs `~17.5` in Fig. 1) and the `3` null `HADS` outcomes (`m = 26` post tests) yields `FACIT q = 0.078` (`0/26` pass 5% FDR).

## 2. Percentage-Change Arithmetic Errors & Sign Flips (Tables 2–3)

| Outcome (Arm) | Pre → Post | Printed `% Change` | Exact `(Post - Pre) / |Pre| × 100` | Discrepancy type |
|---|---:|---:|---:|---|
| Resting `DBP` (INT) | `79.4 → 71.1` | `-4.8%` (Abstract & Table 2) | **`-10.45%`** | Arithmetic error (`> 2×` understated) |
| Weight (INT) | `77.4 → 78.4` | `+0.1%` | **`+1.29%`** | Arithmetic / decimal error |
| Weight (CON) | `75.2 → 75.8` | `+0.1%` | **`+0.80%`** | Arithmetic / decimal error |
| `BMI` (INT) | `27.7 → 28.1` | `+0.1%` | **`+1.44%`** | Arithmetic / decimal error |
| `FVC/FEV1` (CON) | `78.3 → 78.0` | `-0.004%` | **`-0.38%`** (`-0.00383` decimal) | `100×` decimal error (plus inverted label for `FEV1/FVC %`) |
| 24-h tiredness (INT) | `3.4 → 2.8` | `+17.6%` | **`-17.65%`** | Sign flip (decrease printed positive) |
| 24-h pain (INT) | `2.7 → 2.3` | `+14.8%` | **`-14.81%`** | Sign flip (decrease printed positive) |
| Post-6MWT pain (CON) | `1.9 → 1.8` | `+5.3%` | **`-5.26%`** | Sign flip (decrease printed positive; also `0.0.857` typo) |
| Sit–Reach (CON) | `-1.0 → +4.3` | `+430%` | **`+530.0%`** | Arithmetic error (`+5.3 / 1.0 = +530%`) |

- **Additional internal inconsistencies:** `HADS Depression` within-INT prints `P = 0.010` in the Abstract versus `P = 0.021` in Results; Table 1 Anxiety comorbidity is `12/32 = 37.5%` versus `28.1%` in Discussion; `6/32 = 18.75%` is repeatedly printed as `18.6%`; and Figures 1–4 are described as *"median and SD"* when they display median/IQR boxplots.

## 3. Prospective Registry (`ACTRN12618001683224`) & Power Audit

- **Omitted registered outcomes:** `ACTRN12618001683224` (registered `2018-10-12`, first enrollment `2019-02-21`) lists `SF-36 Quality of Life` as a Primary/Secondary outcome, and Methods explicitly states `SF-36` was administered pre- and post-intervention, yet `SF-36` is completely absent from Results and Discussion alongside daily 24h/48h fatigue/pain diaries and session HR/RPE logs.
- **Open-label & IPD conflict:** Registered `Open (masking not used)`, authors delivered sessions and collected outcomes, and ANZCTR states *"Will the study consider sharing IPD? No — Participant consent was not provided for this"*, contradicting the paper's *"Deidentified data may be supplied upon request."*
- **Power & ITT mismatch:** Methods states *"Intention-to-treat was used to impute missing quantitative data"* yet analyzes `32` (`17 vs 15`) rather than all randomized participants, and claims `80%` power for `d = 0.50` when two-sample power at `17 vs 15` is **`27.7%`**. Exact two-sample `MDE80` (rounded to 1 decimal) is **`~1.0 SD`**.
- **Author disclosures credited (`PMC12423189`):** Prospectively registered; Limitations acknowledge small sample size, wide variance, and caution on Sit–Reach due to large SDs.
