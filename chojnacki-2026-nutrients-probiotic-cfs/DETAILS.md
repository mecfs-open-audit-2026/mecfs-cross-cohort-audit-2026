# Chojnacki et al. (2026, *Nutrients*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every check below is recomputed live by `reproduce.py` directly from `PMC12787903` JATS XML (`DOI 10.3390/nu18010174`). No participant-level data are publicly deposited. Zero small screening counts, Table 6 adverse-event counts below five, Table 3 response sub-cells below five, small-cell complements, or individual age endpoints are printed.

## 1. Table 1 Exact Cauchy–Schwarz Paired Correlation Audit (`n = 40`, `df = 39`)

Table 1's footnote states twice that p-values *"were calculated using paired Student's t-test"* (contradicting Section 2.8 *"non-parametric tests were employed throughout"*). Because paired change variance satisfies `s_d^2 = s_1^2 + s_2^2 - 2 r s_1 s_2` with `|r| <= 1`, any valid paired dataset satisfies `s_d <= s_1 + s_2` and `|t| >= |Δ| sqrt(40) / (s_1 + s_2)`. Worst-case rounding checks all corners of `mean ± 0.05`, `SD ± 0.05`, `p ± 0.0005`:

| Parameter | Pre (`Mean ± SD`) | Post (`Mean ± SD`) | Printed `p` | Max paired `p` (`r = -1`) | Implied `r` (point) | Max `r` (worst-case rounding) | Unpaired `p` | Audit status |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Serum Iron (µg/dL) | 93.0 ± 11.1 | 112.6 ± 12.8 | 0.046 | 6.94e-6 | -11.72 | -11.42 | 1.96e-10 | Impossible (robust to rounding) |
| eGFR (mL/min) | 88.6 ± 10.5 | 91.6 ± 6.4 | 0.756 | 0.268 | -26.23 | -24.01 | 0.127 | Impossible (robust to rounding) |
| AST (U/L) | 14.3 ± 1.8 | 13.8 ± 2.1 | 0.776 | 0.422 | -15.10 | -8.74 | 0.256 | Impossible (robust to rounding) |
| Vitamin B12 (pg/mL) | 441.0 ± 121.2 | 469.3 ± 103.6 | 0.654 | 0.431 | -5.24 | -5.17 | 0.265 | Impossible (robust to rounding) |
| Vitamin D3 (ng/mL) | 38.8 ± 4.7 | 42.5 ± 6.4 | 0.093 | 0.0415 | -2.02 | -1.80 | 0.0042 | Impossible (robust to rounding) |
| Hemoglobin (g/dL) | 12.8 ± 0.9 | 13.4 ± 1.1 | 0.083 | 0.0652 | -1.28 | -0.42 | 0.0092 | Impossible at point values |
| ALT (U/L) | 14.9 ± 3.8 | 15.3 ± 4.5 | 0.818 | 0.762 | -2.47 | -0.89 | 0.669 | Impossible at point values |
| CRP (mg/L) | 3.1 ± 2.3 | 3.0 ± 1.4 | 0.923 | 0.865 | -5.44 | +1.16 | 0.815 | Impossible at point values |
| Fecal Calprotectin (µg/g) | 30.9 ± 12.8 | 23.6 ± 13.1 | 0.074 | 0.0824 | -0.89 | -0.81 | 0.0137 | Implausibly negative `r` |
| FSH (IU/L) | 7.2 ± 3.3 | 7.4 ± 2.2 | 0.196 | 0.819 | +1.02 | +1.08 | 0.751 | Exceeds `r <= +1` at point |
| 17-β-Estradiol (pg/mL) | 140.2 ± 39.9 | 152.7 ± 40.8 | 0.068 | 0.333 | +0.46 | +0.47 | 0.170 | Consistent |
| Creatinine / TSH | 0.8/0.8; 3.2/3.2 | — | 0.913 / 0.932 | 1.000 | — | — | 1.000 | Rounding-compatible |

Alternative explanations checked: unpaired t-tests yield smaller p-values than printed on 9 of 13 rows; treating SD as SEM implies clinically unrealistic SDs (e.g., serum iron SD `70.2 µg/dL`, hemoglobin SD `5.7 g/dL`); and an omitted `sqrt(n)` or wrong `n` does not match consistently across rows.

## 2. `KYNA/XA` Quantile-Bound Violation, Unit Swaps & Reporting Discrepancies

- **Controls `KYNA/XA` bound:** Table 2 prints control `KYNA = 2.74 [IQR 0.90]` (forcing `Q1 >= 1.84`) and `XA = 0.60 [IQR 0.44]` (forcing `Q3 <= 1.04`). Across 40 controls, at least 30 satisfy `KYNA >= 1.84` and at least 30 satisfy `XA <= 1.04`, so at least 20 simultaneously satisfy `KYNA/XA >= 1.84 / 1.04 = 1.769` — exceeding the printed median `1.43 [IQR 2.28]` (naive ratio of medians `2.74 / 0.60 = 4.57`).
- **Direction reversal:** Tables 2 and 4 print *higher* `KYNA/XA` in CFS (`2.33` baseline, `3.24` post-treatment) than controls (`1.43`; `q = 0.012` and `0.006`, labeled "Elevated"), whereas Section 3.2.4 states *"the channeling of precursors toward xanthurenic acid (KYNA/XA ratio) was shifted in favor of XA"* (which would lower `KYNA/XA`).
- **Unit swaps:** Sections 3.2.2–3.2.3 print `88.18 vs 71.25` (3-IS), `4.13 vs 2.65` (QA), and `1.93 vs 2.74` (KYNA) as `µmol/L`, whereas Methods 2.3, Sections 3.3–3.4, and Tables 2–4 print those identical figures as `mg/gCr`.
- **Omitted endpoints & count mismatches:** `CFQ-11` appears in Methods 2.1–2.2 with 0 results in Results or Tables. Tables 3 and 4 list only 10 of the 13 endpoints from Table 2 (omitting `KYNA/KYN`, `KYN/TRP`, and `5-HIAA/TRP`). Section 3.3.1 states 6 significant pre–post changes (`q < 0.05`) while Table 3 places 7 under `Significant Changes` (`KYNA/XA` at `q = 0.050`); Section 3.4.1 states 6 post-treatment abnormalities while Table 4 lists 5 under `Persistent Abnormalities`. Section 3.2.3 copies QA's 55.8% elevation (`(4.13 - 2.65)/2.65`) onto XA (`(0.94 - 0.60)/0.60 = 56.7%`). Table 3 records 10 of 40 exact zero-change ties for continuous LC-MS/MS `3-IS` (Hodges–Lehmann `-18.0` versus median difference `-11.93`). Section 2.1's enrolled age range also extends above its stated 55-year upper exclusion cutoff.

## 3. Baseline Remission, Co-Interventions, Author Disclosures & Power (`MDE80`)

- **Baseline remission & co-interventions:** Table 5 shows 18 of 40 (45.0%) already satisfied `FSS < 36` remission at baseline (`mean 38.0 ± 8.8`, `median 37.5 [31.5–46.0]`). Alongside the open-label unregistered probiotic, participants received weekly clinical dietitian consultations enforcing a `2000 kcal/day` diet with `30 g/day` soluble fiber, 3-day tryptophan restriction (`15 mg/kg/day`) before urine tests, and ongoing prebiotic lactulose or macrogol in 6 of 40 (15.0%) for worsening constipation.
- **Author disclosures credited (`PMC12787903`):** *"This study was not prospectively registered in a public clinical trial registry"*; *"it was an open-label trial, introducing potential placebo bias"*; urine-only, female-only, no strict FODMAP monitoring, unknown post-cessation durability; Figure 6 caption notes the post-treatment control comparison *"describes the degree of alignment with the reference range rather than placebo-controlled efficacy."*
- **Exact statistical power (`80%` power, two-sided `alpha = 0.05`, noncentral-t):** Case–control (40 vs 40) `MDE80 d = 0.634 SD`; paired pre–post (`n = 40`) `d_z = 0.454 SD` nominally (`0.624 SD` Bonferroni-13).
