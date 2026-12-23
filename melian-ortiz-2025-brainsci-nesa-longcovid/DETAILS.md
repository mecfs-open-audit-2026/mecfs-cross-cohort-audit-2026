# Melián-Ortíz et al. (2025, *Brain Sci*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12110344` XML (`DOI 10.3390/brainsci15050510`) and ClinicalTrials.gov v2 JSON (`NCT05681455`). No small counts or range ends are printed.

## 1. Flagged Cells Across All 51 RM-ANOVA F-Tests & 34 Partial Eta-Squared Values

For a 2 (Group) × 3 (Time) mixed repeated-measures ANOVA at N = 16 (9 active, 7 sham), nominal degrees of freedom are df = (1, 14) for Inter Groups and df = (2, 28) for Time and Time × Group (Greenhouse–Geisser sphericity adjustment spans epsilon in [0.5, 1.0], i.e., df between (1, 14) and (2, 28)). Forty-six of 51 cells match exact p-values (44 of 51 match both p and partial eta-squared) to 3–4 decimals; the 7 flagged cells are:

| Table & outcome | Effect | Printed F | Printed p | Exact p at df = (1, 14) or (2, 28) | Minimum possible p (any error df) | Printed vs exact partial eta-squared | Audit note |
|---|---|---:|---:|---:|---:|---:|---|
| Table 2 `SDNN (ms)` | Inter Groups | 0.302 | 0.021 | 0.5913 | 0.5826 | — | Mathematically impossible (`p < 0.58` cannot occur for F = 0.302); removes the paper's sole claimed between-group p < 0.05 |
| Table 2 `PPT tibial (kg)` | Inter Groups | 0.344 | 0.064 | 0.5669 | 0.5575 | — | Mathematically impossible (`p < 0.55` cannot occur for F = 0.344) |
| Table 2 `PPT C5–C6 (kg)` | Time × Group | 0.88 | 0.916 | 0.4259 | 0.4148 | 0.006 vs 0.059 | Decimal shift in F (F = 0.088 gives p = 0.916, eta-squared = 0.0062) |
| Table 3 `SF-36 Physical function` | Time × Group | 0.0664 | 0.523 | 0.9359 | 0.9358 | 0.045 vs 0.005 | Decimal shift in F (F = 0.664 gives p = 0.523, eta-squared = 0.0453) |
| Table 2 `PPT tibial (kg)` | Time | 6.692 | 0.04 | 0.0042 | 0.0012 | 0.323 vs 0.323 | Dropped zero (0.004 printed as 0.04) |
| Table 2 `SDNN (ms)` | Time | 5.561 | 0.005 | 0.0093 | 0.0038 | 0.319 vs 0.284 | Partial eta-squared implies smaller error df (~23.7 rather than 28), yet F(2, 24) = 5.561 still gives p = 0.0104 (printed 0.005 matches `rMSSD` below) |
| Table 2 `rMSSD (ms)` | Time | 6.334 | 0.005 | 0.0054 | 0.0018 | 0.213 vs 0.311 | Partial eta-squared mismatch (0.312 printed as 0.213, implying df2 = 46.8) |

## 2. Abstract & Body-Text Discrepancies vs Tables 2 and 3

- **Abstract `SDNN`:** Abstract states *"SDNN increased in the experimental group (30.42 to 39.11 ms) but decreased in controls (31.88 to 28.73 ms) (p < 0.05)"*. Those numbers appear nowhere in the body or tables. Table 2 lists EG 49.06 (SD 29.31) → T1 149.52 (139.25) → T2 69.68 (58.33) ms and CG 84.65 (65.81) → T1 185.78 (161.57) → T2 42.26 (23.43) ms, with Time × Group F = 0.579 (p = 0.567) and corrected Inter Groups F = 0.302 (true p = 0.591). Both arms display roughly threefold mid-trial (`T1`) HRV spikes (`SDNN` 150–186 ms, `rMSSD` 188–244 ms, SDs up to 227 ms), suggesting unedited portable smartphone-ECG artifact.
- **Abstract `PPT C5–C6`:** Abstract states *"improved in the experimental group (2.1 to 3.5 kg/cm²) but remained stable in controls (p = 0.032)"*. Table 2 lists EG 1.43 (0.54) → 1.56 (0.68) → 1.87 (0.78) kg (+0.44 kg) and CG 1.52 (0.88) → 1.74 (1.74) → 1.92 (1.76) kg (+0.40 kg). Controls rose nearly identically to active; p = 0.032 is the pooled Time effect (Time × Group p = 0.916, Inter Groups p = 0.844).
- **Results `PPT D5–D6`:** Results text claims a Time × Group difference at D5–D6, whereas Table 2 prints F = 0.555, p = 0.580.
- **Discussion `rMSSD` and `SF-36`:** Discussion cites p = 0.193 for `rMSSD` (Table 2 prints 0.193 for heart rate Inter Groups; `rMSSD` Inter Groups is p = 0.411, Time × Group p = 0.682) and describes SF-36 bodily pain (p = 0.004) and vitality (p = 0.026) as *"not statistically significant"* (mixing pooled Time effects with null Time × Group interactions of p = 0.611 and p = 0.234; sham improved more on bodily pain, +21.9 vs +13.6).

## 3. Clinical Symptom Outcomes, 5% BH-FDR, & Registry Comparison

- **Recomputed Inter Groups across all 17 outcomes:** 0 of 17 reach p < 0.05 (0 of 17 pass 5% Benjamini–Hochberg FDR).
- **All 17 Time × Group interactions at 5% BH-FDR:** 0 of 17 pass (smallest exact q = 0.069, smallest printed q = 0.068). The two nominal interactions are `PPT tibial` (F = 6.186, p = 0.006, q = 0.068) and `Cortisol` (F = 5.751, p = 0.008, q = 0.068), where sham rose more from T0 to T2 (7.27 → 3.84 → 15.14 nmol/L, +7.87) than active (6.73 → 12.07 → 10.10 nmol/L, +3.37) following an unexplained T1 dip in sham.
- **Clinical scales (0 of 10 significant):** `MFIS` (Time × Group p = 0.846, Inter Group p = 0.978), `PSQI` (Time × Group p = 0.128, Inter Group p = 0.352), and all 8 `SF-36` subscales (Time × Group p = 0.089 to 0.839; Inter Group p = 0.129 to 0.909).
- **Registry (`NCT05681455`) & enrollment:** Methods states a target sample size of 60 (*"with 33 participants allocated to each group"*, which sums to 66); 16 women completed and were analyzed (9 active, 7 sham; 26.7% of target). `NCT05681455` lists status `UNKNOWN`, estimated enrollment 24, 1-year outcome timeframes (trial lasted 2 months / 15 sessions), and `EuroQol-5D` as a secondary outcome not reported in the article.
- **Power & disclosures:** Authors transparently disclosed triple-blinding, under-recruitment relative to N = 60, omission of multiple-testing correction, and non-confirmation of active efficacy over sham in Conclusions. At 9 versus 7 participants, two-sided MDE80 (alpha = 0.05) is 1.52 SD nominally and 2.29 SD under Bonferroni adjustment across 17 outcomes.
