# Azimi, Moreau et al. (2025, *IJMS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All figures below are recomputed live by `reproduce.py` directly from `PMC12386925` XML (`DOI 10.3390/ijms26167670`). No small counts or range ends are printed.

## 1. Per-Table Inverted Benjamini–Hochberg Audit (All 102 Cells in Tables 2–6)

Methods Section 4.8 states that Pearson correlations were computed in GraphPad Prism 8.0 and Benjamini–Hochberg false-discovery rate (FDR) adjustment was applied independently within each correlation table. Sorting each `(table, group)` column of size m by printed `p (adj)` and computing `p (adj) × (rank / m)` closely reproduces printed `p (raw)`:

| Table | Cells | `p (adj)` matches unadjusted 2-tail p (printed n) | `p (raw)` matches `p (adj) × (rank / m)` within 0.01 | Inverted-BH median abs error | Inverted-BH Pearson r | `p (raw)` below exact 2-tail p | `p (raw)` below exact 1-tail p | `p (adj) < p (raw)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Table 2 (Low FGF-21 symptoms) | 19 | 16 / 19 | 12 / 19 | 0.0040 | 0.8963 | 10 | 4 | 3 |
| Table 3 (Low FGF-21 DSQ PEM items) | 24 | 24 / 24 | 22 / 24 | 0.0025 | 0.9912 | 17 | 6 | 0 |
| Table 4 (Low FGF-21 DPEMQ items) | 42 | 7 / 42* | 34 / 42 | 0.0029 | 0.9174 | 25 | 1 | 2 |
| Table 5 (All-cohort BrainCheck) | 9 | 8 / 9 | 9 / 9 | 0.0000 | 0.99997 | 4 | 2 | 0 |
| Table 6 (High FGF-21 MFI-20 fatigue) | 8 | 7 / 8 | 8 / 8 | 0.0000 | 0.99999 | 4 | 0 | 0 |
| **Total (Tables 2–6)** | **102** | **62 / 102 (55 / 60 excl. Table 4)** | **85 / 102 (83.3%)** | **0.0025** | **0.9440** | **60** | **13** | **5** |

*In Table 4, evaluating exact two-tailed p-values at smaller effective degrees of freedom (effective sample sizes 6 for FM, 11 for ME, and 8 for ME + FM, consistent with Figure 3c–d low-FGF-21 BrainCheck subgroup counts) lowers median absolute error between `p (adj)` and exact unadjusted two-tailed p from 0.0781 to 0.0050 (FM), 0.0656 to 0.0035 (ME), and 0.0404 to 0.0061 (ME + FM). Partial correlation or covariate adjustment (reducing df from n - 2 to n - 5) increases rather than reduces p-values and cannot produce `p (raw) = p (adj) × (rank / m)` with r > 0.9999 in Tables 5 and 6.

### Illustrative cells
- Table 5 FM BrainCheck combined (n = 39, r = 0.12, exact 2-tail p = 0.467): printed `p (adj) = 0.45`, `p (raw) = 0.45 × 1/3 = 0.15`.
- Table 6 ME MFI-20 Mental Fatigue (n = 27, r = -0.53, exact 2-tail p = 0.0045): printed `p (adj) = 0.004`, `p (raw) = 0.004 × 1/2 = 0.002`.
- Table 3 ME DSQ "Dead, heavy feeling" (n = 17, r = -0.23, exact 2-tail p = 0.375): rank 1 of 8 yields `0.37 × 1/8 = 0.046`, printed as `p (raw) = 0.05, p (adj) = 0.37`.
- Five cells with `p (adj) < p (raw)`: Table 2 ME Cognitive (0.64 < 0.65), ME DSQ PEM (0.97 < 0.98), ME Mental SF-36 (0.097 < 0.098), Table 4 FM Pain all over (0.86 < 0.87), and ME + FM Dizziness (0.88 < 0.89).

## 2. True Benjamini–Hochberg 5% FDR Survival Across Tables 2–6

| Table | Cells | Claimed significant (`p (adj) < 0.05`) | True 5% BH per table (printed n) | Claimed flipping to null (printed n) | True 5% BH per table (effective DPEMQ n) | True 5% BH global (102 tests) |
|---|---:|---:|---:|---:|---:|---:|
| Table 2 | 19 | 5 | 2 | 3 of 5 | 1 (FM DSQ PEM only) | 1 |
| Table 3 | 24 | 7 | 3 | 4 of 7 | 3 | 1 |
| Table 4 | 42 | 6 | 2 | 4 of 6 | 0 (all 6 flip) | 2 |
| Table 5 | 9 | 3 | 2 | 1 of 3 | 2 | 1 |
| Table 6 | 8 | 2 | 1 | 1 of 2 | 1 | 0 |
| **Total** | **102** | **23** | **10** | **13 of 23 (56.5%)** | **7 (16 of 23, 69.6% flip)** | **5 (18 of 23, 78.3% flip)** |

Surviving larger-sample correlations under true per-table 5% BH-FDR (still unadjusted for sex, age, BMI, or medication):
- Table 5 ME BrainCheck Immediate Recognition (n = 62, r = +0.39): exact 2-tail p = 0.0017, per-table q = 0.0155, global q = 0.0473.
- Table 5 ME BrainCheck Delayed Recognition (n = 62, r = +0.33): exact 2-tail p = 0.0088, per-table q = 0.0396, global q = 0.0749.
- Table 6 ME high-FGF-21 MFI-20 Mental Fatigue (n = 27, r = -0.53): exact 2-tail p = 0.0045, per-table q = 0.0357, global q = 0.0507.

## 3. Cohort Sex Confounding (Table 1, N = 304) & Cross-Table Discrepancies

| Group | Total n | Female / Male | % Female | Odds ratio vs HC | Fisher exact p vs HC |
|---|---:|---:|---:|---:|---:|
| FM | 47 | 38 / 9 | 80.9% | 4.90 | 4.34e-4 |
| ME | 99 | 83 / 16 | 83.8% | 6.02 | 2.13e-6 |
| ME + FM | 104 | 94 / 10 | 90.4% | 10.90 | 2.95e-9 |
| Pooled patients | 250 | 215 / 35 | 86.0% | 7.13 | 2.64e-9 |
| Healthy controls (HC) | 54 | 25 / 29 | 46.3% | 1.00 (ref) | — |

- 4×2 chi-square across the four arms: chi-square = 44.35, p = 1.27e-9.
- Cross-table contradictions: ME + FM DPEMQ total prints r = +0.36 in Table 2 and r = -0.36 in Table 4 (both `p (raw) = 0.38, p (adj) = 0.38`); FM DSQ PEM (r = -0.90) prints `p (adj) = 0.0023` in Table 2 versus 0.005 in Table 3; ME DSQ PEM prints r = -0.001 (`p (adj) = 0.97`) in Table 2 versus r = -0.01 (`p (adj) = 0.98`) in Table 3.
- Additional design notes: diagnostic groups were reassigned via an internal 11-miRNA panel; FGF-21 cutoffs (0–50, 51–200, >200 pg/mL) were analyzed without formal interaction tests; Discussion extrapolates cross-sectional correlations to pharmacologic therapies (metformin, efruxifermin, SGLT2 inhibitors, PPAR-gamma agonists, senolytics).
- Two-sided 80% power thresholds (MDE80, alpha = 0.05) for Pearson |r|: 0.85 (n = 8), 0.79 (n = 10), 0.63 (n = 17), and 0.35 (n = 62).
