# Detailed Verification Notes — Syed et al. / Hwang Lab (2026, `PMC13732061`)

Technical supplement to [README.md](README.md). All computations below reproduce
directly from the public Figshare deposit `34050537`
([`figshare.com/s/40162a666abbe33b0a6b`](https://figshare.com/s/40162a666abbe33b0a6b))
via [`reproduce.py`](reproduce.py).

## 1. Whole-Hippocampal Metabolomics (`NHLB-01-25VW+`, 980 Biochemicals)

Exact group sizes inferred from `% Filled Values` are n = 5 (`WT_M`, `TG_M`, `WT_F`,
`TG_F`, `WASF3_WT`, `HET_F`) and n = 6 (`KO_F`), with 0 males in `KO/HET`.

| Contrast | n tested | p <= 0.05 (expected null) | Median p | Metabolon q <= 0.05 (<= 0.10) | BH-FDR <= 0.05 (<= 0.10) | Min p |
|---|---:|---:|---:|---:|---:|---:|
| `ANOVA Cond` (`TG` vs `WT`) | 980 | 42 (49.0) | 0.488 | 1 (1) | 1 (1) | 1.48e-06 |
| `TG_F` vs `WT_F` (5 vs 5) | 980 | 22 (49.0) | 0.550 | 0 (0) | 0 (0) | 6.00e-04 |
| `TG_M` vs `WT_M` (5 vs 5) | 980 | 40 (49.0) | 0.538 | 2 (3) | 2 (3) | 9.73e-11 |
| `HET_F` vs `WASF3_WT` (5 vs 5) | 975 | 39 (48.8) | 0.521 | 0 (0) | 0 (0) | 3.00e-03 |
| `KO_F` vs `WASF3_WT` (6 vs 5) | 976 | 97 (48.8) | 0.433 | 2 (2) | 2 (2) | 2.44e-05 |
| `KO_F` vs `HET_F` (6 vs 5) | 976 | 62 (48.8) | 0.452 | 0 (0) | 0 (0) | 1.40e-03 |
| Positive control: `ANOVA Sex` (M vs F) | 980 | 120 (49.0) | 0.420 | 28 (42) | 27 (40) | 2.33e-09 |

Key metabolomics details:

- In `ANOVA Cond` (42 hits vs 49.0 expected, binomial SD ~ 6.8), the lone q <= 0.05
  hit `azelate` shifts 6.30x in `TG_M` versus 0.58x in `TG_F` and 0.40x in `KO_F`.
- All 17 Figure 3 glycolysis, TCA, and CoA metabolites have p >= 0.135 in `TG_F` and
  p >= 0.196 in `TG_M` (0 of 17 below 0.05 in `TG_M`, `TG_F`, or `ANOVA Cond`,
  q = 0.922–0.995), including `F1,6BP` in `TG_F` (0.68x, p = 0.135, cited in text as
  "depletion"). With n = 5 per group, moderate effects cannot be excluded.
- Within-line `KO/HET` dose ordering (without any cross-line wild-type comparison):
  monotonic `WT < HET < KO` holds for `glucose` (`KO/WT` 2.73x, p = 0.0386, q = 0.403;
  `KO` vs `HET` p = 0.129), `G6P` (1.70x, p = 0.0256, q = 0.323), `F6P` (1.97x,
  p = 0.0084, q = 0.268; `KO` vs `HET` p = 0.0019), `F1,6BP` (2.04x, p = 0.0135,
  q = 0.268), `DHAP` (2.27x, p = 0.0034, q = 0.268), `galactose 1-phosphate` (3.04x,
  p = 2.44e-05, q = 0.020; `KO` vs `HET` p = 0.0165), and `cytidine` (1.28x,
  p = 6.77e-05, q = 0.028; `KO` vs `HET` p = 0.0041).
- Wild-type line difference (`WASF3_WT` ~12 wk vs `WT_F` ~6 mo, different genetic
  strains): 163 of 980 biochemicals (16.6%) differ > 1.5x, and 53 of 980 (5.4%)
  differ > 2.0x. Median `|log2 ratio vs WT_F|` is similar across all three KO-line
  groups (0.230 `WASF3_WT`, 0.206 `HET_F`, 0.201 `KO_F`) versus within-line medians
  (`TG_F/WT_F` = 0.136, `KO_F/WASF3_WT` = 0.124), so the two lines cannot be compared
  directly.
- Four exact spreadsheet transcription discrepancies (`Filter by name of compound ` vs
  `HEATMAP.XLSX`): `Gal-1P` (`TG_F`) is blank vs 0.68; `F6P` (`TG_F`) is stored as
  0.04791667 (= 69/1440, an Excel `'1:09'` time serial) vs 0.69; `PEP` (`TG_F`) is
  0.14 vs 0.74; `F1,6BP` (`HET_F`) is stored as text `'1,54'`. Whether these summary
  cells were used to plot Figure 3 is unknown.

## 2. Seahorse, Behavioral, Cellular, and Western Blot Panels

| Panel | Assay / raw n | Recomputed result | Audit note |
|---|---|---|---|
| `Fig 2C` (OCR) | Seahorse OCR (`Tg` 3v5, `KO` 5v4) | `Tg` -46.6% [-78.4%, -14.8%] (Welch p = 0.0125, MWU 0.0357); `KO` +61.4% [+22.2%, +100.6%] (Welch p = 0.0126, MWU 0.0159) | Reproduces paper's respiration result |
| `Fig 2C` (ECAR) | Seahorse ECAR (`Tg` 3v5, `KO` 5v4) | `Tg` +18.4% [-11.5%, +48.3%] (Welch p = 0.166, MWU 0.368); `KO` -0.6% [-35.6%, +34.3%] (Welch p = 0.967, MWU 1.000) | Not significant, wide CIs; paper calls Tg "a trend"; col 5 header mislabeled `'WASF3Tg'` |
| `Fig 1i` / `S1` | `Tg` fear conditioning (12 vs 10) | Cued -20.47 [-31.69, -9.25] (Welch p = 0.0011, MWU 0.0022); contextual -7.55 [-22.23, +7.13] (p = 0.295) | Cued reproduces; contextual not sig. (wide CI); deposit has 12 controls (6F+6M) and 10 Tg (5F+5M) vs legend 10/group (5F+5M) |
| `Fig 4a` | `KO` fear conditioning (CRISPR 8v8, CMV-Cre 11v11) | CMV-Cre cued +25.22 [+6.40, +44.05] (Welch p = 0.0117), cue genotype x model interaction p = 0.0166; CRISPR cued -6.07 [-23.02, +10.88] (p = 0.451); CMV-Cre contextual +10.73 [-2.18, +23.63] (p = 0.098), interaction p = 0.468 | Cued and CRISPR-WT similarity match paper text; contextual not sig. (wide CI) |
| `Fig S2` | 6-day spatial maze (8 vs 8 per sex) | F mean D1–6 p = 0.147 / Day 6 0.440; M mean 0.788 / Day 6 0.839 | Not significant, wide CIs; probe columns jump to 14 vs 13 F while M flips (p = 0.709) |
| `Fig 1f` | Subcellular ROIs (463 / 603 / 475) | `wasf3` vs ctl g = -0.604 (Welch p = 6.35e-18); `wasf3Δ` vs ctl Welch p = 0.0118, MWU p = 0.251 | Pooled subcellular ROIs with no animal or cell IDs |
| `Fig 1h` | Brain WB (`WASF3` n = 6, `ATPIF1` n = 4, `PKM1` n = 6) | `WASF3` p = 0.0058, `ATPIF1` p = 0.0342, `PKM1` Welch p = 0.1057 (MWU 0.1320) | Per-blot control normalization (`sum = 2.000` per pair) understates control variance |
| `Fig 2b` / `4d` | Brain WB (n = 3 vs 3 every group) | All MWU p = 0.10 (mathematical minimum for 3 vs 3) | `PFKL` KO Welch p = 0.051, `PKM1` het 0.060, `MTCO1` het 0.252 |
| `Fig 4c` | `WASF3` vs `ATPIF1` (n = 6 points) | All r = -0.961 (p = 0.0023); excluding two 0.0 KO points (n = 4): p = 0.0722 | 6 points including 2 zero-value KO points |
| `Fig S3` / `S8b` | Open-field & workbook hygiene | Male `Tg` lower open-field activity (60.8 vs 86.2, p = 0.0091); female block B missing 0–10 bin label | All 4 supplemental workbooks (`S1`, `S2`, `S3`, `S8b`) carry an identical leftover `Cre` qPCR `Sheet1`; `S8b` has 8 `#DIV/0!` cells |

## 3. External Human Genetics Context

For broader context (not computed inside `reproduce.py`), `WASF3` shows no gene-level
association in UK Biobank 500k whole-genome sequencing (p > 0.10 across EUR ME/CFS
gene-burden models) or DecodeME (`MAGMA Z = -1.35`). Genetic association tests of
inherited variants do not bear on stress-induced protein expression.
