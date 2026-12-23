# Stroman, Staud & Pukall (2025, *PLOS ONE*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from *PLOS ONE* `S1 Appendix` and `S2 Appendix` DOCX files, `PMC11759356` JATS XML, and `stromanp/pantheon-fMRI` (`scripts/pypreprocess.py`, `scripts/pysapm.py`) (`DOI: 10.1371/journal.pone.0316672`). Raw Figshare neuroimaging archives (`27103864`, `27105808`) returned HTTP 403 and were not accessed. Zero raw participant IDs, zero individual min–max ranges, and zero `< 5` medication cells or complements are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC11759356`) reports or provides | Independent verification on public files | Assessment |
|---|---|---|---|
| Open tables, code & PVD control contrast | Releases `S1–S5` appendices and `pantheon-fMRI` repository; includes a separate provoked vestibulodynia (PVD) comparator processed with the same pipeline | Confirmed; `S2.1–S2.8` match Main Table 2 without sort-scrambling, and `pysapm.py` includes an optional `fft_bandpass_filter` | Fair credit for transparency and negative-control cohort |
| Connectivity ANCOVAs (`S2.1–S2.8`, 1,320 F-tests) | Reports widespread fibromyalgia connectivity differences | `0 / 1,320` BH-FDR `q < 0.05` (`min q = 0.656`), `0 / 165` inside every individual table, only `11 / 1,320` (`0.83%`) at `p < 0.01` (below 1% chance) | Indistinguishable from global null after multiplicity adjustment |
| Initial-rise ANCOVAs (`S2.9–S2.12`, 168 F-tests) | Reports persistent region-specific initial-rise shifts and questionnaire interactions | `0 / 168` pooled BH-FDR (`min q = 0.067`) and `0 / 1,488` all `S2` (`min q = 0.392`); Group main effect shows whole-brain shift (`30 / 56` `p < 0.05`, `15 / 56` Group-only BH) while Interaction is null (`3 / 56`, `0 / 56` BH) | Whole-brain group shift remains open to age- and drug-adjusted check; interactions null |
| `S2.9–S2.12` region-label corruption & missing `COMPASS-31` | Presents 4 initial-rise tables across 14 regions | All `4 / 4` tables sort numeric `F`/`p` descending while freezing Column A (`Region`), giving **`11 / 11` wrong region names** in `S2.10–S2.11` vs Main `Table 3`; `COMPASS-31` omitted | Deterministic Excel single-column sort scramble |
| `S2.1–S2.8` SEM mislabeled as `s.d.` | Column headers print `(mean ± s.d.)` | Same numbers appear as SEM in Main `Table 1`; across 252 rows with `F > 0.5`, median `F_if_SD/F_rep = 18.80` vs `F_if_SEM/F_rep = 1.02` | Header mislabeling across all 8 connectivity tables |
| Unadjusted age & antidepressant/SNRI confounding | Brain fMRI FM `48.8 ± 12.7` vs HC `37.9 ± 10.4` yr; most FM on antidepressants, half (`10 / 20`) on SNRIs; eye-tracking reports `+25%` pupil area | Unadjusted `+10.9 yr` gap (`Welch t = 2.87, p = 0.0069, d = 0.93`); `10 vs 10` SNRI BOLD check underpowered (`MDE80 = 1.32 SD`); zero medication/SNRI disclosure in eye-tracking pupil cohort | Age and mydriatic SNRI confounding unadjusted |

## 2. Complete `S2 Appendix` Multiplicity Audit (`1,488` F-Tests)

| Family / effect subset | Tests (`N`) | `p < 0.05` (`%`, expected) | `p < 0.01` (`%`, expected) | `p < 9.6e-4` | BH-FDR `q < 0.05` (`min q`) |
|---|---:|---:|---:|---:|---:|
| **`S2.1–S2.8` (Connectivity `DB`)** | **1,320** | 84 (6.36%, exp 66.0) | **11 (0.83%, exp 13.2)** | 1 | **0 / 1,320** (`0.656`) |
| Within any single `S2.1–S2.8` table | 165 × 8 | 4–17 / table | 0–3 / table | 0–1 | **0 / 165 in all 8 tables** |
| **`S2.9–S2.12` (Initial Rise, pooled)** | **168** | 48 (28.57%, exp 8.4) | 19 (11.31%, exp 1.7) | 2 | **0 / 168** (`0.067`) |
| `S2.9–S2.12` — `Group` main effect only | 56 | 30 (53.6%) | — | — | 15 / 56 (`0.022`) |
| `S2.9–S2.12` — `Covariate` effect only | 56 | 15 (26.8%) | — | — | **0 / 56** (`0.076`) |
| `S2.9–S2.12` — `Interaction` effect only | 56 | 3 (5.4%) | — | — | **0 / 56** (`0.515`) |
| **All `S2` Pooled (`S2.1–S2.12`)** | **1,488** | 132 (8.87%, exp 74.4) | 30 (2.02%, exp 14.9) | 3 | **0 / 1,488** (`0.392`) |

## 3. Exact `p`-Triplet Verification of `S2.10–S2.11` Sort Scramble vs. Main `Table 3`

All four initial-rise tables (`S2.9–S2.12`) freeze Column A in identical order (`AC, PC, FOrb, Thalamus, HG, IC, Accumbens, Amygdala, Hippocampus, Hypothalamus, PAG, VTA, LC, PBN`) while sorting numeric columns strictly descending by `F_group`. Every overlapping row in `S2.10` and `S2.11` (`11 / 11`) carries the wrong anatomical region name:

| Table (`Covariate`) | Printed `S2` label (Row) | Exact `(p_group, p_cov, p_int)` triplet | True Main `Table 3` region | Label wrong? |
|---|---|---|---|:---:|
| `S2.10` (`STAI-Y-1`) | `AC` (Row 1) | `0.0008, 0.0987, 0.6997` | `F. Orb.` | **Yes** |
| `S2.10` (`STAI-Y-1`) | `PC` (Row 2) | `0.0025, 0.0058, 0.4159` | `IC` | **Yes** |
| `S2.10` (`STAI-Y-1`) | `FOrb` (Row 3) | `0.0033, 0.0759, 0.6343` | `Hypoth.` | **Yes** |
| `S2.10` (`STAI-Y-1`) | `Thalamus` (Row 4) | `0.0075, 0.0902, 0.674` | `PC` | **Yes** |
| `S2.10` (`STAI-Y-1`) | `PAG` (Row 11) | `0.1354, 0.0056, 0.8045` | `Amygdala` | **Yes** |
| `S2.10` (`STAI-Y-1`) | `LC` (Row 13) | `0.3658, 0.0027, 0.6832` | `N. Acc.` | **Yes** |
| `S2.11` (`STAI-Y-2`) | `AC` (Row 1) | `0.0029, 0.1468, 0.0979` | `Hypoth.` | **Yes** |
| `S2.11` (`STAI-Y-2`) | `PC` (Row 2) | `0.0049, 0.0924, 0.5547` | `Thalamus` | **Yes** |
| `S2.11` (`STAI-Y-2`) | `FOrb` (Row 3) | `0.0056, 0.615, 0.2657` | `Hippocamp.` | **Yes** |
| `S2.11` (`STAI-Y-2`) | `Thalamus` (Row 4) | `0.0066, 0.0146, 0.1237` | `IC` | **Yes** |
| `S2.11` (`STAI-Y-2`) | `IC` (Row 6) | `0.0277, 0.0026, 0.2851` | `HG` | **Yes** |

## 4. SEM-vs-SD Verification, `S1` One-Sided `p`, `pantheon-fMRI` Code & `MDE80`

- **SEM mislabeled as `s.d.` (`S2.1–S2.8`):** Reported `F` and `p` match `F(1, 33)` to median `|p_diff| = 8.32e-4`. Across all 252 rows with `F_rep > 0.5`, treating printed errors as SD yields median `F_if_SD / F_rep = 18.80` (`IQR 11.50–26.31`), whereas treating them as SEM yields median `F_if_SEM / F_rep = 1.02` (`IQR 0.62–1.41`).
- **`S1 Appendix` (`n = 40` points, `df = 38`):** `HC R = 0.263` gives `t = 1.680` -> one-sided `p = 0.0505` (printed `0.051`), **two-sided `p = 0.1011`**; `FM R = 0.446` gives `t = 3.072` -> one-sided `p = 0.0020` (printed `0.0018`), **two-sided `p = 0.0039`**, unadjusted for fMRI autocorrelation or `±TR/2` lag maximization.
- **`pantheon-fMRI` (`scripts/pypreprocess.py`):** Line 606 hardcodes `ndrop = 2  # make this an input` (vs Methods' 3 frames); lines 587–589 regress only translation columns `['dx', 'dy', 'dz']` with no rotations or drift terms in `cleandata`. Fair credit: `scripts/pysapm.py` defines an optional `fft_bandpass_filter`.
- **Exact `MDE80` (80% power, two-sided Cohen's `d`):** Brain fMRI `FM(20) vs HC(17)` = **0.95 SD** (`p = 0.05`), **1.18 SD** (`0.01`), **1.48 SD** (`9.6e-4`); Brainstem/cord `15 vs 15` = **1.06 / 1.33 / 1.68 SD**; SNRI+ vs SNRI- `10 vs 10` = **1.32 / 1.69 / 2.19 SD**; Eye-tracking `26 vs 10` = **1.07 / 1.34 / 1.68 SD**.
