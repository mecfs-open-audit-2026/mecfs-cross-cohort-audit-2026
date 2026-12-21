# Syed et al. / Hwang Lab (Oct 2026, *PNAS*) — WASF3 Brain Metabolomics, Seahorse & Behavioral Source-Data Audit

- **Publication:** Syed et al. (Paul M. Hwang lab, NHLBI/NIH), *"Stress-inducible WASF3 regulates brain metabolism and cognitive function"*, *PNAS* (Oct/Nov 2026), DOI [`10.1073/pnas.2617198123`](https://doi.org/10.1073/pnas.2617198123), [`PMC13732061`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13732061/), PMID `42945241`.
- **Public Source-Data Deposit:** Figshare article `34050537` ([`figshare.com/s/40162a666abbe33b0a6b`](https://figshare.com/s/40162a666abbe33b0a6b); `24` files, including `14` Excel workbooks and the complete `980`-biochemical Metabolon `NHLB-01-25VW+` brain metabolomics heatmap; `~3 s` runtime once downloaded).

---

## Plain-English Summary

Syed et al. (*PNAS*, Oct 2026) reported that overexpressing the stress-inducible protein **WASF3** in mouse brain disrupts mitochondrial respiration, alters brain glycolysis, and impairs memory, while knocking out `WASF3` enhances brain glycolysis and protects cognitive performance under stress. Auditing the authors' released Figshare source spreadsheets directly highlights five concrete statistical and data-hygiene issues: (1) across all **`980`** brain metabolites in the Metabolon dataset (`n = 5` mice per group, `n = 6` in `KO`, and zero males profiled in the `KO/HET` arm), **`WASF3` transgenic overexpression produces fewer nominal `p <= 0.05` hits than expected by chance (`42/980` vs `49.0` expected; `0/980` in `TG_F` at `q <= 0.10`; `0/17` Figure 3 glycolysis/TCA metabolites at `p < 0.05`)**, and its lone `q < 0.05` hit (`azelate`) flips direction between males (`6.30×`) and females (`0.58×`) while dropping similarly in `KO` females (`0.40×`); (2) **the two female wild-type control colonies (`WASF3_WT` from the `KO/HET` experiment vs `WT_F` from the `TG` experiment) differ substantially across the metabolome (`163/980 = 16.6%` differ `> 1.5×`; `median |log2FC| = 0.230`, larger than within-experiment `TG_F/WT_F = 0.136` or `KO_F/WASF3_WT = 0.124`)** — on upper glycolysis and both `q < 0.05` `KO` hits (`galactose 1-phosphate`, `cytidine`), `WASF3_WT` sits `0.28–0.82×` of `WT_F`, placing `KO_F` at **`0.76–1.08×`** normal `WT_F` levels (a cross-experiment baseline shift that cannot be resolved without per-mouse batch records); (3) the Figure 3 summary table contains **four transcription discrepancies** against the primary Metabolon workbook (`Gal-1P` blank in `TG_F`, `F6P` stored as Excel time serial `0.0479167` [`1:09`] instead of `0.69`, `PEP` entered as `0.14` vs `0.74`, and `F1,6BP` entered as text `'1,54'`); (4) the authors' own **Seahorse ECAR glycolysis assay (`Fig 2C`) is null in both `Tg` (`p = 0.166`) and `KO` (`p = 0.967`)** (with column 5 labeled `'WASF3Tg'`), `Fig 1f` pools `463 / 603 / 475` subcellular ROIs without animal/cell IDs, `Fig 1h` normalizes control pairs to sum to `2.000` (`PKM1 p = 0.106`), and `Fig 2b`/`4d` rely on `n = 3 vs 3`; and (5) **hippocampal contextual fear conditioning (`Fig 1i/S1` Tg `p = 0.295`; `Fig 4a` KO `p = 0.098`, `KO × Stress p = 0.468`) and 6-day spatial maze learning (`Fig S2`, `p = 0.147–0.839`) are null**, while independent human genetics in UK Biobank `500k` WGS (`p > 0.10` across all ME/CFS burden models) and DecodeME (`MAGMA Z = -1.35`) show no genetic association at `WASF3`. Taken together, the released mouse source workbooks do not establish a statistically robust brain glycolytic shift or hippocampal learning defect attributable to `WASF3`. *(Research use only — not clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Exact group sizes recovered mathematically from Metabolon `% Filled Values`: `n = 5` (`WT_M`, `TG_M`, `WT_F`, `TG_F`, `WASF3_WT`, `HET_F`) and `n = 6` (`KO_F`), with `0` males in `KO/HET`.
  - Metabolome-wide FDR across `980` biochemicals: `ANOVA Cond (TG vs WT)` `42/980` `p <= 0.05` (`49.0` null expectation, `1` `q <= 0.05` [`azelate`, sex-discordant `6.30× M` vs `0.58× F` and `0.40× KO_F`]); `TG_F` `22/980` (`0/980` `q <= 0.10`); `HET_F` `39/975` (`0/975` `q <= 0.10`); positive-control `ANOVA Sex` `120/980` (`28/980` `q <= 0.05`); `0/17` Figure 3 glycolysis/TCA/CoA metabolites reach `p < 0.05` in `TG_M`, `TG_F`, or `ANOVA Cond` (`q = 0.922–0.995`).
  - Female WT control divergence (`WASF3_WT` vs `WT_F`): `163/980 (16.6%)` differ `> 1.5×` (`53/980` `> 2.0×`), median `|log2FC| = 0.230` (larger than within-experiment `TG_F/WT_F = 0.136` or `KO_F/WASF3_WT = 0.124`). Against `WT_F`, `WASF3_WT` sits at `0.28–0.82×` on upper glycolysis and `q < 0.05` KO hits, `HET_F` at `0.37–0.90×`, and `KO_F` at `0.76–1.08×` (`glucose 0.76×`, `G6P 0.91×`, `F6P 0.97×`, `F1,6BP 1.08×`, `DHAP 1.07×`, `PEP 0.77×`, `Gal-1P 0.91×`, `cytidine 1.05×`).
  - Four exact cell discrepancies in `Filter by name of compound ` vs `HEATMAP.XLSX` (`Gal-1P TG_F` blank vs `0.68`; `F6P TG_F` `0.0479167` [`1:09`] vs `0.69`; `PEP TG_F` `0.14` vs `0.74`; `F1,6BP HET_F` text `'1,54'`), plus null `Fig 2C` Seahorse ECAR (`Tg p = 0.166 / MWU 0.368`; `KO p = 0.967 / MWU 1.000`, col 5 header `'WASF3Tg'`), `Fig 1f` pooled ROI counts (`463/603/475`), `Fig 1h` pairwise control sums `[2.0, 2.0, 2.00008]` & `[2.0, 2.0]` (`PKM1 p = 0.1057`), `Fig 2b`/`4d` `n = 3 vs 3` (`MWU = 0.10`), null contextual fear conditioning (`Fig 1i/S1` `p = 0.295`; `Fig 4a` `p = 0.098`, `KO × Stress p = 0.468`), null 6-day maze (`Fig S2`, `p = 0.147–0.839`), male `Fig S3` hypoactivity (`p = 0.0091`), and identical leftover `Cre` qPCR `Sheet1` across `S1/S2/S3/S8b` with `8` `#DIV/0!` errors in `S8b`.
- **Remains open (not established by this check):**
  - Individual per-mouse Metabolon raw peak areas (prior to group-mean aggregation) are not included in the released heatmap workbook, and comparing `KO_F` to `WT_F` is a cross-experiment comparison; per-mouse batch and dissection-time records would be needed to separate colony/batch drift in `WASF3_WT` from a true knockout effect.
  - Two findings in the released workbooks do reach nominal two-sided significance (`Fig 2C` Seahorse OCR `Tg p = 0.0125`, `KO p = 0.0126`, though with `n = 3 vs 5` and `5 vs 4`; and amygdala-mediated Auditory Cue freezing in `Fig 1i/S1` `p = 0.0011` and `Fig 4a` `p = 0.0117`), warranting independent replication with larger pre-registered sample sizes, blinded scoring, and locomotor control.
  - External human genetic nulls (`WASF3` in UKB `500k` WGS EUR `p > 0.10` across all 10 collapsing models and DecodeME `MAGMA Z = -1.35`) come from separate public GWAS/WGS resources and are cited as translational context rather than computed inside `reproduce.py`.

## Specific Questions for Authors / Reviewers

1. **Control-colony baseline shift in `WASF3_WT` (`NHLB-01-25VW+`):** Were the `n = 5` `WASF3_WT` female brain samples dissected, freeze-clamped, or processed in a separate batch or with longer post-mortem ischemia than `WT_F` and `KO_F` (accounting for the `2.0–3.6×` lower glucose, Gal-1P, and hexose phosphates relative to `WT_F`), and do any `KO` glycolysis differences remain after accounting for inter-experiment baseline variation?
2. **Figure 3 summary-sheet transcription discrepancies & multiplicity:** Were the three `TG_F` entries in `Filter by name of compound ` (`Gal-1P` blank, `F6P = 0.0479` [`1:09`], `PEP = 0.14` vs `0.74`) used when plotting Figure 3, and how does the brain glycolysis claim reconcile with `0/17` glycolysis/TCA metabolites reaching `p < 0.05` in `Tg` brains and null Seahorse ECAR in both `Tg` (`p = 0.166`) and `KO` (`p = 0.967`)?
3. **Mouse-level clustering (`Fig 1f`), pairwise blot normalization (`Fig 1h`), and behavioral specificity (`Fig 1i/4a/S2/S3`):** When `Fig 1f` subcellular measurements (`n = 463 / 603 / 475`) are aggregated to biological animal/cell means and `Fig 1h` blots are analyzed without pairwise control sum-to-2 rescaling, what are the animal-level effect sizes and `p`-values? Furthermore, given null hippocampal contextual fear conditioning (`Fig 1i/S1 p = 0.295`, `Fig 4a p = 0.098`, interaction `p = 0.468`), null 6-day spatial learning (`Fig S2 p = 0.147–0.839`), and male Tg hypoactivity (`Fig S3 p = 0.0091`), how do the authors separate amygdala/locomotor effects from hippocampal cognitive function?

---

## Exact Numbers & Reproduction

### 1. Brain Metabolomics (`NHLB-01-25VW+`, `980` Biochemicals, `n = 5`–`6`/group)

| Contrast | `n` Tested | `p <= 0.05` (Expected Null) | Median `p` | Metabolon `q <= 0.05` (`<= 0.10`) | BH-FDR `<= 0.05` (`<= 0.10`) | Min `p` |
|---|---:|---:|---:|---:|---:|---:|
| **`ANOVA Cond (TG vs WT)`** | `980` | **`42`** (`49.0`) | `0.488` | `1` (`1`) | `1` (`1`) | `1.48e-06` |
| **`TG_F vs WT_F`** (`n = 5 vs 5`) | `980` | **`22`** (`49.0`) | `0.550` | **`0` (`0`)** | **`0` (`0`)** | `6.00e-04` |
| **`TG_M vs WT_M`** (`n = 5 vs 5`) | `980` | `40` (`49.0`) | `0.538` | `2` (`3`) | `2` (`3`) | `9.73e-11` |
| **`HET_F vs WASF3_WT`** (`n = 5 vs 5`) | `975` | `39` (`48.8`) | `0.521` | **`0` (`0`)** | **`0` (`0`)** | `3.00e-03` |
| **`KO_F vs WASF3_WT`** (`n = 6 vs 5`) | `976` | `97` (`48.8`) | `0.433` | `2` (`2`) | `2` (`2`) | `2.44e-05` |
| **`KO_F vs HET_F`** (`n = 6 vs 5`) | `976` | `62` (`48.8`) | `0.452` | **`0` (`0`)** | **`0` (`0`)** | `1.40e-03` |
| *Positive control:* **`ANOVA Sex (M vs F)`** | `980` | `120` (`49.0`) | `0.420` | **`28` (`42`)** | **`27` (`40`)** | `2.33e-09` |

- **Cross-experiment female WT control divergence (`WASF3_WT` vs `WT_F`):** `163/980 (16.6%)` differ `> 1.5×`, `53/980 (5.4%)` `> 2.0×`, median `|log2FC| = 0.230` vs within-experiment `TG_F/WT_F = 0.136` and `KO_F/WASF3_WT = 0.124` (note: `KO_F` vs `WT_F` is cross-experiment).
- **KO glycolysis & `q < 0.05` hits compared against `WT_F`:** `galactose 1-phosphate` (`WASF3_WT/WT_F = 0.30×`, `HET/WT_F = 0.53×`, **`KO/WT_F = 0.91×`**), `glucose` (`0.28×` → **`0.76×`**), `G6P` (`0.54×` → **`0.91×`**), `F6P` (`0.49×` → **`0.97×`**), `F1,6BP` (`0.53×` → **`1.08×`**), `DHAP` (`0.47×` → **`1.07×`**), `PEP` (`0.64×` → **`0.77×`**), `cytidine` (`0.82×` → **`1.05×`**).
- **Figure 3 glycolysis/TCA/CoA in `TG`:** **`0 / 17`** reach `p < 0.05` in `TG_M`, `TG_F`, or `ANOVA Cond` (`q = 0.922–0.995`).
- **Figure 3 sheet discrepancies (`Filter by name of compound ` vs `HEATMAP.XLSX`):** `Gal-1P [TG_F]` blank vs `0.68`; `F6P [TG_F]` `0.04791667` (`1:09` time serial) vs `0.69`; `PEP [TG_F]` `0.14` vs `0.74`; `F1,6BP [HET_F]` text `'1,54'`.

### 2. Cellular, Western Blot, Seahorse & Behavioral Panels

| Panel | Assay / Raw `n` | Recomputed Result | Audit Note |
|---|---|---|---|
| **`Fig 1f`** | Subcellular ROIs (`463 / 603 / 475`) | `wasf3 vs ctl g = -0.604, Welch p = 6.35e-18`; `wasf3Δ vs ctl Welch p = 0.0118, MWU p = 0.251` | Pooled subcellular ROIs with no animal/cell IDs |
| **`Fig 1h`** | Brain WB (`WASF3 n=6`, `ATPIF1 n=4`, `PKM1 n=6`) | `WASF3 p = 0.0058`, `ATPIF1 p = 0.0342`, **`PKM1 Welch p = 0.1057 (MWU 0.1320)`** | Control pairs sum to `2.000` (`ATPIF1` ctl `SD = 0.0085`) |
| **`Fig 2b` / `4d`** | Brain WB (`n = 3 vs 3` every group) | All `MWU p = 0.10` (mathematical minimum for `3 vs 3`) | `PFKL KO` Welch `p = 0.051`, `PKM1 het` `0.060`, `MTCO1 het` `0.252` |
| **`Fig 2C`** | Seahorse **ECAR** (`Tg 3v5`, `KO 5v4`) | **`Tg Welch p = 0.166 (MWU 0.368)`**; **`KO Welch p = 0.967 (MWU 1.000)`** | Both ECAR glycolysis tests null; col 5 header typo `'WASF3Tg'` |
| **`Fig 4c`** | `WASF3` vs `ATPIF1` (`n = 6` pts) | All `r = -0.961 (p = 0.0023)` → excl. two `0.0` KO pts (`n = 4`): **`p = 0.0722`** | Anchored by two zero-value knockout points |
| **`Fig 1i` / `S1`** | `Tg` Contextual Fear Conditioning (`12 vs 10`) | **Pooled `p = 0.295` (`MWU 0.448`; `F p = 0.802`, `M p = 0.298`)** | Hippocampal contextual null; `Fig 1i` == pooled `Fig S1` |
| **`Fig 4a`** | `KO` Contextual Fear Conditioning (`8v8`, `11v11`) | **Block 2 `Welch p = 0.098 (MWU 0.066)`; `KO × Stress p = 0.468`** | Fails `p < 0.05` on main contrast and interaction |
| **`Fig S2`** | 6-Day Spatial Maze (`n = 8 vs 8`/sex) | **`F Mean D1–6 p = 0.147 / Day 6 0.440`; `M Mean 0.788 / Day 6 0.839`** | Null learning curves; probe cols jump to `14 vs 13` F while M flips (`p = 0.709`) |
| **`Fig S3` / `S8b`** | Open-Field & Workbook Hygiene | Male `Tg` hypoactive (`60.8 vs 86.2, p = 0.0091`); `F` block B missing `0–10` bin | All `4` supp files carry leftover `Cre` qPCR `Sheet1`; `8` `#DIV/0!` in `S8b` |

### Run

```bash
python hwang-2026-wasf3-brain/reproduce.py
# If Figshare returns HTTP 403 to automated HTTP clients, download the public archive
# from https://figshare.com/s/40162a666abbe33b0a6b and pass --zip or --data-dir:
python hwang-2026-wasf3-brain/reproduce.py --zip /path/to/figshare_34050537.zip
python hwang-2026-wasf3-brain/reproduce.py --data-dir /path/to/extracted_source_data
```
