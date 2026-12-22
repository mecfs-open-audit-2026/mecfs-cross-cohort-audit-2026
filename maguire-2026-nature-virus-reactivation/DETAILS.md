# Detailed Verification Notes: Maguire et al. (*Nature*, 2026)

This document records the complete numerical tables, code-audit excerpts,
sensitivity checks, and sequencing-batch audits summarized in
[README.md](README.md). Every value is recomputed live by
[reproduce.py](reproduce.py) from the public Zenodo deposit
[`10.5281/zenodo.19657241`](https://doi.org/10.5281/zenodo.19657241)
(`chronic_viruses_manuscript.zip`, 40.4 MB). Zero participant or sample
identifiers are printed or stored. Research use only; not clinical advice.

---

## 1. Acute-Phase Viral Reactivation (<= 40 Days) and Herpesvirus Long COVID Null

### 1.1 Acute COVID-19 Severity and Mortality Signals (`Figure 2` Source Tables)

| Virus and compartment | Acute TG1–TG5 `clmm` raw p | TG1–TG5 BH p.adj | TG4 1-yr mortality Cox `Chisq` | TG4 Cox raw p | TG4 Cox BH p.adj |
|---|---:|---:|---:|---:|---:|
| `EBV.pbmc` | 2.32e-10 | 2.55e-09 | 4.54 | 0.0331 | 0.0662 |
| `EBV.nasal` | 9.00e-07 | 4.95e-06 | 7.14 | 0.0075 | 0.0251 |
| `Anelloviridae.pbmc` | 1.37e-05 | 5.02e-05 | 1.72 | 0.1897 | 0.2107 |
| `HSV1.nasal` | 1.92e-05 | 5.29e-05 | 8.83 | 0.0030 | 0.0148 |
| `CMV.nasal` | 2.20e-04 | 4.83e-04 | 5.87 | 0.0154 | 0.0386 |
| `CMV.pbmc` | 9.03e-04 | 1.66e-03 | 3.76 | 0.0525 | 0.0875 |
| `CMV.ea` | 0.194 | 0.201 | 11.48 | 0.0007 | 0.0070 |
| `EBV.ea` | 0.355 | 1.000 | 3.09 | 0.0788 | 0.1125 |
| `Enterovirus.nasal` | 0.293 | 0.323 | 1.97 | 0.1600 | 0.2001 |
| `HSV1.ea` | 0.058 | 0.561 | 0.11 | 0.7415 | 0.7415 |

In `Supplemental_Data_1_part9.csv` (acute `Anelloviridae` immunosuppression
model), baseline immunosuppression (`ever_immsupp`) is strongly associated with
`Anelloviridae` detection (`Chisq = 31.28`, `Df = 1`, `p = 2.23e-8`), and
`trajectory_group` properly enters as a 4-df categorical factor
(`Chisq = 23.84`, `Df = 4`, `p = 8.59e-5`). Acute corticosteroid exposure across
all 11 virus-compartment pairs (`Supplemental_Data_1_part7.csv`) yields 0 of 11
FDR-adjusted hits (smallest raw `p = 0.0425` for `EBV.pbmc`, BH `p.adj =
0.4675`).

### 1.2 Acute Reactivation (<= 40 Days) vs. Convalescent Long COVID (`Figure 6a` & `Figure S10a`)

| Acute virus detection | Acute n | Died n (%) | PRO Minimal n | PRO PASC n | PASC % of responders | Binary PASC p (BH adj) | 4-group chi2 p (BH adj) |
|---|---:|---:|---:|---:|---:|---:|---:|
| `EBV.pbmc` | 284 | 63 (22.2%) | 70 | 54 | 43.5% | 0.472 (1.000) | 0.551 (0.551) |
| `EBV.nasal` | 75 | 27 (36.0%) | 15 | 11 | 42.3% | 0.925 (1.000) | 0.390 (0.551) |
| `CMV.pbmc` | 41 | 13 (31.7%) | 13 | 3 | 18.8% | 0.165 (1.000) | — |
| `HSV1.nasal` | 101 | 33 (32.7%) | 23 | 20 | 46.5% | 0.457 (1.000) | 0.511 (0.551) |
| `HSV2.nasal` | 4 | 2 (50.0%) | 1 | 1 | 50.0% | 1.000 (1.000) | 0.261 (0.551) |
| `Anelloviridae.pbmc` | 190 | 41 (21.6%) | 46 | 34 | 42.5% | 0.690 (1.000) | 0.275 (0.551) |
| `Enterovirus.nasal` | 50 | 8 (16.0%) | 16 | 10 | 38.5% | 1.000 (1.000) | 0.313 (0.551) |
| `Virus Negative` (ref) | 632 | 58 (9.2%) | 210 | 136 | 39.3% | Reference | Reference |

In convalescent RNA-seq samples past Day 60 (IMPACC Visits 7–10), herpesviruses
(`EBV`, `CMV`, `HHV-6`, `HSV-1`, `HSV-2`) were detected too infrequently to meet
the Figure 6b testing filter; only `Anelloviridae.pbmc` (`87/508 = 17.1%`) and
`Enterovirus.nasal` (`65/511 = 12.7%`) entered Figure 6b.

---

## 2. Code Audit of `Figure6.qmd` (Lines 252–260) and Model Specification

### 2.1 Exact Mechanism in Deposited Code (`Figure6.qmd` & `Figure6.html`)

In `chronic_viruses_manuscript/Figure6/src/Figure6.qmd`:

1. Lines 203–204 compute `ever_reactivate` via
   `group_by(participant_id, name) %>% dplyr::summarize(max = max(value, na.rm = TRUE))`,
   leaving `ever_reactivate` **grouped by `participant_id`** (confirmed in the
   rendered `Figure6.html`: ``summarise() has grouped output by 'participant_id'``).
   Neither `ever_reactivate` nor `model_df` (lines 243–249) calls `ungroup()`.
2. Lines 252–260 fit:
   ```r
   fit <- glmer(
     conv_cluster6 ~ ever_immsupp + binary + trajectory_group + sex +
       discretized_admit_age_quantile + (1|enrollment_site),
     data = model_df %>%
       left_join(clinical_data_ext %>% distinct(participant_id, ever_immsupp)) %>%
       mutate(conv_cluster6 = factor(conv_cluster6),
              ever_immsupp = factor(ever_immsupp),
              binary = factor(binary)) %>%
       filter(!is.na(binary)) %>%
       filter(!is.na(ever_immsupp)) %>%
       filter(!is.na(conv_cluster6)) %>% as.data.frame(),
     family = "binomial"
   )
   ```
3. Passing a 4-level factor (`cognitive`, `global`, `minimal`, `physical`) to
   `glmer(..., family = "binomial")` triggers R's `stats::binomial()` silent
   binarization: level 1 is coded `0` and levels 2–4 are pooled as `1`.
4. Under `dplyr 1.1.2` (verified in `Figure6.html` `sessionInfo()`), calling
   `mutate(conv_cluster6 = factor(conv_cluster6))` on a data frame grouped by
   `participant_id` builds a 1-level factor per participant and combines levels
   in **first-appearance participant order** rather than alphabetical order. In
   `source_data_FigureS10E.csv`, the first anonymized participant belongs to
   `physical`, so `physical` became level 1 (`0`) vs `{minimal, cognitive,
   global}` (`1`) purely by participant ordering, matching the published
   `Supplemental_Data_6_part3.csv` output (`Anelloviridae.pbmc` `Chisq = 7.568`,
   `Df = 1`, `p = 0.00594`, BH across 2 viruses = `0.01188`; `Enterovirus.nasal`
   `Chisq = 0.893`, `Df = 1`, `p = 0.34461`).
5. Additionally, `Figure6.html` prints `boundary (singular) fit: see
   help('isSingular')` for both viruses (the random intercept
   `(1|enrollment_site)` collapses to zero variance), and
   `Supplemental_Data_6_part3.csv` shows `trajectory_group` entered with
   `Df = 1` (`p = 0.606`) as a linear score instead of `Df = 4` as in the acute
   model (`Supplemental_Data_1_part9.csv`).

### 2.2 Sensitivity of Binomial GLM to Which Level Lands in Level 1 (`source_data_Figure6B_CIs.csv`)

| Level 1 (`y = 0` vs other 3 clusters `y = 1`) | `Anelloviridae.pbmc` Wald Chi2 (p) | `Enterovirus.nasal` Wald Chi2 (p) | Note |
|---|---:|---:|---|
| `cognitive` | 0.17 (0.6844) | 4.00 (0.0455) | Standard ungrouped alphabetical R default |
| `global` | 0.13 (0.7189) | 0.00 (0.9450) | — |
| `minimal` | 5.33 (0.0209) | 0.40 (0.5255) | Any PASC vs Minimal |
| `physical` | 8.69 (0.0032) | 1.23 (0.2666) | First-donor order in `source_data_FigureS10E.csv` |

### 2.3 Pairwise Exact Tests and Properly Oriented Logistic Model (`N = 508` / `511`)

| Virus | Contrast | Group 1 | Group 2 | Fisher OR | Fisher p | Uncorrected chi2 p |
|---|---|---|---|---:|---:|---:|
| `Anelloviridae.pbmc` | Physical vs Minimal | 23/80 (28.8%) | 44/313 (14.1%) | 2.47 | 0.0041 | 0.0018 |
| `Anelloviridae.pbmc` | Cognitive vs Minimal | 13/69 (18.8%) | 44/313 (14.1%) | 1.42 | 0.3502 | 0.3128 |
| `Anelloviridae.pbmc` | Global vs Minimal | 7/46 (15.2%) | 44/313 (14.1%) | 1.10 | 0.8219 | 0.8334 |
| `Anelloviridae.pbmc` | Any PASC vs Minimal | 43/195 (22.1%) | 44/313 (14.1%) | 1.73 | 0.0218 | 0.0200 |
| `Anelloviridae.pbmc` | Physical vs Non-Physical | 23/80 (28.8%) | 64/428 (15.0%) | 2.29 | 0.0054 | 0.0026 |
| `Enterovirus.nasal` | Physical vs Minimal | 7/79 (8.9%) | 38/317 (12.0%) | 0.71 | 0.5533 | 0.4334 |
| `Enterovirus.nasal` | Cognitive vs Minimal | 14/69 (20.3%) | 38/317 (12.0%) | 1.87 | 0.0796 | 0.0672 |
| `Enterovirus.nasal` | Global vs Minimal | 6/46 (13.0%) | 38/317 (12.0%) | 1.10 | 0.8102 | 0.8375 |

Fitting the properly oriented donor-level logistic regression
`Anelloviridae_binary ~ PRO_group (ref = Minimal) + n_visits` on
`source_data_FigureS10E.csv` (`N = 508`) yields:

- `Physical`: `beta = +0.942` (`OR = 2.56`), `z = +3.11`, `p = 0.00188`
- `Cognitive`: `beta = +0.382` (`OR = 1.47`), `z = +1.08`, `p = 0.28157`
- `Global`: `beta = +0.109` (`OR = 1.11`), `z = +0.24`, `p = 0.80847`
- `n_visits`: `beta = +0.462` (`OR = 1.59`), `z = +3.92`, `p = 0.00009`

Note that while having more convalescent visits strongly raises the chance of at
least one positive draw (`OR = 1.59` per visit), visit counts are well balanced
across the four PRO groups (`Cognitive = 2.57`, `Physical = 2.62`,
`Global = 2.63`, `Minimal = 2.66`; Kruskal-Wallis `H = 0.296`, `p = 0.9608`),
ruling out visit-frequency ascertainment bias.

---

## 3. Longitudinal Visit-by-Visit Breakdown (`source_data_FigureS10E.csv`, 1,340 Obs)

| Timepoint / subset | Physical | Minimal | Cognitive | Global | Phys vs Min OR (Fisher p) | 4-group chi2 (p) |
|---|---|---|---|---|---:|---:|
| Visit 7 (3 mo) | 12/48 (25.0%) | 15/201 (7.5%) | 3/41 (7.3%) | 4/27 (14.8%) | 4.13 (0.0013) | 13.42 (0.0038) |
| Visit 8 (6 mo) | 4/50 (8.0%) | 20/228 (8.8%) | 2/44 (4.5%) | 2/31 (6.5%) | 0.90 (1.0000) | 1.00 (0.8001) |
| Visit 9 (9 mo) | 11/59 (18.6%) | 15/220 (6.8%) | 7/45 (15.6%) | 2/34 (5.9%) | 3.13 (0.0101) | 9.73 (0.0210) |
| Visit 10 (12 mo) | 6/53 (11.3%) | 11/183 (6.0%) | 6/47 (12.8%) | 2/29 (6.9%) | 2.00 (0.2256) | 3.27 (0.3516) |
| Visits 8–10 combined (6–12 mo, N = 472) | 14/72 (19.4%) | 34/295 (11.5%) | 11/62 (17.7%) | 4/43 (9.3%) | 1.85 (0.0811) | 4.80 (0.1867) |
| Persistent (>= 2 conv visits pos, N = 508) | 7/80 (8.8%) | 11/313 (3.5%) | — | — | 2.63 (0.0665) | chi2 p = 0.0456 |

---

## 4. Sequencing-Core and Plate Batch Checks (`Figure 1` Source Tables)

| Compartment | Virus | Plates (>=1 pos) | Plate pos% min / med / max | Max plate (max/med) | PBMC core balance (Mann-Whitney p) |
|---|---|---:|---|---|---|
| PBMC | `Anelloviridae.pbmc` | 30 | 0.0% / 10.3% / 33.3% | `2_6` (3.2x) | p = 0.869 (Emory 8.30% vs UCSF 9.28%) |
| PBMC | `CMV.pbmc` | 30 | 0.0% / 1.3% / 10.0% | `2_7` (8.0x) | p = 0.873 (Emory 1.32% vs UCSF 2.00%) |
| PBMC | `EBV.pbmc` | 30 | 0.0% / 15.9% / 30.4% | `2_1000.7_IMPACC` (1.9x) | p = 0.106 (Emory 13.61% vs UCSF 10.35%) |
| Nasal | `CMV.nasal` | 33 | 0.0% / 1.1% / 7.9% | `3B_3` (6.9x) | — |
| Nasal | `EBV.nasal` | 33 | 0.0% / 2.6% / 9.4% | `2_8` (3.6x) | — |
| Nasal | `HSV1.nasal` | 33 | 0.0% / 4.5% / 69.9% | `3B_4` (15.4x) | Flagged & sensitivity-checked by authors |
| Nasal | `HSV2.nasal` | 33 | 0.0% / 1.2% / 6.0% | `3B_4` (5.1x) | — |
| EA | `CMV.ea` | 14 | 0.0% / 0.0% / 15.8% | `2_5` | — |
| EA | `EBV.ea` | 14 | 0.0% / 0.0% / 10.5% | `2_5` | — |
| EA | `HSV1.ea` | 14 | 0.0% / 21.8% / 71.4% | `2_12` (3.3x) | — |
