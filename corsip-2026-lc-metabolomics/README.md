# CORSIP Multi-Omics Long COVID Study (2026) — Post-Selection Metabolomics vs. Deposited Whole-Blood Transcriptomics (`PMC13275656`)

> **Research use only — not clinical advice.** This audit evaluates statistical, methodological, and reproducibility properties of published datasets; it does not diagnose, treat, or provide medical guidance for any individual.

- **Publication:** Espín E, Yang C, Shannon CP, et al. (Tebbutt SJ). *Pilot longitudinal integrated transcriptomic–metabolomic study reveals immune and metabolic signatures in non-hospitalized healthcare workers with long COVID.* *Frontiers in Cellular and Infection Microbiology* (2026). PMID: `42328163` | PMCID: `PMC13275656` | DOI: [`10.3389/fcimb.2026.1808564`](https://doi.org/10.3389/fcimb.2026.1808564)
- **Public Data Audited:** Complete public GitHub repository [`estefespin/CORSIP_omics`](https://github.com/estefespin/CORSIP_omics) (`SubjectsNoRep.csv`, `Joined_BMI.csv`, `NormNoRepNoHK.csv`, `DifferentialExpression_Cohen.csv`, `Metabolomics_CORSIP.csv`, the `6` unfiltered LC-MS mode matrices [`HILIC_Pos/Neg`, `RP_Pos/Neg`, `Lipid_Pos/Neg`], and the `6` deposited within-mode hit lists).
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (live-fetches directly from GitHub, `OMP_NUM_THREADS=1`, `~80 s` cold, zero hardcoded numbers, zero participant/sample IDs or individual extreme values emitted).

---

## Plain-English Summary

This pilot multi-omics study profiled non-hospitalized healthcare workers with Long COVID (LC) versus recovered SARS-CoV-2-infected controls using (1) a `750`-gene whole-blood NanoString panel (`N = 37`: `8` LC vs `29` controls) and (2) paired pre- and post-infection (`T0`, `T1`) untargeted `6`-mode LC-MS serum metabolomics (`N = 12`: `6` LC vs `6` controls). The authors transparently described the study as exploratory, noted overfitting and inflated effect sizes among its limitations, stated explicitly in Methods 2.5.9 that *"no multiple testing correction was applied at this exploratory stage"*, and noted that external transcriptomic cohorts (`GSE224615`, `GSE275334`) did not reach FDR significance (`54%` and `46%` directional agreement; correlations `0.05` and `-0.12`).

Reanalyzing all deposited raw and curated matrices directly from GitHub clarifies both arms:

1. **Whole-Blood NanoString Transcriptomics (Reproduces from the deposited data; gene list is fragile and not replicated externally):**
   - **Global multivariate separation:** One-way PERMANOVA across all `750` genes reproduces the paper's result (`F = 2.337, R² = 0.0626, p = 0.0170`; paper reports `F = 2.337, R² = 0.063, p = 0.016`). However, **one extreme record carries much of the `750`-gene multivariate test**: leaving out that single record shifts PERMANOVA to **`p = 0.0949`** (versus at most `p = 0.0412` when leaving out any other LC record), and capping BMI does not remove this sensitivity. Excluding the `222` genes sitting at the per-sample background floor in `>= 50%` of samples restores multivariate significance both overall (`p = 0.0013, F = 2.666`) and without that record (`p = 0.0107, F = 2.124`).
   - **Differentially expressed genes (DEGs):** The paper's own unadjusted `limma` result — **`63` genes at `FDR < 0.10`** (`35` at `FDR < 0.05`) — reproduces exactly from the deposited data (`DifferentialExpression_Cohen.csv`). In our own covariate-adjusted model (`Age + Sex + BMI_winsor<=50`, HC3 normal reference), **`34 / 750`** genes pass `BH q < 0.05` (`44` at `q < 0.10`), including `ATF2`, `RPS6`, `S100A8`, `ANXA1`, and `ITGA2B`. However, **this gene list is sensitive to specification and single records**: `4` genes pass with a `t` reference (`df = 32`), `49` with ordinary least squares, `8` (`6` OLS, `1` `limma < 0.05` / `8 < 0.10`) without the one extreme record, and **`4–60`** (`median 14.5`; `4/34` stable across all `37` leave-one-out fits) when dropping one LC record at a time. Freedman–Lane permutations (`B = 1,000`) put the empirical FDR at our cutoff near **`9.4%`** (mean `3.19` false positives), although `>= 34` hits occur in only **`1.3%`** of permutations — supporting an association in the deposited data while showing the exact gene list is unstable.
   - **One implausible BMI entry:** One record in `Joined_BMI.csv` holds an implausible body-mass index. Because Table 1 uses medians and a rank test, excluding that record shifts the LC median from `31.1` to `29.0` (controls `29.4`; Mann–Whitney `p = 0.495 → 0.873`), and the paper's `limma` gene analysis does not use BMI.
   - **Viral probes (`5` probes):** All `5` viral probes (`SARS-CoV-2 N/M/S`, `EBV LMP2`, `CMV UL83`) sit at the per-sample background floor (`95%–100%` of samples at floor); any group test merely compares per-sample normalization scaling factors, and the paper does not report viral-probe results (`0/5` appear in `DifferentialExpression_Cohen.csv`).
2. **6-Mode LC-MS Metabolomics (Post-selection "double-dipping" on `T1`; partly circular change-over-time):**
   - Although Methods 2.5.9 notes no multiple-testing correction was applied during screening, the paper does not state that its downstream `PERMANOVA` (`p = 0.001`), `limma` (`22/24` at `FDR < 0.05`), and `M = 24` longitudinal tests reuse the exact same `6 vs 6` samples already screened for `T1 p < 0.05`.
   - **Unfiltered feature space:** Across all `6` deposited raw mode matrices (`37,642` total features; `36,278` non-constant at `T1`; `31,966` detected in `>= 3/12` samples at `T1`; `32,783` detected in `>= 4/24` samples across `T0/T1`), `856` features pass unadjusted `T1` Student `p < 0.05` (`749` Welch). Across all **`462`** exact label splits of `6 vs 6`, the permutation median is **`1,332`** (mean `1,433 = 3.8%`, middle `95%` range **`613–2,682`**); thus **`856` sits at the `12th` percentile**, within the ordinary range for permuted labels. The authors' own six deposited within-mode hit lists contain a within-mode FDR column with minima ranging from **`0.088` to `0.9999`** (none `< 0.05`). Applying global BH-FDR across all features yields **`0 / 37,642`** significant hits (`T1` Student `min q = 1.0000` total / `0.9569` detected `>= 3/12`; `T1` Welch `0.9999`; paired `T1 − T0` DiD `0.9467` detected `>= 4/24`).
   - **Multivariate PERMANOVA:** On the unfiltered `31,966` features detected in `>= 3/12` samples at `T1`, exact `462`-split PERMANOVA is null (**`F = 0.790, R² = 0.0732, exact p = 0.9437`**). Using the native `log2` scale of `Metabolomics_CORSIP.csv` (without double-logging), standardized `T1` PERMANOVA on the `24` selected metabolites jumps to **`F = 7.34, R² = 0.423, exact p = 0.0022`** — largely guaranteed mathematically because with `6 vs 6`, features that each pass `p < 0.05` force standardized `R² >= 0.332` (`F >= 4.96`). Furthermore, the paper's published **`R² = 0.181`** comes from running PERMANOVA on **both visits combined** (`24` rows, `2` per person treated as independent; exact reproduction `R² = 0.1811`), not the post-infection visit alone as described.
   - **Full-pipeline shuffled-label calibration & partly circular change-over-time:** Repeating the full screening-and-retesting pipeline with shuffled labels (`4` non-lipid modes) produces both-visit PERMANOVA `p <= 0.001` in **`41%`**, `limma >= 22/24` at `FDR < 0.05` in **`22%`**, any change-over-time hit at `FDR < 0.05` in **`29%`**, and a calibrated combined score at least this strong **`~1 time in 8` (`p = 0.120`; `0.073` restricted to features detected in `>= 10/12` samples)**. Change over time (`T1 − T0`) is **partly, not fully, circular**: under permuted labels, `19.8%` of `T1`-screened features show change `p < 0.05` versus `3.9%` overall (`5.0×` enrichment). On the native `log2` scale, **`oxoglutarate`** shows `DiD Hedges' g = +2.45 [+0.96, +3.95]` (`Student p = 0.00097, Welch p = 0.0021`, `q_24 = 0.0234`, `global q = 1.0000 / 0.9467`; exact permutation `p = 0.0022` alone, `0.013` across the `24`, and `~0.14` after accounting for the full screening pipeline).
   - *File-deposition note:* The deposited `Metabolites_ttest_T1.csv` in the GitHub repository is byte-identical to `Metabolites_ttest_T0.csv` (a file-saving typo that does not appear to affect the paper's reported text).

---

## What Is Verified vs. What Remains Open

| Assay / Claim | Verified Directly from GitHub Raw Data | What Remains Open |
|---|---|---|
| **Whole-blood NanoString (`N = 37`, `750` genes)** | **Reproduces from the deposited data; not replicated externally:** `750`-gene PERMANOVA `F = 2.337, R² = 0.0626, p = 0.0170` (`p = 0.0949` without one extreme record; `p = 0.0107` excluding `222` floor genes). Paper's unadjusted `limma` **`63` genes at `FDR < 0.10`** (`35` at `< 0.05`) reproduces exactly; our adjusted `M1b` model gives `34` at `< 0.05` (`4–60` LOO; `1.3%` perm rate; `9.4%` empirical FDR). | External cohorts (`GSE224615`, `GSE275334`) showed no replication (`54%`/`46%` sign agreement, `r = 0.05`/`-0.12`). Modest cell-proportion shifts (`Platelet` score [`3/7` markers on panel] `g = -0.89 [-1.69, -0.08], p = 0.0855`; `Monocyte` [`6/7` markers] `g = -0.70 [-1.50, +0.09], p = 0.1161`) cannot be separated without CBC/flow-cytometry counts. |
| **Viral RNA probes (`5` probes)** | **At background floor (`95%–100%` of samples):** No group test is meaningful (tests only compare per-sample scaling factors), and the paper does not report them (`0/5` in deposited DE table). | Cannot assess blood viral RNA or tissue reservoirs from floor-level probes. |
| **Implausible BMI record (`Joined_BMI.csv`)** | **Verified:** One record holds an implausible body-mass index. Excluding it shifts Table 1's LC median from `31.1` to `29.0` (controls `29.4`; `MWU p = 0.495 → 0.873`); the paper's `limma` gene analysis does not use BMI. | Source verification of that single record by the study team. |
| **6-Mode LC-MS Metabolomics (`N = 12` paired, `37,642` total)** | **Post-selection inference:** `856` `T1 p < 0.05` hits is ordinary under exact `462`-split permutations (`median 1,332`, `95% 613–2,682`, `12th` pct); deposited within-mode FDR minima `0.088–0.9999`; global BH `0/37,642`; unfiltered `T1` PERMANOVA `p = 0.9437`; paper's `R² = 0.181` uses both visits combined (`0.1811`); full-pipeline shuffled labels match this strength `~1 in 8` (`p = 0.120`). | At `n = 6 vs 6` across `>30,000` features, power is low; targeted pre-specified replication is required to test whether `oxoglutarate` (`DiD g = +2.45, p = 0.00097`, `~0.14` full-pipeline) reflects a genuine signal. |

---

## Specific Questions for Authors / Reviewers

1. **Cross-mode FDR and unfiltered PERMANOVA:** Given that the six deposited within-mode hit lists show minimum within-mode FDR values of `0.088–0.9999` (none `< 0.05`), were cross-mode global FDR corrections or an unfiltered `T1` PERMANOVA (`p = 0.9437`) evaluated prior to the `T1 p < 0.05` (`856 → 24`) selection step?
2. **Post-selection `limma`, `PERMANOVA`, and `LMM`:** Because the `24` metabolites in `Metabolomics_CORSIP.csv` were screened on `T1` case–control separation (`p < 0.05`) in the same `12` participants — and the published `R² = 0.181` pools both visits together — should downstream `PERMANOVA`, `limma`, and `M = 24` longitudinal FDR values be framed explicitly as exploratory post-selection summaries?
3. **Data-deposit checks:** Could the authors check one implausible body-mass index entry in `Joined_BMI.csv` and note that deposited `Metabolites_ttest_T1.csv` is byte-identical to `Metabolites_ttest_T0.csv`?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`, `statsmodels`):

```bash
OMP_NUM_THREADS=1 python reproduce.py
```

### Summary Table (Reproduced Live by [`reproduce.py`](reproduce.py))

| Analysis | Unfiltered / Sensitivity Metric | Published / Post-Selection Comparison | Verdict |
|---|---|---|---|
| **NanoString PERMANOVA (`750` genes, `N = 37`)** | `F = 2.337, R² = 0.0626, p = 0.0170` (`p = 0.0949` excl. extreme record; `0.0107` excl. `222` floor genes) | Paper reports `F = 2.337, R² = 0.063, p = 0.016` | **Reproduces from deposit; single-record sensitive** |
| **NanoString DEGs (`N = 37`, `750` genes)** | Paper `limma` unadj: **`63` at `FDR < 0.10`** (`35` `< 0.05`). Our `M1b` HC3-z: **`34`** `< 0.05` (`4` `t`-ref, `49` OLS, `8` excl. extreme, `4–60` LOO; perm `1.3%`, emp FDR `9.4%`) | External cohorts null (`54%`/`46%` sign, `r = 0.05`/`-0.12`) | **Reproduces from deposit; fragile, un-replicated** |
| **Viral RNA probes (`5` probes)** | `95%–100%` of samples at per-sample background floor; `0/5` in deposited DE table | Not reported by paper | **Floor-only (untestable)** |
| **LC-MS Unfiltered `T1` (`37,642` total / `31,966` det `>=3/12`)** | `856` Stud / `749` Welch `p < 0.05`; exact `462`-split perm median `1,332` (`95% 613–2,682`, `12th` pct); **`0` global `BH q < 0.05`** (`min q = 1.0000 / 0.9569`) | Deposited within-mode FDR minima `0.088–0.9999`; `22/24` post-selection `limma` | **Post-selection inference** |
| **LC-MS PERMANOVA (`T1` & Both Visits)** | Unfiltered (`31,966` det `>=3/12`): **`F = 0.790, R² = 0.0732, exact p = 0.9437`** | Curated `M = 24` native `log2`: `T1` **`F = 7.34, R² = 0.423, exact p = 0.0022`** (6v6 `p<0.05` forces `R² >= 0.332`); both visits **`R² = 0.1811`** | **Post-selection + both-visit pooling** |
| **Full-pipeline Shuffled-Label Calibration** | `41%` both-visit `p <= 0.001`, `22%` `limma >= 22/24`, `29%` change `FDR < 0.05`, `14%` `min p <= 0.00097` | Combined calibrated score **`p = 0.120` (~1 in 8)** (`0.073` det `>=10/12`) | **Partly/fully circular pipeline** |

### Curated Metabolite Longitudinal Trajectories (`N = 12` Paired, Native `log2` Scale, Top 6 by `DiD p`)

| Metabolite | `T0` Hedges' `g [95% CI]` (`p`) | `T1` Hedges' `g [95% CI]` (`p`) | `DiD (T1 − T0)` Hedges' `g [95% CI]` (`p_stud / p_welch`) | `q` (`M = 24`) | Global `q` (`total / det >=4`) |
|---|---|---|---|---|---|
| `OXOGLUTARATE` | `-0.35 [-1.49, +0.79]` (`0.531`) | `+1.28 [+0.04, +2.53]` (`0.044`) | **`+2.45 [+0.96, +3.95]` (`0.00097 / 0.0021`)** | **`0.0234`** | `1.0000 / 0.9467` |
| `OXOADIPATE` | `-0.02 [-1.15, +1.11]` (`0.968`) | `+1.61 [+0.31, +2.92]` (`0.029`) | `+1.54 [+0.25, +2.83]` (`0.01624 / 0.0184`) | `0.1949` | `1.0000 / 0.9467` |
| `THREONINE` | `-0.38 [-1.52, +0.76]` (`0.500`) | `+1.54 [+0.25, +2.83]` (`0.017`) | `+1.32 [+0.07, +2.57]` (`0.03302 / 0.0466`) | `0.2641` | `1.0000 / 0.9467` |
| `1,2-Dilinoleoylglycerol` | `+0.00 [-1.13, +1.13]` (`0.997`) | `+2.49 [+0.98, +4.00]` (`0.001`) | `+1.16 [-0.06, +2.38]` (`0.05482 / 0.0550`) | `0.2809` | `1.0000 / 0.9467` |
| `ASPARAGINE` | `-0.36 [-1.50, +0.78]` (`0.519`) | `+1.34 [+0.09, +2.59]` (`0.044`) | `+1.14 [-0.08, +2.36]` (`0.05852 / 0.0587`) | `0.2809` | `1.0000 / 0.9467` |
| `LAUROYLCARNITINE` | `-0.45 [-1.59, +0.70]` (`0.425`) | `-1.52 [-2.80, -0.23]` (`0.018`) | `-1.06 [-2.27, +0.15]` (`0.07500 / 0.1007`) | `0.3000` | `1.0000 / 0.9467` |
