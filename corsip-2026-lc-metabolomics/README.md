# CORSIP Multi-Omics Long COVID Study (2026) — Post-Selection Metabolomics vs. Reproducible Whole-Blood Immune Shift (`PMC13275656`)

- **Publication:** Espín E, Yang J, Shannon CP, et al. (Tebbutt SJ). *Pilot longitudinal integrated transcriptomic–metabolomic study reveals immune and metabolic signatures in non-hospitalized healthcare workers with long COVID.* *Frontiers in Cellular and Infection Microbiology* (2026). PMID: `42328163` | PMCID: `PMC13275656` | DOI: [`10.3389/fcimb.2026.1808564`](https://doi.org/10.3389/fcimb.2026.1808564)
- **Public Data Audited:** Complete public GitHub repository [`estefespin/CORSIP_omics`](https://github.com/estefespin/CORSIP_omics) (`SubjectsNoRep.csv`, `Joined_BMI.csv`, `NormNoRepNoHK.csv`, `Metabolomics_CORSIP.csv`, and all 6 unfiltered LC-MS mode matrices: `HILIC_Pos/Neg`, `RP_Pos/Neg`, `Lipid_Pos/Neg`).
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (live-fetches directly from GitHub with zero hardcoded numbers and zero participant/sample IDs in output).

---

## Plain-English Summary

This pilot multi-omics study profiled non-hospitalized healthcare workers with Long COVID (LC) versus recovered SARS-CoV-2-infected controls using two assays: (1) a 750-gene whole-blood NanoString immune/viral panel (`N = 37`: `8` LC vs `29` controls) and (2) paired pre- and post-infection (`T0`, `T1`) untargeted 6-mode LC-MS serum metabolomics (`N = 12`: `6` LC vs `6` controls). The authors transparently described the study as exploratory and noted that external validation cohorts did not reach FDR significance.

Reanalyzing all deposited raw and curated matrices directly from GitHub cleanly separates what **does reproduce** from a **post-selection inference ("double-dipping") artifact** in the metabolomics arm:

1. **What DOES reproduce (Whole-Blood Transcriptomics & Viral-RNA Null):**
   - **Global blood immune shift:** Applying 1-way PERMANOVA across all `750` NanoString genes reproduces the paper's multivariate separation (`F = 2.337, R² = 0.0626, p = 0.0150`; paper reports `F = 2.337, R² = 0.063, p = 0.016`).
   - **Covariate-adjusted differentially expressed genes (DEGs):** One LC participant record in `Joined_BMI.csv` contains an extreme `BMI = 98.7` data entry (LC median `31.1` vs control median `29.4`). Winsorizing `BMI <= 50` and adjusting for `Age + Sex + BMI_winsor` (HC3 robust OLS) retains **`34 / 750` DEGs at BH-FDR `< 0.05`** (`44 / 750` at `q < 0.10`, `min q = 0.0010`), including `ATF2` (`beta = +1.83 [+1.07, +2.60] SD, q = 0.0010`), `RPS6` (`+1.51 [+0.72, +2.29], q = 0.0128`), `S100A8` (`+1.46 [+0.65, +2.27], q = 0.0161`), `ANXA1` (`+1.34 [+0.57, +2.11], q = 0.0233`), and `ITGA2B` (`-1.52 [-2.48, -0.56], q = 0.0427`).
   - **Null blood viral RNA persistence:** All `5 / 5` viral RNA probes on the Plus panel (`SARS-CoV-2 N/M/S`, `EBV LMP2`, `CMV UL83`) sit at the background count floor (`median 25.7–26.0`) with zero elevation in LC (`Welch p = 0.2985–0.3411, BH q >= 0.5077`).
2. **What FAILS global multiple-testing correction (6-Mode LC-MS Metabolomics Post-Selection Double-Dipping):**
   - As documented in the paper's Results, the metabolomics pipeline first screened the `6` untargeted LC-MS modes at the post-infection (`T1`) timepoint using an unadjusted two-tailed t-test (`p < 0.05`), retaining **`856`** features, of which **`24`** uniquely annotated metabolites were carried forward into `Metabolomics_CORSIP.csv` for PCA/PERMANOVA (`p = 0.001`), `limma` (`22` hits at `FDR < 0.05`), and longitudinal linear mixed models (`oxoglutarate LMM p = 0.00097, FDR = 0.023`).
   - Auditing all **6 full unfiltered LC-MS matrices** deposited in the same GitHub repository shows **`M = 37,642`** total deposited features (`31,966` non-constant at `T1`; `32,783` non-constant in paired `T1 − T0` DiD). The `856` features passing unadjusted `T1` Student `p < 0.05` represent **`2.27%`** of all `37,642` features (**`2.68%`** of the `31,966` non-constant features) — roughly **half** the `5.0%` (`1,598` non-constant / `1,882` total) expected under a pure global null.
   - Applying honest global BH-FDR across all `37,642` features (or strictly across the `31,966` / `32,783` non-constant tested features) yields **`0 / 37,642` significant features** across `T1` Student (`min q = 1.0000` total / `0.9569` non-constant), `T1` Welch (`1.0000` / `0.9999`), and longitudinal paired DiD (`1.0000` / `0.9467`).
   - Running 1-way PERMANOVA on the **unfiltered** `31,966` non-constant features gives **`F = 0.776, R² = 0.0720, p = 0.9310`** (null across all 6 modes individually, `p = 0.539–0.965`), whereas restricting PERMANOVA to the `24` features already selected for `T1 p < 0.05` inflates the apparent statistic to **`F = 7.237, R² = 0.4199, p = 0.0040`**. Likewise, `oxoglutarate`'s longitudinal shift (`DiD Hedges' g = +2.39 [+0.91, +3.87], Student p = 0.0012, Welch p = 0.0026`) reaches `BH q = 0.0281` only when multiplicity is restricted to `M = 24`, versus **`global BH q = 1.0000`** (`0.9467` non-constant) across the screened feature space.

---

## What Is Verified vs. What Remains Open

| Assay / Claim | Verified Directly from GitHub Raw Data | What Remains Open |
|---|---|---|
| **Whole-blood NanoString (`N = 37`, `750` genes)** | **Reproduces:** Global PERMANOVA (`F = 2.337, R² = 0.0626, p = 0.0150`) and `34/750` DEGs (`BH q < 0.05`) after `Age + Sex + BMI_winsor<=50` (including `ATF2`, `RPS6`, `S100A8`, `ANXA1`, `ITGA2B`). | With `n = 8` LC cases and whole-blood RNA, modest cell-proportion shifts (`Platelet` score `g = -0.89 [-1.69, -0.08], p = 0.0855`; `Monocyte` `g = -0.70 [-1.50, +0.09], p = 0.1161`) cannot be fully separated without independent CBC/flow-cytometry counts; as the authors note, external replication (`GSE224615`, `GSE275334`) was null at FDR. |
| **Blood viral RNA probes (`5` probes)** | **Reproduces null:** `SARS-CoV-2 N/M/S`, `EBV LMP2`, and `CMV UL83` all sit at background floor (`median 25.7–26.0`, `p >= 0.2985`, `q >= 0.5077`). | Rules out high-copy whole-blood viral RNA in this sample; does not assess tissue reservoirs. |
| **`BMI = 98.7` data entry (`Joined_BMI.csv`)** | **Verified outlier:** One LC entry records `BMI = 98.7` (`LC mean 41.51 ± 25.08` vs `median 31.1`), inflating parametric BMI imbalance (`g = +0.86 [+0.06, +1.67]` vs Mann-Whitney `p = 0.4945`). | Whether `98.7` is a unit/transcription typo (e.g., body mass in kg entered in the BMI column) requires confirmation from clinical source records. |
| **6-Mode LC-MS Metabolomics (`N = 12` paired, `37,642` total / `31,966` non-constant)** | **Post-selection double-dipping artifact:** Unfiltered `T1 p < 0.05` is `856 / 37,642` (`2.27%` total; `2.68%` of `31,966` non-constant, both `< 5%` null); global BH-FDR is `0` (`min q = 1.0000` total / `0.9467–0.9999` non-constant) for `T1` and `DiD`; unfiltered PERMANOVA `p = 0.9310` vs post-selection `M = 24` `p = 0.0040`. | Because `N = 6 vs 6` has low statistical power across `>30,000` features, moderate true metabolomic effects (e.g., `oxoglutarate`, `oxoadipate`, `lauroylcarnitine`) cannot be excluded — only that this dataset cannot separate them from selection noise without pre-specified targeted replication. |

---

## Specific Questions for Authors / Reviewers

1. **Global multiplicity for metabolomics:** Were global FDR corrections or unfiltered PERMANOVA tests run across all `37,642` deposited (`31,966` non-constant) untargeted LC-MS features prior to the `T1 p < 0.05` (`856` features → `24` annotated metabolites) filter?
2. **Post-selection `limma`, `PERMANOVA`, and `LMM`:** Because the `24` metabolites in `Metabolomics_CORSIP.csv` were already selected on `T1` case–control separation (`p < 0.05`), should downstream `T1` PERMANOVA (`p = 0.001`), `limma` (`22/24` at `FDR < 0.05`), and `M = 24` LMM FDR (`oxoglutarate FDR = 0.023`) be reframed as descriptive post-selection summaries rather than confirmatory hypothesis tests?
3. **Verification of the `BMI = 98.7` record:** Could the authors check whether the `BMI = 98.7` entry in `Joined_BMI.csv` represents a transcription error and confirm that winsorized/corrected BMI does not materially alter Table 1?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`, `statsmodels`):

```bash
python3 reproduce.py
```

### Summary Table (Reproduced Live by [`reproduce.py`](reproduce.py))

| Analysis | Unfiltered / Adjusted Metric | Post-Selection / Unadjusted Comparison | Verdict |
|---|---|---|---|
| **NanoString PERMANOVA (`750` genes, `N = 37`)** | `F = 2.337, R² = 0.0626, p = 0.0150` | Paper reports `F = 2.337, R² = 0.063, p = 0.016` | **Reproduces** |
| **NanoString DEGs (`M1b: +Age+Sex+BMI_winsor<=50`, HC3)** | `34 / 750` at `BH q < 0.05` (`44` at `q < 0.10`, `min q = 0.0010`) | `M0 Student`: `37` at `q < 0.05`; `M1a (+Age+Sex)`: `33` at `q < 0.05` | **Reproduces** |
| **Viral RNA probes (`5/5`: SARS-CoV-2, EBV, CMV)** | Median count `25.7–26.0`, `g = -0.53 to -0.37`, `Welch p >= 0.2985, q >= 0.5077` | Null blood viral RNA | **Reproduces null** |
| **LC-MS Unfiltered `T1` Student (`M = 37,642` / `31,966` non-const)** | `856` (`2.27%` total / `2.68%` non-const `< 5%` null); **`0` global `BH q < 0.05` (`min q = 1.0000` / `0.9569`)** | Paper screened `856` at raw `p < 0.05` → `24` curated → `22` `limma FDR < 0.05` | **Double-dipping** |
| **LC-MS Unfiltered `T1` Welch & Paired `DiD`** | Welch `749` (`1.99%` / `2.34%`), DiD `730` (`1.94%` / `2.23%` of `32,783`); **`0` global `BH q < 0.05` (`min q = 1.0000` / `0.9467`)** | Restricted `M = 24` DiD gives `oxoglutarate q_24 = 0.0281` | **Double-dipping** |
| **LC-MS Global PERMANOVA (`T1`)** | Unfiltered (`31,966` non-constant features): **`F = 0.776, R² = 0.0720, p = 0.9310`** | Post-selection `M = 24`: **`F = 7.237, R² = 0.4199, p = 0.0040`** | **Selection artifact** |

### Curated Metabolite Longitudinal Trajectories (`N = 12` Paired, Top 6 by `DiD p`)

| Metabolite | `T0` Hedges' `g [95% CI]` (`p`) | `T1` Hedges' `g [95% CI]` (`p`) | `DiD (T1 − T0)` Hedges' `g [95% CI]` (`p_stud / p_welch`) | `q` (`M = 24`) | Global `q` (`total / non-const`) |
|---|---|---|---|---|---|
| `OXOGLUTARATE` | `-0.34 [-1.48, +0.80]` (`0.534`) | `+1.26 [+0.02, +2.50]` (`0.048`) | `+2.39 [+0.91, +3.87]` (`0.0012 / 0.0026`) | `0.0281` | `1.0000 / 0.9467` |
| `OXOADIPATE` | `-0.02 [-1.15, +1.11]` (`0.972`) | `+1.63 [+0.32, +2.93]` (`0.028`) | `+1.51 [+0.22, +2.79]` (`0.0180 / 0.0200`) | `0.2158` | `1.0000 / 0.9467` |
| `THREONINE` | `-0.39 [-1.53, +0.76]` (`0.491`) | `+1.54 [+0.25, +2.83]` (`0.017`) | `+1.33 [+0.08, +2.57]` (`0.0322 / 0.0456`) | `0.2574` | `1.0000 / 0.9467` |
| `1,2-Dilinoleoylglycerol` | `+0.00 [-1.13, +1.14]` (`0.994`) | `+2.69 [+1.13, +4.26]` (`0.001`) | `+1.21 [-0.02, +2.44]` (`0.0468 / 0.0469`) | `0.2750` | `1.0000 / 0.9467` |
| `ASPARAGINE` | `-0.36 [-1.50, +0.78]` (`0.518`) | `+1.34 [+0.09, +2.59]` (`0.043`) | `+1.14 [-0.08, +2.37]` (`0.0573 / 0.0575`) | `0.2750` | `1.0000 / 0.9467` |
| `LAUROYLCARNITINE` | `-0.43 [-1.57, +0.71]` (`0.442`) | `-1.53 [-2.82, -0.24]` (`0.017`) | `-1.08 [-2.29, +0.13]` (`0.0695 / 0.0954`) | `0.2782` | `1.0000 / 0.9467` |
