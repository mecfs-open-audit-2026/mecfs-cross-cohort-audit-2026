# `GSE297499` (`PMC12811860`, Yale, Jan 2026) — Paired Human CSF + PBMC Bulk RNA-Seq Audit

> **Research use only — not clinical advice.** This methodological audit evaluates deposited expression matrices and public metadata for scientific verification only.

- **Publication & GEO Deposit:** Yale COVID Mind Study, *Journal of Infectious Diseases* (2026), DOI [`10.1093/infdis/jiaf468`](https://doi.org/10.1093/infdis/jiaf468), [`PMC12811860`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12811860/), NCBI GEO [`GSE297499`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297499) (released January 21, 2026; `N = 46` female bulk RNA-seq libraries: `20` CSF [`13` NP-Long COVID Cases vs `7` Asymptomatic Post-COVID Controls] + `26` PBMC [`17` Cases vs `9` Controls], with `14` donors paired by GEO title — two CSF columns require approximate name matching).
- **What the paper reported:** `1,927` differentially expressed genes across both compartments (`1,884` in another sentence — an internal count mismatch) from `DESeq2` on raw counts, which cannot be recomputed from the deposited TPM tables; `85` extreme CSF DEGs (`|log2FC| > 20`, led by `FBXO2 +22.99` and `CRYM -26.02`); and Hallmark pathway shifts (`OXPHOS`, `ROS`, `P53`, plus `mTORC1` enriched in controls in **both** compartments).
- **Public Upstream Data (Auto-Downloaded Live):** `GSE297499_series_matrix.txt.gz`, `GSE297499_final_processed_tpm_values_csf.txt.gz`, and `GSE297499_final_processed_tpm_values_pbmc.txt.gz` from NCBI GEO; `MSigDB_Hallmark_2020` gene sets from Enrichr; and `Top100DEG.xlsx` from EuropePMC `PMC12811860/supplementaryFiles` (`--supp-zip PATH` supported for local reuse). Zero raw donor numbers, GSM accessions, or single-library outlier maxima are embedded or printed.

---

## Plain-English Summary

1. **Lead finding — most headline extreme CSF DEGs (`|log2FC| > 20`) are zero-driven:** Of the **`85`** CSF genes the paper reports with `|log2FC| > 20` in `Top100DEG.xlsx`, **`71 / 85` are entirely zero in one group** in the deposited TPM table. Across those `85` genes, the median gene is detected in only **`4.0 / 20` libraries** (range `2–6`), only `11 / 85` pass a standard expression filter, and only **`3 / 85` differ on a presence/absence Fisher test at `p < 0.05`** (`5 / 85` on Mann-Whitney `p < 0.05`). In particular, `FBXO2` (`6/13` vs `0/7`) and `CRYM` (`0/13` vs `2/7`) both have median `0.00` TPM in both groups.
2. **Unadjusted CSF signal vs quality-adjusted threshold effects:** Across `12,989` expressed CSF genes (`log2[TPM + 0.5]`), **`145` genes pass BH-FDR `< 0.05` before adjustment** (`207` on Welch; `197` at `p < 0.001`), whereas `2,000` shuffled-label permutations average **`0.4` genes** (`95th` percentile `2`, `P >= 145 = 0.0005`). After quality adjustment (`log2_HB + MT% + nDet`), **none passes at `5%` (`min q = 0.0617`) but `236` pass at `10%`**, `151` have `p < 0.001` (vs Freedman-Lane shuffled median `9`, `P = 0.0020`), and **`93.4%` of the unadjusted effect size is kept** (`145/145` same sign). Hemoglobin alone (`+log2_hb`) also moves `145` to `0` at `5%` (`55` at `10%`, `96.0%` effect kept). With `20` libraries, crossing `q = 0.05` alone cannot support a stronger claim against the paper.
3. **Ribosomal-protein transcript share — why effect-size shrinkage matters more than the zero:** `ribo_pct` (`RP[SL][0-9]`) is higher in Case CSF (`median 20.1%` vs `12.2%`, `Hedges' g = +1.85`, `MWU p = 0.0012`, `Pearson r = +0.70` with case status; long leukocyte `PTPRC` `847` vs `2,053` TPM, `g = -2.29`, `p = 0.0012`). Adding a **pure random-noise covariate** correlated `r = +0.70` with case status (`500` draws) ALSO gives `0` genes at `q < 0.05` in **`72%`** of tries — so the zero count itself is **not** evidence against the paper. The informative signal is **effect-size shrinkage**: random noise retains a median **`101%`** of unadjusted effects (`5th–95th`: `82–120%`, `0.0% <= 61.6%`), whereas `+ribo_pct` shrinks the `145` hits to **`61.6%`** (`QC + ribo_pct`: **`47.2%`**, `143/145` same sign, `8` at `p < 0.001` vs shuffled median `8`, `P = 0.5010`). Part of that shrinkage is circular (`32 / 145` hits are themselves `RP[SL]` genes); excluding all `RP[SL]` genes still leaves `61` unadjusted hits with **`67.1%`** median retention under `+ribo_pct`. **This axis may reflect RNA quality, cell composition, or cell state:** within diagnosis groups `ribo_pct` tracks a dendritic-cell marker score (`r = -0.84`; myeloid `r = -0.47`, T-cell `r = -0.06`), while T-cell and myeloid scores do not explain the case–control `ribo_pct` gap (`+7.3 pp` before vs `+7.5 pp` after). The paper states QC thresholds (`RIN >= 7`, `500 pg` input); per-library values are not deposited.
4. **Full MSigDB Hallmark 2020 pathways (CSF):** Using the full MSigDB Hallmark 2020 gene sets rather than hand-picked short lists, three of four sets remain nominally significant under `QCadj (HB + MT% + nDet)` (uncorrected OLS): **Reactive Oxygen Species** (`47` genes, `b = +0.21, p = 0.033`), **p53 Pathway** (`150` genes, `b = +0.13, p = 0.044`), and **mTORC1 Signaling** (`179` genes, `b = -0.14, p = 0.038`, lower in cases as published — note the paper reports mTORC1 as enriched in controls in *both* CSF and PBMC, not divergent), while **Oxidative Phosphorylation** (`182` genes) gives `p = 0.678`. All four correlate strongly with `MT%` (`rho = -0.47` to `-0.89`) and fade to `p = 0.139–0.697` when `ribo_pct` is added.
5. **PBMC (`15,356` genes), paired `Δ(CSF − PBMC)` (`16,596` genes), and minor covariates:** `5 / 13` Case CSF libraries vs `0 / 7` Controls exceed `1,000` TPM `HBB` (`4/13` vs `0/7 > 10,000`; `Fisher p = 0.114, MWU p = 0.067`), and `4 / 13` Cases vs `0 / 7` Controls carry an unexplained `'R'` suffix, which may mark RNAlater storage (`Fisher p = 0.249`; excluding those `4` libraries leaves `91.2%` of unadjusted effect sizes intact). In PBMC (`17 vs 9`), `628` unadjusted Welch hits (`496` OLS, tracking `PC1` library complexity `rho = +0.975`) drop to `0 / 15,356` under `QCadj` (`min q = 0.2652`, `44.2%` retention). Across `14` donors paired by title (two after approximate name matching), `Δ(CSF − PBMC)` yields `0 / 16,596` unadjusted (`min q = 0.1429`) and under `QC + CCadj` (`min q = 0.4295`); swapping the two approximately matched CSF columns changes the unadjusted paired result from `0` to `2` genes (`min q = 0.0123`).

---

## What This Audit Does Not Show & Paper's Own Limitations

- **Low statistical power in `N = 20` CSF libraries:** Achieving `80%` power at `p < 0.001` requires **`2.29 SD`** (`3.60 log2`, roughly **`12-fold`** for a typical gene at median residual `SD = 1.58 log2`) unadjusted, and **`3.21 SD`** (`5.06 log2`, roughly **`33-fold`**) with `ribo_pct` included. For the `14`-donor paired contrast (`8 vs 6`) at `p < 1e-4`, `80%` power requires **`3.70 SD`** (`5.6 log2`). Null `q < 0.05` counts therefore cannot rule out moderate transcriptional differences.
- **Cannot recompute raw-count `DESeq2`:** Raw counts, FASTQ metrics, and per-library RIN/input values are not deposited in GEO, so the paper's `1,927` (`1,884`) `DESeq2` counts cannot be reproduced directly here.
- **Authors' own stated limitations:** The authors themselves note the small CSF sample size, possible cell-composition effects, cryopreservation artifacts, and batch-related effects, and explicitly frame the study as hypothesis-generating.

---

## Specific Questions for Authors / Reviewers

1. **Zero-driven extreme DEGs (`71 / 85` with `|log2FC| > 20` entirely zero in one group):** Were log-fold-change shrinkage (`apeglm`/`ashr`) and minimum detection filters applied before highlighting `FBXO2` (`6/13` vs `0/7`, median `0`) and `CRYM` (`0/13` vs `2/7`, median `0`)? Also, which total DEG count (`1,927` vs `1,884`) corresponds to the final `DESeq2` table, and could raw gene counts be deposited?
2. **Ribosomal / dendritic-cell axis (`ribo_pct` `20.1%` vs `12.2%`, `r = +0.70` with case, within-group `r = -0.84` with DC score):** Although the paper states thresholds (`RIN >= 7`, `500 pg`), could per-library RNA input, RIN/DV200, or batch metadata be shared to separate RNA quality from CSF cell composition or state?
3. **Group-level clinical CSF RBC summaries & storage protocol:** Could group-level summary statistics of clinical CSF RBC counts be shared between cases and controls, and does the unexplained `'R'` suffix in `4/13` Case vs `0/7` Control libraries denote one of the two storage media described in the Methods?

---

## Exact Numbers & Reproduction

| Check (`GSE297499`, `N = 46`: `20` CSF + `26` PBMC) | Live-Computed Result |
|---|---|
| **Lead: `85` published CSF genes (`\|log2FC\| > 20`)** | **`71 / 85` zero in one group**; med detected `4.0/20` (range `2–6`); `11/85` pass expr filter; `3/85` Fisher `p < 0.05` (`5/85` MWU) |
| Cohort & sex check (`46` libraries; `14` title-paired) | `Y-chr = 0.00` in `46/46` (`100%` female); `2` CSF columns matched approximately (swapping changes paired `q<0.05`: `0 → 2`, `min q = 0.0123`) |
| CSF blood-tap `HBB` & unexplained `'R'` suffix | `HBB > 1,000`: `5/13` vs `0/7` (`Fisher p = 0.114, MWU p = 0.067`; `>10k`: `4/13` vs `0/7`); `'R'`: `4/13` vs `0/7` (`p = 0.249`, excl. retains `91.2%`) |
| CSF ribosomal / cell-composition axis | `ribo_pct`: **`20.1% vs 12.2%`** (`g = +1.85, p = 0.0012, r = +0.70`); `PTPRC`: `847 vs 2,053 TPM`; within-group `r(ribo, DC) = -0.84`, `myeloid = -0.47`, `T = -0.06` |
| CSF DE (`12,989` genes) & label shuffles | Unadj OLS: **`145`** `q<0.05` (shuffles mean `0.4`, `P = 0.0005`); `QCadj`: `0` at `5%`, **`236` at `10%`**, `151` `p<0.001` (shuffles med `9`, `P = 0.0020`), `93.4%` kept; `QC+ribo`: `0`, `143/145` same sign, **`47.2%`** kept (`8` `p<0.001` vs med `8`) |
| Circularity & `r = 0.70` pure-noise control | `32/145` hits are `RP[SL]` (non-RP `61` hits keep **`67.1%`** under `+ribo`); random `r = 0.70` noise gives `0` hits in **`72%`** of tries but retains **`101%`** (`5th–95th: 82–120%`, `0.0% <= 61.6%`) |
| Full MSigDB Hallmark 2020 in CSF (`QCadj` / `+ribo`, uncorr.) | `ROS` (`47` g): `p = 0.033 / 0.216`; `p53` (`150` g): `p = 0.044 / 0.139`; `mTORC1` (`179` g): `b = -0.14, p = 0.038 / 0.697`; `OXPHOS` (`182` g): `p = 0.678 / 0.594` |
| `80%` power MDE (`p < 0.001`, med `SD = 1.58 log2`) | Unadjusted **`2.29 SD` (`~12-fold`)**; `+ribo_pct` **`3.21 SD` (`~33-fold`)**; paired `8v6` (`p < 1e-4`) **`3.70 SD`** |
| PBMC (`15,356` g) & Paired `Δ` (`16,596` g) | PBMC: `628` Welch (`496` OLS) → `0` under `QCadj` (`min q = 0.2652`); Paired `Δ`: `0` unadj (`min q = 0.1429`) & `QC+CCadj` (`0.4295`) |

### Run

```bash
python gse297499-yale-csf-rnaseq/reproduce.py
# Optional: --cache-dir /path/to/cache --supp-zip /path/to/PMC12811860_supp.zip
```
