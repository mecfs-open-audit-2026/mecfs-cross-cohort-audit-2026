# `GSE297499` (`PMC12811860`, Yale, Jan 2026) — Paired Human CSF + PBMC Bulk RNA-Seq Audit

- **Publication & GEO Deposit:** Yale COVID Mind Study, [`PMC12811860`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12811860/), NCBI GEO [`GSE297499`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297499) (released January 21, 2026; `N = 46` female bulk RNA-seq libraries: `20` CSF [`13` NP-Long COVID vs `7` Asymptomatic Post-COVID Controls] + `26` PBMC [`17` Cases vs `9` Controls], with `14` exact paired CSF+PBMC donors).
- **Public Upstream Data (Auto-Downloaded Live, `~5 s`, `4.45 MB`):** `GSE297499_series_matrix.txt.gz`, `GSE297499_final_processed_tpm_values_csf.txt.gz` (`1.68 MB`), and `GSE297499_final_processed_tpm_values_pbmc.txt.gz` (`2.77 MB`) directly from NCBI GEO HTTPS FTP. Zero raw donor numbers, GSM accessions, or single-library outlier maxima are embedded or printed.

---

## Plain-English Summary

`GSE297499` (`PMC12811860`) is a paired human cerebrospinal fluid (`CSF`) and blood (`PBMC`) bulk RNA-seq cohort in women with neuropsychiatric Long COVID (`13` vs `7` CSF; `17` vs `9` PBMC), reporting `85` extreme CSF differentially expressed genes (`|log2FC| > 20`, led by `FBXO2 +22.99` and `CRYM -26.02`) and divergent CSF-vs-PBMC `OXPHOS`/`ROS`/`P53`/`MTORC1` pathways. Auditing the deposited TPM matrices and GEO metadata clarifies what drives the CSF signal and where covariate confounding sits: (1) **no gene passes BH-FDR `< 0.05` after QC adjustment, but the shrinkage comes specifically from ribosomal-protein transcript share rather than hemoglobin or buffer alone** — adding hemoglobin, `MT%`, genes detected, and buffer suffix (`R`) moves the `145` unadjusted OLS `q < 0.05` CSF hits across the FDR threshold while leaving all `145/145` with the same sign and **`88.4%`** of their original median effect size (`93.4%` before adding `R`-suffix); effects attenuate substantially only when **ribosomal-protein transcript share (`ribo_pct` median `20.1%` vs `12.2%`, `MWU p = 0.0012`, `Pearson r = +0.70` with case status; long leukocyte `PTPRC` `847` vs `2,053` TPM, `p = 0.0012`)** is included (`61.6%` retention with `+ribo_pct` alone; `47.2%` with `QC + ribo_pct`, leaving `8` genes at `p < 0.001` vs `13.0` expected) — an axis that cannot be separated from diagnosis in `20` libraries because no per-library RNA input or RIN is deposited; (2) **`5` of `13` case CSF libraries carry high `HBB` (`> 1,000` TPM) vs `0` of `7` controls (`Fisher p = 0.114`, `MWU p = 0.067`; `4/13` vs `0/7 > 10,000` TPM)**, and adjusting for hemoglobin alone leaves the `145` unadjusted effects at `96.0%` of their original median size; (3) **`4` of `13` case CSF libraries vs `0` of `7` controls carry an `R` preservation suffix (`Fisher p = 0.249`)**, and excluding those four libraries leaves the `145` effects largely intact (`median 91.2%`); and (4) **the headline `±23–26 log2FC` genes (`FBXO2`, `CRYM`) are driven by zeros (`FBXO2` non-zero in `6/13` vs `0/7`, `CRYM` in `0/13` vs `2/7`; median `0.00` TPM in both groups)**, while the four published CSF pathway modules correlate with `MT%` (`rho = -0.42` to `-0.81`) and attenuate to `p = 0.23–0.46` after basic QC adjustment.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - All `46 / 46` libraries confirm `100%` female biology (`Y-chr = 0.00 TPM`), and `15` polymorphic HLA/cis-eQTL fingerprint genes biologically confirm `14` paired CSF+PBMC donors (`8` Case, `6` Control; same-donor median `r = +0.513` vs off-diagonal `-0.047`, `MWU p = 2.32e-8`).
  - **CSF ribosomal/long-transcript axis (the main axis of case–control separation):** `ribo_pct` median is `20.1%` in Cases vs `12.2%` in Controls (`Hedges' g = +1.85, MWU p = 0.0012, Pearson r = +0.70` with case status), while the long leukocyte transcript `PTPRC` (CD45) drops from `2,053` to `847` TPM (`g = -2.29, p = 0.0012`). Because `ribo_pct` correlates `r = +0.70` with diagnosis and no per-library RNA input or RIN is deposited, technical input/RNA-quality bias cannot be separated from biological cell-state shifts in `20` libraries.
  - **Blood-tap `HBB` and `R`-suffix imbalance (present in a subset of cases, but not the main driver of the `145` unadjusted CSF hits):** `5 / 13` Case CSF libraries vs `0 / 7` Controls exceed `1,000` TPM `HBB` (`4/13` vs `0/7 > 10,000` TPM; medians `488.1` vs `11.3` TPM; `Fisher p = 0.114, MWU p = 0.067`); adjusting for `log2(HB)` alone retains `96.0%` of unadjusted median effect size across the `145` OLS hits (`145/145` same sign). Similarly, `4 / 13` Cases vs `0 / 7` Controls carry an `R` preservation suffix (`Fisher p = 0.249`), and excluding those four libraries leaves the `145` effects at `91.2%` of their original median size.
  - **FDR vs effect-size retention across `12,989` expressed CSF genes (`log2[TPM + 0.5]`):** Unadjusted OLS yields `145` genes at `q < 0.05` (`207` on Welch; `197` at `p < 0.001` vs `13.0` expected). Under `QCadj (HB+MT+nDet)` (`0` at `q < 0.05`, `min q = 0.0617`) and `QC + R_suffix` (`0` at `q < 0.10`, `min q = 0.1280`), all `145/145` retain their sign with `93.4%` and `88.4%` median effect-size retention (`151` and `95` genes at `p < 0.001`). Adding `ribo_pct` is what shrinks effect sizes (`+ribo_pct` alone: `61.6%` retention, `29` at `p < 0.001`; `QC + ribo_pct`: **`47.2%`** retention, `8` at `p < 0.001` vs `13.0` expected, `min q = 0.8216`).
  - **PBMC (`15,356` genes) and paired `Δ(CSF − PBMC)` (`16,596` genes):** PBMC `628` unadjusted Welch `q < 0.05` genes (aligned with `PC1` library-complexity/`XIST` batch `rho = +0.975 / +0.964`) drop to `0 / 15,356` under `QCadj` (`min q = 0.2652`); paired `Δ(CSF − PBMC)` yields `0 / 16,596` unadjusted (`min q = 0.1429`) and under `QC + CCadj` (`min q = 0.4295`).
  - **Headline genes and pathways:** Across `56,609` genes in CSF, `10,074` (`5,742` Case-only, `4,332` Control-only) are non-zero in just one group; `FBXO2` (`6/13` vs `0/7`, median `0.00` in both groups, `QC+ribo p = 0.704`) and `CRYM` (`0/13` vs `2/7`, median `0.00` in both groups, `QC+ribo p = 0.837`) are driven by zeros, and the four published CSF pathway modules (`OXPHOS`, `ROS`, `P53`, `MTORC1`) correlate with `MT%` (`rho = -0.42` to `-0.81`) and attenuate to `p = 0.232–0.455` under `QCadj`.
- **Remains open (not established by this check):**
  - Because raw counts, FASTQ metrics, per-library RNA input, RIN/DV200, sequencing batch dates, and clinical CSF RBC counts are not deposited in GEO, this audit evaluates the deposited TPM tables rather than re-quantifying raw counts with `edgeR`/`DESeq2` shrinkage (`apeglm`/`ashr`).
  - In `20` CSF libraries, the dominant ribosomal-protein vs long-transcript axis (`r = +0.70` with case status) cannot be separated into technical (RNA input/degradation) versus cellular differences without per-library QC records or an independent, single-protocol cohort.

## Specific Questions for Authors / Reviewers

1. **Ribosomal vs long-transcript axis (`ribo_pct` `20.1%` vs `12.2%`, `r = +0.70` with diagnosis):** Were per-library CSF RNA input mass, RIN/DV200, PCR cycle number, or library-prep batch balanced between Cases and Controls, and could those metrics be shared to distinguish technical RNA-quality/length bias from cellular ribosomal upregulation?
2. **CSF blood-tap RBC counts & preservation buffer (`5/13` vs `0/7 > 1,000` TPM `HBB`; `4/13` vs `0/7` `R`-suffix):** What were the clinical CSF RBC counts for the `4` Case libraries exceeding `10,000` TPM `HBB`, and were `RNALater` (`R`-suffix) versus `FBS/DMSO` storage protocols randomized across diagnostic groups?
3. **Unshrunk zero-group `±23–26 log2FC` DEGs (`FBXO2`, `CRYM`):** Were LFC shrinkage (`apeglm`/`ashr`) and minimum detection filters applied before highlighting `FBXO2` (`6/13` vs `0/7`, median `0`) and `CRYM` (`0/13` vs `2/7`, median `0`) as headline CSF biomarkers?

---

## Exact Numbers & Reproduction

| Check (`GSE297499`, `N = 46`: `20` CSF + `26` PBMC) | Live-Computed Result |
|---|---|
| Biological pairing (`14` paired donors, `15` HLA/cis-eQTL genes) | Same-donor median `r = +0.513` vs off-diagonal `-0.047` (`MWU p = 2.32e-8`) |
| CSF blood-tap `HBB` (`> 1,000` TPM / median / `+log2_hb` effect retention) | `5/13` vs `0/7` (`Fisher p = 0.114, MWU p = 0.067`; `4/13` vs `0/7 > 10,000`); medians `488.1` vs `11.3` TPM; **`+log2_hb` retains `96.0%`** of unadj effect sizes |
| CSF `'R'` preservation suffix (`RNALater`) | `4/13` Cases vs `0/7` Ctrls (`Fisher p = 0.249`); **excluding these 4 leaves `91.2%`** of unadj effect sizes intact |
| CSF ribosomal / long-transcript axis (`ribo_pct` / `PTPRC`) | **`20.1% vs 12.2%` (`g = +1.85, MWU p = 0.0012, r = +0.70` w/ case)** / **`847 vs 2,053 TPM` (`g = -2.29, p = 0.0012`)** |
| CSF FDR & effect-size retention (`12,989` genes; `145` unadj OLS `q < 0.05`) | `QC+R`: `0` `q < 0.05` (`min q = 0.128`), **`88.4%`** med effect retained (`145/145` same sign); **`QC+ribo`: `0` `q < 0.10` (`min q = 0.822`), `47.2%`** retained (`8` at `p < 0.001` vs `13.0` exp) |
| Headline zero-driven genes (`FBXO2` / `CRYM`) & CSF pathways | `6/13 vs 0/7` & `0/13 vs 2/7` (both med `0.00`; `QC+ribo p = 0.704 / 0.837`); `OXPHOS`/`ROS`/`P53`/`MTORC1` `QCadj p = 0.232–0.455` |
| PBMC (`15,356` genes) & Paired `Δ(CSF − PBMC)` (`16,596` genes) | `0 / 15,356` PBMC (`QCadj min q = 0.265`) & `0 / 16,596` Paired `Δ` (`QC+CCadj min q = 0.430`) |

### Run

```bash
python gse297499-yale-csf-rnaseq/reproduce.py
# Optional: --cache-dir /path/to/cache
```
