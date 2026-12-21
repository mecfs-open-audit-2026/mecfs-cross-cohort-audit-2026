# `GSE297499` (`PMC12811860`, Yale, Jan 2026) — Paired Human CSF + PBMC Bulk RNA-Seq Audit

- **Publication & GEO Deposit:** Yale COVID Mind Study, [`PMC12811860`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12811860/), NCBI GEO [`GSE297499`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297499) (released January 21, 2026; `N = 46` female bulk RNA-seq libraries: `20` CSF [`13` NP-Long COVID vs `7` Asymptomatic Post-COVID Controls] + `26` PBMC [`17` Cases vs `9` Controls], with `14` exact paired CSF+PBMC donors).
- **Public Upstream Data (Auto-Downloaded Live, `~5 s`, `4.45 MB`):** `GSE297499_series_matrix.txt.gz`, `GSE297499_final_processed_tpm_values_csf.txt.gz` (`1.68 MB`), and `GSE297499_final_processed_tpm_values_pbmc.txt.gz` (`2.77 MB`) directly from NCBI GEO HTTPS FTP. Zero raw donor numbers or GSM accessions are embedded or printed.

---

## Plain-English Summary

`GSE297499` (`PMC12811860`) is one of the largest public paired human cerebrospinal fluid (`CSF`) and blood (`PBMC`) RNA-seq cohorts in women with neuropsychiatric Long COVID, reporting `85` extreme CSF differentially expressed genes (`|log2FC| > 20`, led by `FBXO2 +22.99` and `CRYM -26.02`) and divergent CSF-vs-PBMC `OXPHOS`/`ROS`/`P53`/`MTORC1` pathways. Auditing the deposited TPM matrices and GEO metadata exposes four compounding pre-analytical and statistical failures: (1) **severe lumbar-puncture blood-tap hemoglobin contamination in Case CSF**—median `HBB` is **`43.1×` higher in Cases (`488.1` vs `11.3` TPM)**, with **`5 / 13` Cases versus `0 / 7` Controls exceeding `1,000` TPM `HBB`** (`4 / 13` vs `0 / 7` `> 10,000` TPM, peaking at **`113,659` TPM `HBB`** and `14.7%` total hemoglobin transcriptome); (2) **pronounced ultra-low-input (`500 pg`) ribosomal / mRNA-length bias**—short ribosomal transcripts surge in Case CSF (`ribo_pct` median **`20.1%` vs `12.2%`, `Hedges' g = +1.85, MWU p = 0.0012`**) while the long pan-leukocyte housekeeping gene `PTPRC` (CD45, `9.3 kb` mRNA / `118 kb` span) drops **`847` vs `2,053` TPM (`g = -2.29, p = 0.0012`)**; (3) **an unbalanced preservation buffer (`R` suffix = `RNALater` vs `FBS/DMSO`, disclosed in Methods)** affecting **`4 / 13` Case CSF libraries versus `0 / 7` Controls**, where within-case `R`-suffix libraries show higher `ribo_pct` (`23.2% vs 18.7%, p = 0.0336`) and mirror the overall Case-vs-Control fold-change vector (`Spearman rho = +0.243, p = 1.62e-173`); and (4) **headline `±23–26 log2FC` genes (`FBXO2`, `CRYM`) are textbook zero-inflation mirages** (`median 0.00 vs 0.00 TPM`; `FBXO2` nonzero in `6/13 vs 0/7`, `CRYM` nonzero in `0/13 vs 2/7`). Adjusting for basic QC (`log2_HB + MT% + nDet` plus `R`-suffix or `ribo_pct`) collapses **all CSF (`0 / 12,989`), PBMC (`0 / 15,356`), and paired `Δ(CSF − PBMC)` (`0 / 16,596`) differential expression hits to `0` BH-FDR survivors** and eliminates all four published CSF pathway modules (`p = 0.23–0.46`).

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - All `46 / 46` libraries confirm `100%` female biology (`Y-chr = 0.00 TPM`), and `15` polymorphic HLA/cis-eQTL fingerprint genes biologically confirm `14` paired CSF+PBMC donors (`8` Case, `6` Control; same-donor median `r = +0.513` vs off-diagonal `-0.047`, `MWU p = 2.32e-8`).
  - Case CSF exhibits `43.1×` higher median `HBB` (`488.1` vs `11.3` TPM; `8/13` vs `1/7 > 100` TPM; `5/13` vs `0/7 > 1,000` TPM; `4/13` vs `0/7 > 10,000` TPM; `log2_HB g = +0.827, Welch p = 0.0386`), elevated short ribosomal fraction (`ribo_pct 20.1% vs 12.2%, g = +1.85, MWU p = 0.00116`), depleted long leukocyte `PTPRC` (`847 vs 2,053 TPM, g = -2.29, p = 0.00116`), and `4/13` Case vs `0/7` Control `R`-suffix preservation imbalance.
  - Across `56,609` genes in CSF, `10,074` (`5,742` Case-only, `4,332` Control-only) are nonzero in just one group; `FBXO2` (`6/13 vs 0/7`, med `0 vs 0`, `QCadj HC3 p = 0.094`, `QC+ribo p = 0.704`) and `CRYM` (`0/13 vs 2/7`, med `0 vs 0`, `Welch p = 0.194`, `QC+ribo p = 0.837`) fail QC adjustment, as do `LAPTM5`, `RACK1`, `UBC`, and `PPIA` (`QC+ribo p = 0.068–0.364`) and all four published pathway modules (`OXPHOS`, `ROS`, `P53`, `MTORC1`: `rho_MT = -0.42` to `-0.81`, `QCadj p = 0.232–0.455`).
  - Genome-wide BH-FDR survivors collapse to **zero**: CSF `207` unadjusted `q < 0.05` → **`0 / 12,989`** under `QCadj` (`q < 0.05`, `min q = 0.0617`), **`0 / 12,989`** under `QC + R_suffix` (`q < 0.10`, `min q = 0.1280`), and **`0 / 12,989`** under `QC + ribo_pct` (`q < 0.10`, `min q = 0.8216`); PBMC `628` unadjusted `q < 0.05` (driven by `PC1` library-complexity/`XIST` batch `rho = +0.975 / +0.964`) → **`0 / 15,356`** under `QCadj` (`min q = 0.2652`); paired `Δ(CSF − PBMC)` → **`0 / 16,596`** unadjusted (`min q = 0.1429`) and under `QC + CCadj` (`min q = 0.4295`).
- **Remains open (not established by this check):**
  - Because raw counts and FASTQ quality metrics (e.g., RIN/DV200, sequencing batch dates, RBC counts from clinical CSF hematology) are not included in the public TPM deposit, this audit evaluates the deposited TPM tables rather than re-quantifying raw counts with `edgeR`/`DESeq2` shrinkage (`apeglm`/`ashr`).
  - A null result in `13 vs 7` bulk CSF libraries confounded by blood-tap contamination and mixed preservation buffers does not rule out subtle cell-type-specific CNS immune shifts in larger, single-protocol, RBC-screened CSF cohorts.

## Specific Questions for Authors / Reviewers

1. **Lumbar-puncture blood-tap contamination (`5/13` Cases > `1,000` TPM `HBB`):** What were the clinical CSF RBC counts for the `4` Case CSF libraries with `HBB > 10,000` TPM (up to `113,659` TPM), and do any CSF DEGs survive after excluding traumatic taps and adjusting for `log2(HB)`?
2. **Mixed CSF preservation buffers (`4/13` Cases vs `0/7` Controls `R`-suffix) & `500 pg` length bias:** Because `PMC12811860` Methods note CSF pellets were stored in either `RNALater` or `FBS/DMSO` and `4/13` Cases vs `0/7` Controls carry the `R` suffix alongside a strong `ribo_pct` (`20.1% vs 12.2%`) and `PTPRC` (`847 vs 2,053 TPM`) shift, how many CSF DEGs survive after adjusting for preservation buffer and RNA degradation/ribosomal fraction?
3. **Unshrunk zero-group `±23–26 log2FC` DEGs (`FBXO2`, `CRYM`):** Were LFC shrinkage (`apeglm`/`ashr`) and minimum expression/detection filters applied before highlighting `FBXO2` (`6/13 vs 0/7`, median `0`) and `CRYM` (`0/13 vs 2/7`, median `0`) as headline CSF biomarkers?

---

## Exact Numbers & Reproduction

| Forensic Check (`GSE297499`, `N = 46`: `20` CSF + `26` PBMC) | Live-Computed Result |
|---|---|
| Biological pairing (`14` paired donors, `15` HLA/cis-eQTL genes) | Same-donor median `r = +0.513` vs off-diagonal `-0.047` (`MWU p = 2.32e-8`) |
| Case vs Control CSF blood-tap `HBB` (`> 1,000` TPM / median) | **`5/13` vs `0/7`** (`4/13` vs `0/7 > 10,000`); **`488.1` vs `11.3` TPM (`43.1×`, max `113,659`)** |
| CSF `500 pg` ribosomal/length bias (`ribo_pct` / `PTPRC`) | **`20.1% vs 12.2%` (`g = +1.85, p = 0.0012`)** / **`847 vs 2,053 TPM` (`g = -2.29, p = 0.0012`)** |
| Unbalanced CSF `'R'` preservation suffix (`RNALater`) | **`4/13` Cases vs `0/7` Ctrls**; within-case `ribo_pct 23.2% vs 18.7% (p = 0.0336)`, `rho = +0.243` |
| Headline zero-inflation genes (`FBXO2` / `CRYM`) | `6/13 vs 0/7` (`med 0 vs 0, QC+ribo p = 0.704`) / `0/13 vs 2/7` (`med 0 vs 0, QC+ribo p = 0.837`) |
| Published CSF pathways (`OXPHOS`, `ROS`, `P53`, `MTORC1`) | Track `MT%` (`rho = -0.42` to `-0.81`); **all null under `QCadj` (`p = 0.232–0.455`)** |
| Genome-wide BH-FDR survivors (`CSF` / `PBMC` / `Paired Δ`) | **`0 / 12,989`** (`QC+R min q = 0.128`; `QC+ribo 0.822`) / **`0 / 15,356`** (`QCadj min q = 0.265`) / **`0 / 16,596`** (`QC+CCadj min q = 0.430`) |

### Run

```bash
python gse297499-yale-csf-rnaseq/reproduce.py
# Optional: --cache-dir /path/to/cache
```
