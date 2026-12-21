# `GSE221921` (`PMC10873305`, *Scientific Reports* 2024) — Whole-Blood RNA-Seq Audit in Fibromyalgia (`N = 189`)

- **Publication & GEO Deposit:** Mohapatra et al., *"Identification of unique genomic signatures in patients with fibromyalgia and chronic pain"*, *Scientific Reports* (2024), DOI [`10.1038/s41598-024-53874-8`](https://doi.org/10.1038/s41598-024-53874-8), [`PMC10873305`](https://pmc.ncbi.nlm.nih.gov/articles/PMC10873305/), PMID `38366049`; NCBI GEO [`GSE221921`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221921) (`N = 189`: `96` Fibromyalgia vs `93` Controls; `21,375` unique Hugo gene symbols in FPKM).
- **Public Upstream Data (Auto-Downloaded Live, `~19 s`, `58 MB`):** `GSE221921_FM_ProcessedData.xlsx` directly from NCBI GEO HTTPS FTP. Zero raw sample or GSM identifiers are embedded or printed.

---

## Plain-English Summary

Mohapatra et al. (*Scientific Reports*, 2024) profiled whole-blood RNA-seq from what the paper describes as *"96 fibromyalgia patients and 93 matched controls"*, reporting *"3 major fibromyalgia-associated expression signatures"* and pathway alterations in lysosomal (`CLEAR`), `RhoGDI`, and extracellular-matrix (`ECM`) genes. Auditing the deposited GEO workbook directly reveals four concrete design and pre-analytical confounds: (1) **a `50.7` percentage-point sex imbalance (`94.8%` vs `44.1%` female, `Fisher p = 3.47e-15`) alongside `9` expression-inferred sex-chromosome discordances** (`4` annotated control males with female `Y`-chromosome profiles and `5` annotated females with high `Y`-linked expression, including `2` low-`XIST` and `3` high-`Y`/high-`XIST` libraries, plus `5` moderate-`Y` females — metadata errors, sample swaps, or index hopping cannot be distinguished from the processed FPKM table alone); (2) **sequential sample-order batch drift** separating patients from controls (`median 597.0 vs 439.0, rho = +0.380, p = 1.87e-7`) that tracks large shifts in detected genes (`rho = +0.574`), mitochondrial fraction (`rho = -0.543`), and erythroid transcripts (`rho = +0.517`), and **predicts diagnosis from sample order alone with `5-fold CV AUC = 0.718` (`0.759` in concordant females)**; (3) **unsupervised `k = 3` clusters inside fibromyalgia separate primarily by library scaling and platelet fraction (`6.1×` `tot_fpkm` swing `KW p = 6.55e-13`, `n_det_gt1 p = 2.10e-11`, `platelet p = 1.78e-10`, `sample_num p = 2.57e-5`) and mirror the same technical axes inside healthy controls** (`tot_fpkm p = 6.03e-12`, `platelet p = 2.27e-8`, `ribo_pct p = 3.62e-8`); and (4) **genome-wide differential expression genuinely shrinks in BOTH BH-FDR count and effect size** — across all `N = 189`, BH-FDR `< 0.05` DEGs drop from `7,806` to `109` (`M2 +Globin/Lib/Cell`, **median effect-size retention `24.0%`**) and `89` (`M3 +Order+Ribo+MT`, **`21.4%`** median effect size retained, `-98.86%` FDR count), and in clean concordant females (`N = 122`: `83` FM vs `39` Controls), DEGs drop from `5,177` to `10` (`F2`, **`36.4%`** median effect size retained) and **`1 / 15,785` (`ZNF827`, `F3`, `33.8%` median effect size retained, `-99.98%` FDR count)**, while headline `CLEAR`, `GC/NR3C1`, `IFN-I`, `OXPHOS`, `ECM`, `PROK2`, `UGP2`, and `ARHGDIB` attenuate to non-significance (noting honestly that `197–198` genes still reach `p < 0.001` vs `15.8` null expectation and residualized CV AUC stays `0.625–0.687`, which could reflect residual biology or unmeasured age/BMI/medication/flow-cell confounding absent from GEO). *(Research use only — not clinical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Sex imbalance: `91/96 (94.8%)` annotated female in Fibromyalgia vs `41/93 (44.1%)` in Controls (`50.7 pp`, `Fisher p = 3.47e-15`).
  - Expression-inferred sex-chromosome concordance (`RPS4Y1`, `DDX3Y`, `KDM5D`, `UTY` vs `XIST`): `9/189` strict discordances — `4` annotated Control males with `Y_mean < 0.5` (`median Y = 0.17, XIST = 9.4` FPKM) and `5` annotated females (`4` FM, `1` Ctrl) with `Y_mean > 5.0` (`median Y = 15.34, XIST = 138.1` FPKM: `2` with `XIST < 5` plus `3` with `XIST >= 5`) — plus `5` moderate-`Y` annotated females (`2 < Y_mean <= 5`), leaving `N = 122` clean concordant females (`83` FM vs `39` Ctrl).
  - Sample numeric order tracks diagnosis (`597.0 vs 439.0, rho = +0.380, p = 1.87e-7`), global transcriptome QC (`n_det_gt1 rho = +0.574`, `mt_pct rho = -0.543`, `erythroid rho = +0.517`), and yields `5-fold CV AUC = 0.718` (`N = 189`) and `0.759` (`N = 122` concordant females) using sample order alone.
  - Unsupervised `k = 3` clustering on top 5 PCs separates FM libraries by `6.1×` `tot_fpkm` (`235,597` vs `606,953` vs `1,431,636`, `KW p = 6.55e-13`), `n_det_gt1` (`p = 2.10e-11`), `platelet` (`p = 1.78e-10`), and `sample_num` (`p = 2.57e-5`), and separates healthy controls along the same technical axes (`tot_fpkm p = 6.03e-12`, `platelet p = 2.27e-8`, `ribo_pct p = 3.62e-8`).
  - **Both FDR counts AND median effect-size retention drop sharply across `15,785` expressed genes (`mean FPKM >= 1.0`):** in `N = 189`, BH-FDR `< 0.05` DEGs drop from `7,806` (`M0`) → `4,585` (`M1 +CleanGenSex`, `80.5%` median effect retained) → `109` (`M2 +Globin/Lib/Cell`, **`24.0%`** median effect retained, `198` at `p < 0.001`) → `89` (`M3 +Order+Ribo+MT`, **`21.4%`** median effect retained, `-98.86%` FDR count, `197` genes at `p < 0.001`); in clean concordant females (`N = 122`), DEGs drop from `5,177` (`F0`) → `10` (`F2`, **`36.4%`** median effect retained, `-99.81%`) → **`1` (`ZNF827`, `F3`, `33.8%` median effect retained, `-99.98%`, `198` genes at `p < 0.001`)**. Out-of-sample CV AUC drops from `0.882` (raw top 500) to `0.625` (`0.687` in concordant females) after strictly inside-fold QC+order residualization, whereas `QC+Cell` alone achieves `0.792`.
  - Headline pathways attenuate under `M2`/`M3`: `CLEAR_Lysosomal` (`M0 p = 2.59e-4 → M2 p = 0.603, M3 p = 0.483`), `ECM_Collagen` (`M0 p = 1.84e-8 → M3 p = 0.165`), `ARHGDIB` (`M0 p = 7.88e-4 → M3 p = 0.743`), `Neutrophil_Granule` (`M0 p = 5.93e-7 → M3 p = 0.062`), `GC_NR3C1_Stress` (`M3 p = 0.738`), `IFN_I_ISG` (`M3 p = 0.431`), `Nuclear_OXPHOS` (`M3 p = 0.824`), and `PROK2`/`S100A8`/`UGP2`/`NT5C2`/`DDIT4`/`FOXO1`/`SIGLEC10` (`M3 p = 0.073–0.847`); `F13A1` flips from raw `-0.424 (p = 0.0032)` to `+0.240 (p = 2.69e-4)` once monocyte/platelet shifts are controlled.
- **Remains open (not established by this check):**
  - The public GEO workbook contains processed FPKM values and `Etiology`/`Gender` metadata only, without age, BMI, medication logs, RNA-extraction dates, sequencing flow-cell IDs, or raw unnormalized read counts.
  - Because `197–198` genes still reach `p < 0.001` (vs `15.8` null expectation) and inside-fold residualized CV AUC remains `0.625–0.687` after `M3`/`F3` adjustment, modest residual differences remain in the dataset — though without age, BMI, medication, or flow-cell metadata, biological signal cannot be separated from unmeasured confounding. Re-quantifying raw counts with `DESeq2`/`edgeR`, explicit flow-cell/batch covariates, and balanced sex/age recruitment would be required to test whether any residual signals (such as `ZNF827`) replicate in fibromyalgia.

## Specific Questions for Authors / Reviewers

1. **Control matching & expression-inferred sex discordances:** Why did the *"93 matched controls"* group contain `44.1%` females compared with `94.8%` in Fibromyalgia (`p = 3.47e-15`), and can the authors clarify whether the `9` libraries with discordant `Y`-chromosome/`XIST` expression reflect metadata entry errors, sample swaps, or cross-sample index hopping?
2. **Sequential sample-order batch confounding:** What laboratory, collection-date, or sequencing-run variable corresponds to the numeric sample ordering that separates cases from controls (`p = 1.87e-7`, `CV AUC = 0.718–0.759`) and tracks detected gene count (`rho = +0.574`) and mitochondrial transcript fraction (`rho = -0.543`)?
3. **Technical basis of the `"3 fibromyalgia signatures"` and DEG attenuation:** Given that `k = 3` clustering inside both Fibromyalgia and healthy controls separates a `6.1×` swing in total FPKM (`p = 6.55e-13`) and platelet markers (`p = 1.78e-10`), and that female DEGs drop from `5,177 → 1` with `66%` median effect-size shrinkage (`33.8%` retained) after cell-composition, library-size, and sample-order adjustment, do any of the three reported clinical subgroups persist after TMM/DESeq2 normalization and batch/cell-type correction?

---

## Exact Numbers & Reproduction

| Model Specification (`15,785` Expressed Genes, Mean FPKM `>= 1.0`) | Cohort `N` | `BH-FDR < 0.05` | Median Effect Retained vs Unadj | `p < 0.001` (`15.8` exp) | Strict 5-Fold CV AUC |
|---|---:|---:|---:|---:|---|
| `M0` All Unadjusted | `189` | `7,806` | `100.0%` | `4,492` | Raw Top-500: `0.882` |
| `M1` All `+CleanGenSex (Y < 2)` | `189` | `4,585` | `80.5%` | `2,030` | **Sample-Order ONLY: `0.718`** |
| `M2` All `+Sex +Globin/Lib/Cell` | `189` | `109` (`-98.6%`) | **`24.0%`** | `198` | **QC+Cell ONLY: `0.792`** |
| `M3` All `+M2 +Order +Ribo +MT` | `189` | `89` (`-98.9%`) | **`21.4%`** | `197` | Inside-fold Resid: `0.625` |
| `F0` Clean Concordant Female Unadjusted | `122` (`83/39`) | `5,177` | `100.0%` | `2,074` | Raw Top-500: `0.818` |
| `F2` Clean Concordant Female `+Globin/Lib/Cell` | `122` (`83/39`) | `10` (`-99.8%`) | **`36.4%`** | `179` | **Sample-Order ONLY: `0.759`** |
| **`F3` Clean Concordant Female `+Cell +Order+Ribo+MT`** | `122` (`83/39`) | **`1`** (`ZNF827`, `-99.98%`) | **`33.8%`** | `198` | Inside-fold Resid: `0.687` |

### Run

```bash
python gse221921-fm-blood-rnaseq/reproduce.py
# Optional flags:
#   --cache-dir /path/to/cache
#   --xlsx /path/to/GSE221921_FM_ProcessedData.xlsx
```
