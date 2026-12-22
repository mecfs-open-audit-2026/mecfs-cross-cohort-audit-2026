# Oda et al. (*Cells* Oct 2026, `PXD081034` / `PMC13761425`) — CHARM Longitudinal PBMC-EV Proteomics Contamination & Batch-Free Paired `DiD` Audit

- **Publication:** Oda K, Belmonte A, Boulifard D, Jakubski S, White L, Beckett C, Letizia A, Porter C, Villasante E, Johnson YS, & Wijayalath W, *"Extracellular Vesicle Protein Cargo Reveals Potential Long-Term Biological Impact of Long COVID"*, *Cells* (Oct 29, 2026), `15(21):1969` | PMID: `43027326` | [`PMC13761425`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13761425/) | DOI: [`10.3390/cells15211969`](https://doi.org/10.3390/cells15211969).
- **Public Upstream Data (Auto-Downloaded Live, `~15–25 s` cold):** All `34` `.mzTab` archive entries deposited on EBI PRIDE [`PXD081034`](https://www.ebi.ac.uk/pride/archive/projects/PXD081034) (`33` valid Proteome Discoverer `.mzTab` files + `1` broken server-side directory inode returning `819 B` HTML). Zero raw participant numbers or individual run identifiers are printed.
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (standalone live download, `0 B` stderr, zero hardcoded numbers).

---

## Plain-English Summary

Oda et al. (*Cells*, Oct 29, 2026) performed longitudinal label-free nano-LC-MS/MS proteomics on extracellular vesicles released **ex vivo by cultured freeze-thawed PBMCs** (`PBMC-EVs`, not direct circulating plasma EVs) from `17` CHARM US Marine recruits (`9` `NON_PASC`, `8` `PASC`) sampled pre-infection (`T0`) and `6–8` months post-infection (`T1`/`C2`), using `10%` exosome-depleted FBS culture media and ExoQuick-TC ULTRA polymer precipitation normalized to `10 µg` BCA total protein per sample. The authors are commendably transparent on several design points: Section 2.6 explicitly discloses that *"paired T0 and T1 samples from each individual were analyzed within the same instrument run, with PASC and non-PASC cohorts run in separate, sequential batches"*; Section 2.7 notes qualitatively that keratinocyte/skin and some FBS proteins were removed downstream as contaminants; Sections 2.1 and 3.2 disclose excluding one participant (`PASC8`) for lacking ExoCarta EV markers at `T1`; and Section 3.3 / Study Limitations explicitly frame `PASC1` and `PASC7` as `n = 1` case observations, disclose pooling `PASC2–6`, and acknowledge the small, young, mostly unvaccinated Marine cohort.

Auditing all `34` deposited PRIDE `.mzTab` entries directly from EBI PRIDE reveals four major quantitative findings that are **not** disclosed in the manuscript:

1. **Undisclosed `97.0%` median skin + epidermal + FBS contamination load across all `33 / 33` valid runs:** Despite double-gloving (Sec. 2.3), human skin keratins (`KRT*`) alone account for **`79.5%–96.5%` (median `93.2%`)** of total MS1 intensity in every single run (`NON_PASC` median `94.2%` vs `PASC` median `90.8%`, `T0 MWU p = 0.0037`). Of the remaining non-keratin MS1 signal, non-keratin epidermal desmosome and cornified-envelope proteins (`DSG1, DSC1, PKP1, DSP, JUP, FLG2, HRNR, CDSN, TGM1, TGM3, CASP14, SPRR2D`, etc.) account for a further **`47.8%` median (`13.1%–73.5%`)**, and FBS/serum carryover (`ALB` and `AHSG` present in **`33 / 33` = `100%`** of runs) adds **`5.3%` median** (`0.8%–47.0%`). Together, skin (`KRT*` + epidermal) and FBS/serum contaminants make up **`97.0%` median (`84.7%–99.0%`)** of total MS1 intensity, leaving only **`3.0%` median (`1.0%–15.3%`)** clean EV proteome. Because samples were BCA-normalized to `10 µg` total protein before digestion, exogenous skin/FBS protein occupied nearly the entire injected dynamic range.
2. **100% cohort-batch separation drives pre-infection `T0` shifts, while batch-free paired `DiD` yields `0 / 37` `BH-FDR < 0.05` hits:** Inspecting the `.mzTab` `MTD ms_run[1]-location` headers verifies the exact acquisition split disclosed in Sec. 2.6: all `18 / 18` `NON_PASC` runs (batch `P1817`) were acquired on **`2025-05-15`**, whereas all `15 / 15` valid `PASC` runs (batch `P1832`) were acquired **`13` days later on `2025-05-28`** (`exact Fisher p = 9.64e-10`). That batch split produces significant pre-infection `T0` shifts in contaminants (`DSG1` `-1.12 log2, p = 5.86e-4, BH q = 0.0404`; `ALB` `+1.55, p = 0.0066`; `KRT%` `MWU p = 0.0037`). Computing the **batch-free paired longitudinal Difference-in-Differences** (`DiD = Δ(C2 − T0)_PASC − Δ(C2 − T0)_NON_PASC`) across all `16` complete pairs (`7` `PASC` vs `9` `NON_PASC`) yields **`0 / 37` proteins passing `BH-FDR < 0.05`** (`min q = 0.3306` on non-keratin-normalized `log2` abundance; **`0 / 37`, `min q = 0.4055`** on raw `log2` MS1 intensity). The only three nominal `p < 0.05` normalized `DiD` proteins are `ALB` (`-1.95, p = 0.0089, q = 0.331`, FBS carryover), `SLK` (`-1.52, p = 0.0465, q = 0.434`), and `SPRR2D` (`-1.65, p = 0.0481, q = 0.434`, epidermal cornified envelope). Zero hits survive across all four QC/leave-out sensitivity analyses (`0/34`, `0/33`, `0/27`, `0/24`). *(The manuscript's STRING/Reactome networks fed unthresholded individual `T1/T0 ≠ 1` protein unions without across-subject statistical testing.)*
3. **Single-run depth/albumin outlier concentrates coagulation, complement, and neutrophil detections, and `0 / 33` runs contain SARS-CoV-2:** One `PASC C2` run (matching the paper's `n = 1` `PASC1` case) is an extreme proteome-depth and albumin outlier (`514` total / `486` non-keratin / `384` quantified proteins — `3.06×` its own `T0` and `~4×` the cohort median — with `ALB = 3.28e8`, **`17.7×` the cohort median**). Across a reference 18-protein vascular/coagulation/complement/iron/neutrophil panel, `12 / 18` (`COLEC11, OSM, NRP1, NOTCH3, HSPG2, CDH5, ANGPT2, FTL, FTH1, TFRC, APCS, C4B`) are **`0 / 33` absent**, while **`F13A1, MMP9, VWF, C3`** (`35` PSMs, `10` unique peptides), **`C4A`** (`15` PSMs, `8` unique peptides), plus **`MPO, APOB, CD9`** are detected **exclusively (`1 / 33`) in that single outlier run** (`0 / 32` other runs). Canonical EV tetraspanins `CD63` and `CD81` are `0 / 33`, core ExoCarta markers (`GAPDH, ACTB, ENO1, TPI1, PRDX1, PRDX2, ANXA2`) drop identically from `T0` to `C2` in both `NON_PASC` (`7 → 4`, `Δ = -2.33, p = 0.0037`) and `PASC` (`4 → 2`, `Δ = -2.29, p = 0.0068`), **two** `PASC C2` runs have `0 / 7` core ExoCarta markers, and **`0 / 33` runs** detect any SARS-CoV-2 viral protein.
4. **Server-side PRIDE archive inconsistency (`33 / 34` vs `34 / 34` across EBI mirrors):** One `PASC C2` `.mzTab` entry in batch `P1832` resolves on one EBI PRIDE storage mirror as an empty server-side directory inode returning an **`819 B` HTML index page** (`33 / 34` valid files, `16` complete pairs, `924` non-keratin proteins, `0 / 37` paired `DiD` `BH-FDR < 0.05` [`min q = 0.3306` norm, `0.4055` raw]), while an alternate EBI PRIDE backend mirror serves the intact `1.18 MB` file (`34 / 34` valid files, `17` complete pairs, `933` non-keratin proteins, **`96.95%` median combined contamination**, **`0 / 37` paired `DiD` `BH-FDR < 0.05`** [`min q = 0.1358` norm, `0.3717` raw; `0` across all 4 QC/LOO checks: `0/35`, `0/34`, `0/30`, `0/28`], **`8 / 8` rare targets exclusively in the single `514`-protein outlier**, and **`0 / 34` SARS-CoV-2**). `reproduce.py` handles both mirror states dynamically without failing. *(Methodological analysis for scientific review only — not clinical or medical advice.)*

---

## What Is Verified vs. What Remains Open

| Aspect | Verified Directly from Public EBI PRIDE `.mzTab` Files (`PXD081034`) | What Remains Open |
|---|---|---|
| **Author-disclosed sequential cohort batches (Sec. 2.6)** | **Confirmed verbatim:** `18/18` `NON_PASC` (`P1817`) runs acquired `2025-05-15` vs `15/15` `PASC` (`P1832`) runs acquired `2025-05-28` (`13` days apart, Fisher `p = 9.64e-10`), producing pre-infection `T0` shifts (`DSG1 q = 0.0404`, `ALB p = 0.0066`, `KRT% p = 0.0037`). | Because `T0` and `C2` within each subject share a run date, paired within-subject `Δ(C2 − T0)` cancels additive batch offsets; however, multiplicative depth/sensitivity shifts between dates cannot be ruled out without randomized re-injection. |
| **Quantitative skin + epidermal + FBS contamination (`33 / 33` runs)** | **Verified (`97.0%` median total MS1):** `KRT*` = `93.2%` median (`79.5%–96.5%`), non-KRT epidermal desmosome/envelope = `47.8%` median of non-KRT, FBS/serum (`ALB`, `AHSG` `33/33`) = `5.3%` median of non-KRT → clean EV proteome = **`3.0%` median (`1.0%–15.3%`)**. | Whether the massive skin/epidermal load entered during PBMC culture, ExoQuick-TC precipitation/elution, BCA/acetone precipitation, or vendor LC-MS/MS sample prep cannot be pinpointed without procedural blank injections. |
| **Batch-free paired `DiD` across all `924` non-keratin proteins** | **`0 / 37` pass `BH-FDR < 0.05`:** Normalized `min q = 0.3306`; raw log2 `min q = 0.4055`; `0` FDR hits across all 4 QC/LOO models (`0/34`, `0/33`, `0/27`, `0/24`). Top normalized `DiD` nominal hits are `ALB` (`p = 0.0089`), `SLK` (`0.0465`), and `SPRR2D` (`0.0481`). | At `7` vs `9` complete pairs (and `~3%` clean EV MS1 dynamic range), this dataset has very low statistical power and **cannot exclude** subtle or phenotype-specific PBMC-EV proteomic differences in larger, cleaner cohorts. |
| **Single-run outlier & broken PRIDE entry** | **Verified:** `8 / 8` rare vascular/complement/neutrophil/tetraspanin hits (`F13A1, MMP9, VWF, C3, C4A, MPO, APOB, CD9`) appear solely in one `514`-protein / `17.7×`-ALB `PASC C2` run; `1 / 34` PRIDE `.mzTab` entries returns `819 B` HTML. | Re-uploading the missing `PASC C2` `.mzTab` file to PRIDE would complete the 8th `PASC` pair (bringing total evaluable pairs from `16` to `17`, or `16` after excluding `PASC8`). |

---

## Specific Questions for Authors / Reviewers

1. **Extreme keratin/epidermal/FBS dominance (`97.0%` median MS1):** Given that skin keratins (`93.2%` median), non-keratin epidermal desmosome proteins (`47.8%` median of non-keratin signal), and FBS carryover (`ALB`/`AHSG` in `33/33` runs) dominate the injected `10 µg` digest across every run, leaving `3.0%` median clean EV signal and `0/33` `CD63`/`CD81`, were procedural blank controls (culture medium + ExoQuick-TC without cells) injected, and how was `10 µg` EV protein loading verified free of keratin/FBS inflation?
2. **Across-subject statistical inference for STRING/Reactome networks:** Because the manuscript passed unthresholded `T1/T0 ≠ 1` protein lists (and pooled `PASC2–6` unions) into STRING/Reactome without across-subject differential testing — whereas batch-free paired `DiD` across the `16` complete pairs yields `0 / 37` proteins at `BH-FDR < 0.05` (`min q = 0.331` normalized, `0.406` raw) — should the pathway networks be framed strictly as exploratory, hypothesis-generating descriptive profiles rather than statistically validated PASC signatures?
3. **Single `514`-protein / `17.7×`-ALB outlier (`PASC1`):** Why does a single `PASC C2` run contain `514` proteins (`3.06×` its own `T0`), `17.7×` median `ALB`, and `100%` of the cohort's `C3` (`35` PSMs), `C4A` (`15` PSMs), `F13A1`, `MMP9`, `VWF`, `MPO`, `APOB`, and `CD9` detections? Could residual plasma/serum carryover or markedly higher clean EV yield in that single preparation account for the distinct `PASC1` coagulation/complement network?
4. **Corrupted PRIDE archive entry (`33 / 34` valid `.mzTab` files):** One `PASC C2` `.mzTab` entry in `PXD081034` currently resolves on EBI PRIDE as an empty directory returning `819 B` HTML; can the authors coordinate with PRIDE curators to re-deposit the missing file?

---

## Exact Numbers & Reproduction

### Archive, Batch & Contamination QC (`33 / 34` Valid `.mzTab` Files; Reproduced Live by [`reproduce.py`](reproduce.py))

| Metric | Observed Result | Forensic / QC Note |
|---|---|---|
| **PRIDE archive integrity** | `33 / 34` valid `.mzTab` files (`16` complete pairs + `1` unpaired `PASC T0`) | `1` `P1832` `PASC C2` entry returns HTTP `200`, `819 B` HTML directory index |
| **Acquisition date vs cohort (`Sec. 2.6`)** | `18/18` `NON_PASC` (`P1817`) on `2025-05-15`; `15/15` `PASC` (`P1832`) on `2025-05-28` | `100%` cohort-batch confounded (`13` days apart, Fisher `p = 9.64e-10`; disclosed Sec. 2.6) |
| **Skin keratins (`KRT*`) % of total MS1** | **Median `93.18%`** (mean `92.01%`, range `79.53%–96.45%`) | `NON_PASC` med `94.2%` vs `PASC` med `90.8%` (`T0 MWU p = 0.0037`, `C2 p = 0.0311`) |
| **Epidermal non-KRT % of non-KRT MS1** | **Median `47.76%`** (mean `43.04%`, range `13.05%–73.46%`) | `DSG1, DSC1, PKP1, DSP, JUP, FLG2, HRNR, CDSN, TGM1/3, CASP14, SPRR2D` |
| **FBS/Serum % of non-KRT MS1** | **Median `5.29%`** (mean `7.29%`, range `0.75%–46.99%`) | `ALB` & `AHSG` present in **`33 / 33` (`100%`)** of runs |
| **Combined skin + FBS/serum % of total MS1** | **Median `96.97%`** (mean `95.72%`, range `84.71%–99.00%`) | Leaves **`3.03%` median (`1.00%–15.29%`)** clean EV proteome |
| **Core ExoCarta (`0–7`) paired `T0 → C2`** | `NON_PASC`: med `7 → 4` (`Δ = -2.33, p = 0.0037`); `PASC`: med `4 → 2` (`Δ = -2.29, p = 0.0068`) | Identical `T0→C2` drop in both cohorts; `2/33` `PASC C2` runs have `0/7`; `CD63/CD81 = 0/33`, `CD9 = 1/33` |
| **Single `514`-protein `PASC C2` outlier** | `514` total (`486` non-KRT, `384` quant; `3.06×` own `T0`; `ALB = 17.7×` median) | Sole source (`1/33`) of `F13A1, MMP9, VWF, C3` (`35` PSMs/`10` pep), `C4A` (`15` PSMs/`8` pep), `MPO, APOB, CD9` |
| **SARS-CoV-2 viral proteins** | **`0 / 33` runs** | `0` viral peptide or protein detections |

### Proteome-Wide `BH-FDR` Scan (`924` Unique Quantified Non-Keratin Proteins)

| Contrast | Normalization / Subset | Tested (`≥ 3`/arm) | Nominal `p < 0.05` | **`BH-FDR < 0.05`** | Minimum `q` | Top Protein(s) |
|---|---|---:|---:|---:|---:|---|
| `T0` `PASC vs NON_PASC` *(batch-confounded)* | `nonkrt_norm` | `69` | `9` | `1` | `0.0404` | `DSG1` (`-1.12, p = 5.86e-4, q = 0.0404`), `ALB` (`+1.55, p = 0.0066`) |
| `C2` `PASC vs NON_PASC` *(batch-confounded)* | `nonkrt_norm` | `55` | `6` | `0` | `0.1622` | — |
| Paired `Δ(C2 − T0)` within `PASC` (`n = 7` pairs) | `nonkrt_norm` | `42` | `3` | `0` | `0.0755` | — |
| Paired `Δ(C2 − T0)` within `NON_PASC` (`n = 9` pairs) | `nonkrt_norm` | `57` | `11` | `0` | `0.0554` | — |
| **PRIMARY Batch-Free Paired `DiD` (`7 vs 9` pairs)** | **`nonkrt_norm`** | **`37`** | **`3`** | **`0`** | **`0.3306`** | `ALB` (`-1.95, p = 0.0089`), `SLK` (`-1.52, 0.0465`), `SPRR2D` (`-1.65, 0.0481`) |
| Batch-Free Paired `DiD` (`7 vs 9` pairs) | `raw_log2` | `37` | `1` | **`0`** | `0.4055` | `SLK` (`p = 0.0241, q = 0.4055`) |
| `DiD` excl. lowest-depth `0/7`-ExoCore (`6 vs 9`) | `nonkrt_norm` | `34` | `2` | **`0`** | `0.3381` | `ALB`, `SLK` |
| `DiD` excl. both `0/7`-ExoCore (`5 vs 9`) | `nonkrt_norm` | `33` | `2` | **`0`** | `0.6400` | `SLK`, `ALB` |
| `DiD` excl. `514`-prot outlier alone (`6 vs 9`) | `nonkrt_norm` | `27` | `1` | **`0`** | `0.4210` | — |
| `DiD` excl. lowest `0/7`-ExoCore + outlier (`5 vs 9`) | `nonkrt_norm` | `24` | `2` | **`0`** | `0.4476` | `ALB`, `SLK` |

### Run

```bash
python pxd081034-charm-pbmc-ev-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
