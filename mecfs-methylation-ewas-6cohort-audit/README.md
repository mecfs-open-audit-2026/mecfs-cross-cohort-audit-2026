# Multi-Cohort Human ME/CFS `450K`/`EPIC` DNA Methylation Audit — Overlap Forensics, Leukocyte Confounding, Epigenetic Clocks & Cross-Cohort EWAS Meta-Analysis

> **Research use only — not clinical advice.** This repository audits statistical, technical, and reproducibility properties of published human datasets; it does not diagnose, treat, or provide medical guidance for any individual.

- **Scope:** All `6` open human ME/CFS Illumina `450K`/`EPIC` DNA methylation cohorts deposited on NCBI GEO (`333` deposited arrays across `6` studies):
  1. **de Vega WC, Vernon SD, McGowan PO** (*PLoS ONE* 2014;9(8):e104757 | PMID `25111603` | [`PMC4128721`](https://pmc.ncbi.nlm.nih.gov/articles/PMC4128721/) | [`GSE59489`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59489), `450K`, PBMC, `N = 24`: `12` ME/CFS, `12` HC)
  2. **de Vega WC, Herrera S, Vernon SD, McGowan PO** (*BMC Medical Genomics* 2017;10:11 | PMID `28231836` | [`PMC5324230`](https://pmc.ncbi.nlm.nih.gov/articles/PMC5324230/) | [`GSE93266`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93266), `450K`, PBMC, `N = 75` GEO arrays / `74` paper subjects: `49` ME/CFS, `26` GEO / `25` paper HC)
  3. **de Vega WC, Erdman L, Vernon SD, Goldenberg A, McGowan PO** (*Epigenomics* 2018;10(5):539–557 | PMID `29692205` | DOI [`10.2217/epi-2017-0150`](https://doi.org/10.2217/epi-2017-0150) | [`GSE102504`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102504), `450K`, PBMC, `N = 25`: `25` ME/CFS, `0` HC — case-only subtyping supplement)
  4. **Trivedi MS, Oltra E, Sarria L, Rose N, Beljanski V, Fletcher MA, Klimas NG, Nathanson L** (*PLoS ONE* 2018;13(7):e0201066 | PMID `30036399` | [`PMC6056050`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6056050/) | [`GSE111183`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111183), `EPIC`, PBMC, `N = 25`: `13` ME/CFS, `12` HC)
  5. **Herrera S, de Vega WC, Ashbrook D, Vernon SD, McGowan PO** (*Epigenetics* 2018;13(12):1174–1190 | PMID `30516085` | [`PMC6986787`](https://pmc.ncbi.nlm.nih.gov/articles/PMC6986787/) | bioRxiv [`10.1101/237958`](https://doi.org/10.1101/237958) | [`GSE156792`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156792), `450K`, FACS-purified `CD3+` T-cells, `N = 109`: `61` ME/CFS, `48` HC)
  6. **Chalder L, Elremaly W, Li D, Fang Y, …, Moreau A** (*Journal of Translational Medicine* 2026;24(1):752 | PMID `42010606` | [`PMC13251012`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13251012/) | [`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255), `EPIC`, Saliva, `N = 75`: `54` ME/CFS, `21` HC) — *strictly complementary to [`chalder-2026-ptprn2`](../chalder-2026-ptprn2/README.md), which separately audits the raw `.idat.gz` scanner intensities vs. released matrix at `PTPRN2 (cg19803194)`.*
- **Public Upstream Data (Auto-Downloaded Live, `~105–110 s` cold / `~90 s` cached, `0 B` stderr):** All `6` NCBI GEO matrices, Illumina `GPL13534`/`GPL21145` manifests, published `biolearn` clock & Houseman deconvolution reference weights, and Chalder et al. Table S3 saliva cell fractions. Zero raw participant identifiers or GEO sample IDs are printed.
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (standalone live run, `OMP_NUM_THREADS=1`, zero hardcoded numbers).

---

## Plain-English Summary

Over the past decade, six public Illumina microarray studies (`333` total arrays) have reported thousands to tens of thousands of DNA methylation differences in blood or saliva from people with ME/CFS — and several secondary meta-analyses and machine-learning papers have pooled those GEO datasets together as if they were independent cohorts. When we audit all six published papers verbatim alongside their public GEO data from scratch, four clean, reproducible conclusions emerge:

1. **Undisclosed participant overlap across GEO cohorts:** Direct-CpG-SNP genetic fingerprinting (`183–265` trimodal polymorphic probes) shows that **`24/24` (`100%`)** of the 2014 PBMC cohort (`GSE59489`) is nested inside the 2017 PBMC cohort (`GSE93266`); `GSE93266` contains **`1`** unannounced internal technical control replicate on GEO (`75` arrays for `74` people); `GSE102504` deposits **`25` cases and `0` controls** (a case-only subtyping supplement sharing `4` cases with `GSE93266` to total `49 + 25 - 4 = 70` cases); **`5`** donors in the 2018 `CD3+` T-cell study (`GSE156792`) are the exact same individuals previously profiled in `GSE93266` PBMC (`3` also in `GSE59489`); and **`1`** ME/CFS patient in the independent 2018 Miami/NSU cohort (`GSE111183`) is genetically identical to a SolveCFS patient in `GSE93266` (`r = 0.903`, `0` opposite homozygotes across `183` direct-CpG-SNP loci — consistent with the Miami clinic serving as a SolveCFS Biobank site). Removing all overlapping and duplicate arrays leaves **`275` strictly unique case–control humans (`173` ME/CFS, `102` controls; `200` blood + `75` saliva)**.
2. **Severe leukocyte-composition confounding explains legacy PBMC EWAS hits:** In `GSE59489` and `GSE93266` (whose blood tubes were shipped overnight at ambient temperature before Ficoll separation), Houseman deconvolution reveals **`53.1%` and `42.7%` neutrophil contamination in healthy-control "PBMCs"** versus **`18.7%` (`P = 3.47e-4`) and `21.0%` (`P = 1.73e-4`) in ME/CFS** — explaining **`96.9%` and `92.5%` of `PC1`**. All **`10/10`** headline Table 2 probes in de Vega 2017 and **`3/3`** pyrosequencing-validated probes in de Vega 2014 (`LY86`, `HIPK3`, `LCN2`) correlate **`|r| = 0.904–0.989`** with neutrophil fraction and collapse completely to null (**`P = 0.160–0.845`**) after regression adjustment for cell composition. Genome-wide, adding standard `M1` covariates (cell proportions + sex + age + `AHRR` smoking) collapses `GSE93266` from **`53,242` false `FDR < 0.05` hits ($\lambda = 3.013$) to `0` ($\lambda = 0.901$)** and collapses `GSE111183` from **`89,569` hits ($\lambda = 3.891$) to `0` ($\lambda = 0.857$; also `18,224 -> 0`, $\lambda = 0.979$ after cross-array quantile normalization)**.
3. **Zero replicated genome-wide EWAS hits and null HPA-axis / `PTPRN2` blood replication:** Across `439,592` shared autosomal CpGs in strictly unique Blood-3 (`N = 200`, $\lambda_{\text{FE}} = 1.002$), **`0` CpGs** survive Fixed-Effects `FDR < 0.05`, Random-Effects `FDR < 0.05`, Bonferroni `P < 1e-7`, or $\ge 3$-cohort replicated `FDR < 0.05` (All-4 `N = 275`, `368,197` CpGs: `0` RE `FDR < 0.05`, `0` Bonferroni `P < 1e-7`, `6` heterogeneous FE `FDR < 0.05` probes including `2` with $\ge 3$ cohorts $P < 0.05$ that all fail RE and Bonferroni). Targeted HPA-axis panels show **`0/41` `NR3C1`** and **`0/32` `FKBP5`** multi-cohort replicated FDR hits (All-4 `0/35` & `0/27`). Chalder/Moreau 2026's saliva `PTPRN2 cg19803194` overlaps a `9 bp` common SNP (`rs4909073`, MAF `6.0%`) plus `1–2 bp` SNPs despite SNP-filtering claims, sits on **`11/14` monoculture EPIC slides ($\chi^2\ P = 5.55 \times 10^{-7}$)**, and is dead null in independent ME/CFS blood (`Δβ = -0.0007`, `P = 0.835`; `PHB2` `0/19` FDR).
4. **`0 / 5` epigenetic aging clocks show accelerated aging in ME/CFS:** Across all `4` deduplicated cohorts, chronological-age-free **`DunedinPACE`** is dead null (**`+0.0025 ± 0.0126 yr/yr`, `P = 0.843`, `I² = 0.4%`** at `N = 275`; `+0.0027`, `P = 0.827` at `N = 278`), intrinsic morbidity-clock divergence **`PhenoAge − Horvath`** is null (**`-1.00 ± 0.64 yr`, `P = 0.120`**), and all `4` direct chronological-age-adjusted clocks in `GSE327255` (`Horvath 2013`, `Hannum 2013`, `PhenoAge 2018`, `Zhang 2019 EN`; calibration `r = 0.704–0.762`) are null (`P = 0.316–0.987`).

*Scope caveat:* Strictly unique `N = 200` (blood) and `N = 275` (blood + saliva) rule out large unadjusted EWAS signatures and accelerated aging above `MDE80` (`0.035 yr/yr` `DunedinPACE`, `1.81 yr` `PhenoAge − Horvath`), but cannot exclude modest locus-specific, cell-subset-specific, or non-blood tissue (e.g., CNS/muscle) methylation effects.

---

## What Authors Already Disclosed vs. What Is Newly Verified

| Cohort (Paper) | What Authors Already Disclosed (Verbatim / Section) | What Is Genuinely Undisclosed or Newly Verified |
|---|---|---|
| **`GSE59489`** (`de Vega 2014`, *PLoS ONE*) | Explicitly disclosed overnight ambient-temperature shipping before Ficoll separation (*Methods: Blood collection and PBMC isolation*); qualitatively noted mixed PBMCs (*"do not rule out the possibility of differential contributions of epigenetic variation of specific subtypes of immune cells within our mixed PBMC cell population"*, *Discussion*); did not claim cell-composition adjustment. | Quantifies severe control neutrophil contamination (`53.1%` HC vs `18.7%` ME/CFS, `P = 3.47e-4`; cells explain `96.9%` of `PC1`); shows `3/3` pyrosequencing probes (`LY86`, `HIPK3`, `LCN2`) have `|r_Neu| = 0.926–0.989` and collapse to `P = 0.266–0.622`; proves `24/24` (`100%`) subjects were re-included in `GSE93266`. |
| **`GSE93266`** (`de Vega 2017`, *BMC Med Genomics*) | Explicitly noted recruitment from the same `231`-volunteer SolveCFS pool & overnight shipping (*Methods*); reported `N = 74` (`49` ME/CFS, `25` HC, *Table 1*); explicitly stated `FKBP5` was **not** among their hits (*Discussion: Dexamethasone response subgroups*); stated in *Methods* they *"corrected the beta-values for batch effects using the ComBat algorithm [26], and included age, Body Mass Index (BMI), and estimated cell compositions as covariates [27]. Differentially methylated sites were identified using the Wilcoxon-rank sum test."* | (1) Undisclosed `24/24` (`100%`) nesting of `GSE59489`; (2) `1` unannounced internal technical control replicate uploaded to GEO (`75` arrays vs `74` people, `r = 0.994`) + `3` 1st-degree relative pairs; (3) `42.7%` vs `21.0%` control neutrophil contamination (`P = 1.73e-4`); (4) All **`10/10` Table 2 headline probes** match unadjusted raw beta means, correlate **`|r_Neu| = 0.904–0.986`**, and collapse to **`P = 0.160–0.845`** under actual regression cell control (`53,242 -> 0` FDR hits). |
| **`GSE102504`** (`de Vega 2018`, *Epigenomics*) | Explicitly designed as a **case-only** subtyping study of `70` women with ME/CFS (no healthy controls claimed in the paper itself). | GEO deposits `25` ME/CFS cases (`0` controls) supplementing `GSE93266`'s `49` cases with `4` undocumented overlapping arrays (`49 + 25 - 4 = 70`), plus `22.4%` mean neutrophil contamination — creating a major pooling trap for third-party case–control classifiers/meta-analyses that combine GEO series blindly. |
| **`GSE111183`** (`Trivedi 2018`, *PLoS ONE*) | Explicitly reported ELISA global `5-mC`/`5-hmC` showed no group difference (*Results 3.2*); GEO `Sample_data_processing` notes the deposited matrix contains *"non-normalized average beta values"*; *Methods 2.3* ran `RnBeads BMIQ` + `limma` without claiming cell-type, age, or batch covariates. | Despite clean Ficoll PBMC (`0.0%` vs `0.1%` Neu), unadjusted `89,569` FDR hits (`λ = 3.891`) collapse to **`0`** (`λ = 0.857`) under `M1` — and STILL collapse **`18,224 -> 0` (`λ = 0.979`)** after full cross-array quantile normalization. Also uncovers **`1` undisclosed cross-institution identical ME/CFS donor** shared with `GSE93266` (`r = 0.903`, `0` opposite homozygotes across `183` direct-CpG-SNP probes). |
| **`GSE156792`** (`Herrera 2018`, *Epigenetics*) | **Explicitly disclosed `27` males** (`46 F / 15 M` cases, `36 F / 12 M` controls, 3:1 ratio, *Methods: Study population*); **explicitly reported `0` FDR-significant CpGs** (*"None of these differentially methylated loci were significant after FDR corrections"*, *Results*); **explicitly disclosed excluding `10` QC/IBD>0.1875/ancestry subjects** from paper analyses (*Methods*). | (1) Undisclosed **`5` cross-tissue identical donors** shared with `GSE93266` PBMC (`2` ME/CFS, `3` HC, `r = 0.953–0.980`, `5/5` status concordant; `3` also in `GSE59489`), despite comparing overlapping genes with de Vega 2017; (2) GEO deposited all `109` unfiltered arrays without `sex`, `age`, or the `10`-sample IBD/QC exclusion flag (so raw GEO pulls include `2` within-cohort identical/MZ pairs `r = 0.989–0.995`, `6` 1st-degree relative pairs, and `27` unannotated males matching `46F/15M` & `36F/12M` exactly). |
| **`GSE327255`** (`Chalder / Moreau 2026`, *J Transl Med*) | Explicitly reported ChAMP BMIQ, empirical Bayes slide batch removal, EpiDISH Table S3 cell covariates, BACON, and exploratory cross-sectional pilot limitations; *Methods* explicitly claimed *"probes residing on single-nucleotide polymorphism (SNP) sites or chromosomes X and Y"* were removed. *(Raw IDAT vs. released matrix `-21.52 pp` shift and `3/14` mixed-slide count are already audited in [`chalder-2026-ptprn2`](../chalder-2026-ptprn2/README.md).)* | Complementary additions (zero duplication): (1) **`0` cross-cohort donor overlaps** with the primary blood cohorts (`71–113` shared autosomal polymorphic probes, `0` pairs `r ≥ 0.85`); (2) cross-cohort slide $\chi^2$ quantification (`11/14` monoculture EPIC slides, $\chi^2\ P = 5.55 \times 10^{-7}$, undisclosed in text); (3) `cg19803194` sits `9 bp` from common SNP `rs4909073` (MAF `6.0%`) plus `1–2 bp` SNPs despite SNP-removal claim; (4) dead null in independent ME/CFS Blood-3 (`Δβ = -0.0007`, `P = 0.835`; `PHB2` `0/19` FDR); (5) `0/4` ChronAge-adjusted epigenetic clocks accelerated (`P = 0.316–0.987`). |

---

## Specific Questions for Authors / Reviewers

1. **Cell-proportion adjustment in `de Vega 2017` (`GSE93266`):** *Methods* states that estimated cell compositions were included as covariates in `ComBat` prior to a Wilcoxon rank-sum test — yet passing biological covariates into `ComBat(mod=...)` preserves rather than removes their effects. Given that all `10/10` Table 2 probes match raw unadjusted beta means, correlate `|r_Neu| = 0.904–0.986` with Houseman neutrophil fraction, and attenuate to `P = 0.160–0.845` under direct regression adjustment, could the authors clarify whether cell proportions were ever regressed out of the differential test?
2. **GEO cross-cohort provenance & QC flags (`GSE59489`, `GSE93266`, `GSE102504`, `GSE156792`, `GSE111183`):** Could GEO series records be annotated with (a) the `24/24` nesting of `GSE59489` inside `GSE93266`, `4/25` overlap of `GSE102504` with `GSE93266`, `1` internal control replicate in `GSE93266`, `5` cross-tissue overlaps between `GSE93266` and `GSE156792`, and `1` cross-institution overlap between `GSE93266` and `GSE111183`, and (b) sample-level `sex`, `age`, and the `10`-subject IBD/QC exclusion flag in `GSE156792`, to prevent downstream meta-analyses and ML classifiers from silently double-counting participants?
3. **Leukocyte-adjusted robustness in `Trivedi 2018` (`GSE111183`):** Given that `89,569` unadjusted FDR hits (`18,224` after cross-array quantile normalization) collapse to `0` (`λ = 0.857` raw / `0.979` quantile-normalized) once PBMC leukocyte proportions, epigenetic age, and smoking proxy are included, do any genome-wide DMS or DMPs survive cell-composition adjustment on the original BMIQ-normalized IDATs?
4. **Probe-SNP filtering in `Chalder et al. 2026` (`GSE327255`):** Why did `PTPRN2 cg19803194` — annotated in `GPL21145` with `rs4909073` (`9 bp`, MAF `6.0%`), `rs187079253` (`2 bp`), and `rs552926720` (`1 bp`) — remain after ChAMP SNP-probe filtering, and does it replicate in any independent non-saliva or mixed-slide ME/CFS cohort?

---

## Exact Numbers & Live Reproduction (`reproduce.py`)

### 1. Forensic Cross-Cohort Genetic-Identity Overlap (`183–265` Trimodal Direct-CpG-SNP Probes)

| Cohort Pair | Trimodal Probes | Identical Pairs (`r ≥ 0.85`) | Correlation Range (`r_geno`) | Disease Status Concordance | 1st-Degree Relative Pairs (`0.45–0.85`) |
|---|---:|---:|---:|---:|---:|
| **`GSE59489` ↔ `GSE93266`** | `221` | **`25`** (`24/24` unique `GSE59489` subjects) | `0.976–0.986` | `25/25` (`100%`) | `5` |
| **`GSE93266` ↔ `GSE93266`** (within) | `265` | **`1`** (internal control replicate; GEO `75` vs paper `74`) | `0.994` | `1/1` | `3` |
| **`GSE93266` ↔ `GSE156792`** | `221` | **`5`** (cross-tissue PBMC ↔ `CD3+` T-cells) | `0.953–0.980` | `5/5` (`100%`) | `1` |
| **`GSE59489` ↔ `GSE156792`** | `191` | **`3`** (subset of the `5` above) | `0.949–0.965` | `3/3` (`100%`) | `1` |
| **`GSE93266` ↔ `GSE111183`** | `183` | **`1`** (cross-institution SolveCFS ↔ Miami/NSU; `0/183` opp. hom.) | `0.903` | `1/1` (`100%`) | `0` |
| **`GSE156792` ↔ `GSE156792`** (within) | `233` | **`2`** (identical-donor / MZ pairs in unfiltered GEO) | `0.989–0.995` | `2/2` | `6` |
| **`GSE111183` ↔ `GSE156792`** | `173` | **`0`** | — | — | `0` |
| **`GSE327255` ↔ Blood-3** (`GSE93266`/`111183`/`156792`) | `71–113` *(emp-tri)* | **`0`** (`GSE327255` SNP-filtered; checked on shared autosomal polymorphic probes) | — | — | — |

*Additional metadata checks reproduced live:* `GSE102504` contains `25` ME/CFS cases and `0` controls and overlaps `GSE93266` on `4/25` arrays (`49 + 25 - 4 = 70` cases matching de Vega 2018); `GSE156792` `chrX` hemimethylation recovers `46 F / 15 M` cases and `36 F / 12 M` controls (`27` males — exact match to Herrera 2018 text, omitted from GEO metadata).

### 2. Leukocyte Deconvolution (Neutrophil Contamination) & Sentrix Slide Confounding

| Cohort (Tissue) | `N` (Case/Ctrl) | Neutrophil % (Ctrl vs Case) | `P_Neu` | `PC1` Var% | `PC1` $R^2_{\text{cells}}$ | Sentrix Slides (Monoculture) | Slide $\chi^2\ P$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| **`GSE59489`** (PBMC) | `12 / 12` | **`53.1%` vs `18.7%`** | **`3.47e-4`** | `50.2%` | **`0.969`** | N/A | N/A |
| **`GSE93266`** (PBMC) | `49 / 26` | **`42.7%` vs `21.0%`** | **`1.73e-4`** | `40.0%` | **`0.925`** | `8` (`3` mono) | `4.06e-2` |
| **`GSE102504`** (PBMC) | `25 / 0` | `N/A` vs `22.4%` | N/A | `50.0%` | `0.943` | `5` (case-only) | N/A |
| **`GSE111183`** (PBMC) | `13 / 12` | `0.0%` vs `0.1%` | `0.337` | `41.2%` | `0.816` | N/A | N/A |
| **`GSE156792`** (`CD3+` T) | `61 / 48` | `0.4%` vs `0.6%` | `0.214` | `32.5%` | `0.486` | `10` (`2` mono) | `0.197` |
| **`GSE327255`** (Saliva) | `54 / 21` | `82.3%` vs `78.7%` | `0.341` | `60.1%` | `0.990` | **`14` (`11` mono)** | **`5.55e-7`** |

### 3. `de Vega 2017` Table 2 (`10/10`) & `de Vega 2014` Pyro (`3/3`) Collapse Under Houseman Adjustment (`GSE93266`, `N = 74` Unique)

All **`13 / 13`** published flagship probes have **`|r_Neu| = 0.904–0.989`** and **`13 / 13` collapse to `P = 0.160–0.845` (`|Δβ| ≤ 0.019`)** upon `M1` regression adjustment:
- `de Vega 2017` Table 2 (`10/10`): `TMEM63A cg26341831` (`r_Neu = +0.978`, `M0 -0.162, P = 2.24e-4` → `M1 -0.007, P = 0.819`), `LIME1 cg00446123` (`+0.929`, `P = 0.290`), `RUNX3 cg27058497` (`+0.956`, `P = 0.800`), `HHLA2 cg08817540` (`+0.917`, `P = 0.676`), `FYN cg17587997` (`+0.904`, `P = 0.803`), `cg00660167` (`-0.986`, `P = 0.301`), `EIF4G1 cg23189692` (`-0.975`, `P = 0.160`), `C19orf71 cg17344770` (`-0.968`, `P = 0.196`), `FAM133B cg07302959` (`-0.960`, `P = 0.439`), `MLLT1 cg06633438` (`-0.928`, `P = 0.845`).
- `de Vega 2014` pyrosequencing (`3/3`): `LY86 cg02212836` (`r_Neu = +0.926`, `P = 0.457`), `HIPK3 cg25600606` (`r_Neu = -0.989`, `P = 0.622`), `LCN2 cg14615559` (`r_Neu = -0.957`, `P = 0.266`).

### 4. Epigenetic Aging Clocks (`0 / 5` Accelerated in ME/CFS)

| Clock / Metric | Cohort Track | Adjusted Effect ± SE | `P` (`FE` / `RE`) | `I²` / Calibration |
|---|---|---:|---:|---:|
| **`Horvath 2013` EAA** | `GSE327255` (`N = 75`, Obs Age) | `+2.10 ± 2.08 yr` | `0.316` | `r = 0.710` (`P = 9.7e-13`) |
| **`Hannum 2013` EAA** | `GSE327255` (`N = 75`, Obs Age) | `+0.45 ± 1.86 yr` | `0.811` | `r = 0.704` (`P = 1.9e-12`) |
| **`PhenoAge 2018` EAA** | `GSE327255` (`N = 75`, Obs Age) | `-0.04 ± 2.56 yr` | `0.987` | `r = 0.711` (`P = 9.3e-13`) |
| **`Zhang 2019 EN` EAA** | `GSE327255` (`N = 75`, Obs Age) | `+0.72 ± 2.82 yr` | `0.800` | `r = 0.762` (`P = 2.0e-15`) |
| **`DunedinPACE`** (age-free) | All-4 Unique (`N = 275`: `173/102`) | **`+0.0025 ± 0.0126 yr/yr`** | **`0.843` / `0.845`** | `I² = 0.4%`, `MDE80 = 0.035` |
| **`DunedinPACE`** (age-free) | All-4 Dedup (`N = 278`: `175/103`) | `+0.0027 ± 0.0126 yr/yr` | `0.827` / `0.857` | `I² = 5.3%`, `MDE80 = 0.035` |
| **`PhenoAge − Horvath`** | All-4 Unique (`N = 275`) | **`-1.00 ± 0.64 yr`** | **`0.120` / `0.140`** | `I² = 17.3%`, `MDE80 = 1.81` |
| **`PhenoAge − Zhang`** | All-4 Unique (`N = 275`) | **`-0.02 ± 0.69 yr`** | **`0.980` / `0.749`** | `I² = 48.0%`, `MDE80 = 1.94` |

### 5. Genome-Wide `M0 → M1` EWAS Collapse, Meta-Analysis & Targeted Nulls

| Track | `N` (Case/Ctrl) | Autosomal CpGs | `M0` $\lambda_{\text{GC}}$ (`FDR < 0.05`) | `M1` $\lambda_{\text{GC}}$ (`FDR < 0.05`) | Notes |
|---|---:|---:|---:|---:|---|
| **`GSE93266`** (PBMC) | `49 / 26` (`49 / 25` uniq) | `470,870` | **`3.013` (`53,242`)** | **`0.901` (`0`)** (`N=74`: `0.878`, `0`) | 100% neutrophil-contamination collapse |
| **`GSE111183`** (PBMC) | `13 / 12` | `844,270` | **`3.891` (`89,569`)** | **`0.857` (`0`)** | Quantile-normalized: `2.752` (`18,224`) → **`0.979` (`0`)** |
| **`GSE156792`** (`CD3+` T) | `58 / 44` (unique) | `470,869` | `4.456` (`1`) | **`0.986` (`0`)** | Matches Herrera 2018's own `0` FDR report |
| **`GSE327255`** (Saliva) | `54 / 21` | `710,267` | `2.499` (`31`) | `1.338` (`3`) | `11/14` monoculture slides (see `chalder-2026-ptprn2`) |
| **`META Blood-3 M1`** | **`200` (`119 / 81`)** | **`439,592`** | — | **`λ_FE = 1.002`, `λ_RE = 0.839`** | **`0` FE `FDR < 0.05`, `0` RE `FDR < 0.05`, `0` Bonf `< 1e-7`, `0` ≥3-cohort `FDR`** |
| **`META All-4 M1`** | **`275` (`173 / 102`)** | **`368,197`** | — | **`λ_FE = 1.001`, `λ_RE = 0.847`** | **`0` RE `FDR < 0.05`, `0` Bonf `< 1e-7`** (`6` FE `FDR < 0.05`, `2` ≥3-cohort `P < 0.05`, all fail RE & Bonf) |

- **Targeted `NR3C1` / `FKBP5` HPA-axis:** `0/41` `NR3C1` and `0/32` `FKBP5` Blood-3 CpGs replicate across $\ge 2$ cohorts at panel `FDR < 0.05` (All-4: `0/35` `NR3C1` `min q = 0.879`, `0/27` `FKBP5` `min q = 0.185`); `GSE93266` unadjusted sentinels collapse (`NR3C1 cg19457823`: `-0.041, P = 1.94e-3` → `-0.012, P = 0.357`; `FKBP5 cg23416081`: `+0.096, P = 1.01e-3` → `-0.002, P = 0.355`).
- **Targeted `PTPRN2 (cg19803194)` & `PHB2`:** `cg19803194` overlaps `rs4909073` (`9 bp`, MAF `6.0%`), `rs187079253` (`2 bp`), and `rs552926720` (`1 bp`), and is null in independent Blood-3 (`Δβ = -0.0007`, `P_FE = 0.835`); `PHB2` is `0/19` panel `FDR < 0.05` (`min q = 0.791`).

### Run

```bash
python mecfs-methylation-ewas-6cohort-audit/reproduce.py
# Optional: reuse downloaded GEO & reference files across runs:
python mecfs-methylation-ewas-6cohort-audit/reproduce.py --cache-dir /path/to/cache
```
