# Seo, Choi et al. (2025, *Nature Communications*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every primary figure below is recomputed live by `reproduce.py` from Springer Nature `41467_2025_65597_MOESM4_ESM.xlsx`, `PMC12658107` JATS XML, and reviewed human UniProt annotations (`DOI: 10.1038/s41467-025-65597-z`). Separate checks of the Peer Review PDF (`MOESM2_ESM.pdf`) and Reporting Summary (`MOESM3_ESM.pdf`) are explicitly marked below. Zero raw participant or sample IDs, zero individual min–max ranges, and zero `< 5` demographic counts or invertible small-cell rates are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12658107`) discloses or claims | Independent verification on public files | Assessment |
|---|---|---|---|
| Study design & open materials | Covariate-matched exploration subsample, external validation cohort, open `MOESM4` summary workbook & `MOESM2` peer review; Limitations note cross-sectional design, uneven demographics, and cohort timing gaps | Confirmed verbatim | Transparent summary release enables exact re-verification |
| Olink 43 downregulated "neurodegeneration" DEPs | Interpreted as synaptic/neurodegenerative biomarkers in `Cog-PASC` serum (`MOESM3` mentions *"Serum and plasma"*) | `0 / 42` UniProt-mapped down-DEPs carry a signal peptide vs `47.3%` background (`p = 2.36e-12`); `38 / 42` (`90.5%`, `39 / 43` with `BOLA2_BOLA2B`) strictly intracellular (`OR = 13.88, p = 2.85e-11`); `12 / 44` canonical RBC/heme (`OR = 95.62, p = 4.16e-17`); `10 / 11` independent out-of-list RBC/heme proteins also shift downward | Broad intracellular & RBC/heme depletion in `Cog-PASC`; exact cause not recorded without sample-level QC |
| Matched exploration cohort (`Table 4`, `n = 82`) | Covariate-matched `Cog-PASC (28)`, `Other-PASC (27)`, `NS-PASC (27)` | `0 / 39` MRI metrics differ between `Cog-PASC` and `NS-PASC` even nominally; `0 / 39` pass all-39 BH-FDR (`min q = 0.4030`) or within-domain BH-FDR (`min q = 0.1705`); `0 / 4` Simoa biomarkers differ (`Supp. Fig. 4`) | Null MRI & Simoa after covariate matching (`MDE80 = 0.77–1.23 SD` nominal) |
| Validation cohort (`Tables 5–6`, `n = 109`) | Unmatched external validation (`Cog-PASC n = 16`, `Other-PASC n = 47`, `NS-PASC n = 46`); `Table 6` prints `"FDR-adjusted P*"` | `+20.5 yr` age gap (`64.5` vs `44.0 yr`), `-4.0 yr` education gap (`12.0` vs `16.0 yr`), `34.9 pp` sex swing, higher unadjusted diabetes rate (`p = 0.047`); `5 / 5` `Table 6` `"FDR-adjusted P*"` values equal `MOESM4` uncorrected ANCOVA omnibus `p`-values verbatim | Unmatched confounding plus mislabeled uncorrected omnibus `p`-values |
| LASSO `AUC = 0.889` classifier | Fits LASSO on 54 pre-selected DEPs (`CASQ2`, `ARHGAP1`, `TREM2`) | `0` mentions of cross-validation in `PMC12658107` (and `0` in separate check of 130 KB `MOESM2_ESM.pdf`) | Double in-sample selection and evaluation leakage |
| Published table & source-data corruptions | Published Tables 3–6 and `MOESM4` (`figures1-4`) | `Table 4` copies `8 / 8` regional `Cog-PASC` volumes from `Table 2` `NS-PASC`; `Table 4` `RD` duplicates `FA`; `Tables 3 & 5` WHO Score 1 + Score 3 sum `> 180%`; `Table 6` blank Cingulate cell; `MOESM4` Row 20 contradiction | Multiple verbatim editorial/copy-paste errors |

## 2. Olink 4-Comparison Directional Skew & UniProt Localization Tests

| Olink comparison (`MOESM4_ESM.xlsx`) | Assays (`Unique`) | `q < 0.05` (`|log2FC| > 0.5`) | All assays negative (`Median log2FC`) | `p < 0.05` negative | `p < 0.01` negative |
|---|---:|---:|---:|---:|---:|
| `Cog-PASC vs NS-PASC` (`figure3-b`) | 2,878 (2,860) | 49 (44: 43 down, 1 up `CASQ2`) | 1,959 / 2,878 (68.1%, `-0.066`) | 549 / 582 (94.3%) | **260 / 264 (98.5%)** |
| `Cog-PASC vs Other-PASC` (`figure3-c`) | 2,880 (2,862) | 0 (0) | 2,045 / 2,880 (71.0%, `-0.092`) | 470 / 489 (96.1%) | **117 / 117 (100.0%)** |
| `PASC vs NS-PASC` (`supple fig5-a`) | 2,878 (2,860) | 0 (0) | 1,586 / 2,878 (55.1%, `-0.010`) | 102 / 181 (56.4%) | 26 / 42 (61.9%) |
| `Other-PASC vs NS-PASC` (`supple fig5-b`) | 2,878 (2,860) | 0 (0) | 1,033 / 2,878 (35.9%, `+0.036`) | 45 / 155 (29.0%) | 13 / 35 (37.1%) |

All 43 downregulated DEPs from `Cog-PASC vs NS-PASC` also shift downward with `p < 0.05` in `Cog-PASC vs Other-PASC` (median `log2FC = -0.673`), and genome-wide `log2FC` vectors correlate `r = 0.802`, whereas `Other-PASC vs NS-PASC` shows `0 / 43` at `p < 0.05` (`min p = 0.0799`, `r = 0.099`).

### 2.1 Objective UniProt Human Reviewed Enrichment (`2,845 / 2,860` Mapped)

| Annotation category (`42 / 43` down-DEPs mapped; unmapped `BOLA2_BOLA2B`) | In 43 Down-DEPs | In 2,845 Olink background | Odds ratio | Two-sided Fisher `p` |
|---|---:|---:|---:|---:|
| UniProt Signal Peptide | **0 / 42 (0.0%)** | 1,345 / 2,845 (47.3%) | **0.00** | **`2.36e-12`** |
| UniProt Subcellular = Secreted | 1 / 42 (2.4%, `MIF`) | 889 / 2,845 (31.2%) | 0.05 | `4.74e-06` |
| Secreted OR Signal Peptide | 1 / 42 (2.4%) | 1,432 / 2,845 (50.3%) | 0.02 | `5.86e-12` |
| Transmembrane Domain | **0 / 42 (0.0%)** | 773 / 2,845 (27.2%) | **0.00** | `1.92e-06` |
| **Strictly Intracellular** (no Signal, no Secreted, no TM) | **38 / 42 (90.5%)** | 1,177 / 2,845 (41.4%) | **13.88** | **`2.85e-11`** |
| Canonical RBC/heme panel (23 genes in 2,860 Olink bg) | **12 / 44 DEPs (27.3%)** | 23 / 2,860 (0.80%) | **95.62** | **`4.16e-17`** |

Independent out-of-list check: among the **11 remaining** canonical RBC/heme proteins in the Olink background outside the 44 DEPs (`AHSP`, `PKLR`, `PRDX2`, `CAT`, `UROS`, `SLC4A1`, `HMOX2`, `HBZ`, `HMOX1`, `CPOX`, `GSR`), **10 of 11** shift negatively in `Cog-PASC vs NS-PASC` (6 at `p < 0.05`: `AHSP`, `PKLR`, `PRDX2`, `CAT`, `UROS`, `SLC4A1`) and **10 of 11** shift negatively in `Cog-PASC vs Other-PASC` (only macrophage `HMOX1` is positive).

## 3. Matched (`Table 4`) vs. Validation (`Table 6`) MRI BH-FDR & `MDE80` Power

| MRI table (`PMC12658107`) | Metrics (`N`) | Printed `p < 0.05` | All-39 BH-FDR `q < 0.05` (`min q`) | Within-domain BH-FDR `q < 0.05` (`min q`) | Notes |
|---|---:|---:|---:|---:|---|
| **Table 4** (Matched, `n = 82`) | 39 | 3 (`a,b`, `a,b`, `a`) | **0 / 39** (`0.4030`) | **0 / 39** (`0.1705`) | `0 / 39` `Cog-PASC vs NS-PASC` pairwise hits (`a = Cog vs Other`, `b = Other vs NS`) |
| **Table 6** (Validation, `n = 109`) | 39 | 18 | 11 / 39 (`0.0080`) | 13 / 39 (`0.0010`) | `5 / 5` printed `"FDR-adjusted P*"` (`0.031, 0.004, 0.045, 0.020, 0.047`) equal `MOESM4` raw ANCOVA omnibus `p` |

Exact two-sample `MDE80` (80% power, Cohen's `d`): Matched Thickness/Volume `Cog(28) vs NS(27)` = **0.77 SD** (`alpha = 0.05`) / **1.15 SD** (`Bonf-39`); Matched DTI `Cog(24) vs NS(21)` = **0.86 SD** / **1.29 SD**; Matched QSM `Cog(12) vs NS(11)` = **1.23 SD** / **1.94 SD**; Validation Thickness/Volume `Cog(16) vs NS(46)` = **0.83 SD** / **1.23 SD**; Validation QSM `Cog(14) vs NS(25)` = **0.96 SD** / **1.46 SD**.

## 4. Verbatim Table & Source-Data Discrepancy Checklist

1. **Table 4 `Cog-PASC` regional volumes (`8 / 8` copied from `Table 2` `NS-PASC`):** Every regional volume row under `Table 4` `Cog-PASC (n = 28)` (`Frontal`, `Cingulate`, `Temporal`, `Parietal`, `Occipital`, `Insular`, `Subcortical gray matter`, `Cerebellar cortex`) is character-for-character identical to `Table 2` `NS-PASC (n = 74)` (e.g., `Frontal cortex`: `149.0210 [141.7930–159.4625]`).
2. **Table 4 `Radial Diffusivity` duplicates `Fraction Anisotropy`:** Identical medians, IQRs, and `p = 0.197` across all four columns.
3. **Tables 3 & 5 WHO Ordinal Scale row shift (+ Table 5 treatment column shift):** Vaccination rows shifted downward into `WHO Ordinal Scale`, causing mutually exclusive `Score 1` and `Score 3` percentages to sum above 180% in every arm of both tables; in `Table 5`, `Treatment for COVID-19` percentages also shift one column rightward.
4. **Table 6 blank cell & `MOESM4` Row 20:** `Table 6` `Other-PASC` `Cingulate cortex` paramagnetic susceptibility is blank; `MOESM4` (`figures1-4`) Row 20 prints `"ALPS Index p=0.020; Cog-PASC vs Other-PASC, adjusted-p<0.001 (exact p=0.0200111)"`, and Rows 27–28 permute validation arm sizes (`NS-PASC n = 16, Other-PASC n = 46, Cog-PASC n = 47`).
5. **Separate check (not run by `reproduce.py`):** Text extraction of `MOESM2_ESM.pdf` (Peer Review, 130 KB) and `MOESM3_ESM.pdf` (Reporting Summary) confirmed 0 mentions of cross-validation, hemolysis, erythrocyte, or red blood cells, and noted `MOESM3`'s `"Serum and plasma"` wording alongside Methods' CSF biobanking citation (Teunissen et al. 2009).
