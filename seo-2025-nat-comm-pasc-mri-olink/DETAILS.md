# Seo, Choi et al. (2025, *Nature Communications*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every primary figure below is recomputed live by `reproduce.py` from Springer Nature `41467_2025_65597_MOESM4_ESM.xlsx`, `PMC12658107` JATS XML, and reviewed human UniProt annotations (`DOI: 10.1038/s41467-025-65597-z`). Separate checks of the Peer Review PDF (`MOESM2_ESM.pdf`) and Reporting Summary (`MOESM3_ESM.pdf`) are explicitly noted below. Zero raw participant or sample IDs, zero individual min–max ranges, and zero `< 5` demographic counts or invertible small-cell rates are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12658107`) discloses or claims | Independent verification on public files | Assessment |
|---|---|---|---|
| Study design, preliminary framing & disclosures | Calls the study *"a preliminary report from the exploration cohort"*; notes *"No significant differences were observed in other blood biomarkers across groups"* and *"No significant protein expression differences were observed between the Cog-PASC and Other-PASC groups"*; adjusts Validation for age, sex, and education (*"results should be interpreted with caution"*); releases `MOESM4` & `MOESM2` openly | Confirmed verbatim | Fair credit for transparent framing, covariate adjustments, and open summary tables |
| Olink 43 downregulated "neurodegeneration" DEPs | Interpreted as synaptic/neurodegenerative biomarkers in `Cog-PASC` serum (`MOESM3` mentions *"Serum and plasma"*) | Across all tested proteins*, red-cell class shifts as a whole (median `t = -3.12`*, all 32 lower*), other intracellular `-1.19`*, secreted `-0.16`*; `0 / 42` mapped down-DEPs carry a signal peptide vs **`28.8%`*** variability-matched (`47.3%` overall, `48.0%`* non-hits); requiring location annotation gives **`74.4%` vs `36.6%`*** intracellular (`90.5%` vs `41.4%` counting unannotated as intracellular); RBC panel `OR = 54`* pre-specified (`95.6` curated `RBC_STRICT`, `8`* database-only); `10 / 11` further RBC proteins also lower (same samples, not independent); `Cog vs Other` shares same `Cog` samples (not independent replication) | Class-wide shift consistent with a blood-cell or sample-handling component; not tested by the paper; no validation proteomics |
| Matched exploration cohort (`Table 4`, `n = 82`) | Covariate-matched `Cog-PASC (28)`, `Other-PASC (27)`, `NS-PASC (27)` (*"no significant PASC"*) | No `Cog-PASC vs NS-PASC` difference marked in Table 4 (3 nominal `Cog-PASC vs Other-PASC` rows); none below 0.05 after a further BH pass over printed values (`min q = 0.4030` all-39, `0.1705` within-domain); `0 / 4` Simoa biomarkers differ | No `Cog vs NS` MRI or Simoa difference marked (`MDE80 = 0.77–1.23 SD` nominal) |
| Validation cohort (`Tables 5–6`, `n = 109`) | External validation (`Cog-PASC n = 16`, `Other-PASC n = 47`, `NS-PASC n = 46`); unmatched on recruitment but states *"these variables were adjusted for in subsequent analyses"* (age, sex, education; source-data workbook confirms*); Table 6 header reads `"Adjusted P*"` (footnote: FDR-adjusted tests adjusted for age, sex, education) | `+20.5 yr` age gap (`64.5` vs `44.0 yr`), `-4.0 yr` education gap (`12.0` vs `16.0 yr`), `34.9 pp` sex swing, higher unadjusted/undiscussed diabetes rate (`p = 0.047`); five Table 6 p-values (`0.031, 0.004, 0.045, 0.020, 0.047`) also appear in `MOESM4` Source Data text | Adjusted for age, sex, education (not diabetes); which Table 6 p-values are FDR-adjusted is unclear |
| LASSO `AUC = 0.889` classifier | Fits LASSO on 54 pre-selected DEPs (`CASQ2`, `ARHGAP1`, `TREM2`) | `0` mentions of cross-validation in `PMC12658107` (and `0` in separate check of `MOESM2_ESM.pdf`) | No validation scheme is described for the 0.889 model |
| Printed table & source-data discrepancies | Published Tables 3–6 and `MOESM4` (`figures1-4`) | `Table 4` prints `8 / 8` regional `Cog-PASC` volumes identically to `Table 2` `NS-PASC`; `Table 4` `RD` duplicates `FA`; `Tables 3 & 5` WHO Score 1 + Score 3 sum `> 180%`; `Table 6` blank Cingulate cell; `MOESM4` Row 20 contradiction | Discrepancies in the printed tables (cause not known) |

## 2. Olink Class-Wide Shift, 4-Comparison Skew & UniProt Localization Tests

Across all tested proteins in `Cog-PASC vs NS-PASC`*, the red-cell protein class is shifted downward as a whole (**median `t = -3.12`*, all 32 lower***), other intracellular proteins shift less (**`-1.19`***), and secreted proteins hardly move (**`-0.16`***).

| Olink comparison (`MOESM4_ESM.xlsx`) | Assays (`Unique`) | `q < 0.05` (`|log2FC| > 0.5`) | All assays negative (`Median log2FC`) | `p < 0.05` negative | `p < 0.01` negative |
|---|---:|---:|---:|---:|---:|
| `Cog-PASC vs NS-PASC` (`figure3-b`) | 2,878 (2,860) | 49 (44: 43 down, 1 up `CASQ2`) | 1,959 / 2,878 (68.1%, `-0.066`) | 549 / 582 (94.3%) | **260 / 264 (98.5%)** |
| `Cog-PASC vs Other-PASC` (`figure3-c`) | 2,880 (2,862) | 0 (0) | 2,045 / 2,880 (71.0%, `-0.092`) | 470 / 489 (96.1%) | **117 / 117 (100.0%)** |
| `PASC vs NS-PASC` (`supple fig5-a`) | 2,878 (2,860) | 0 (0) | 1,586 / 2,878 (55.1%, `-0.010`) | 102 / 181 (56.4%) | 26 / 42 (61.9%) |
| `Other-PASC vs NS-PASC` (`supple fig5-b`) | 2,878 (2,860) | 0 (0) | 1,033 / 2,878 (35.9%, `+0.036`) | 45 / 155 (29.0%) | 13 / 35 (37.1%) |

All 43 downregulated DEPs from `Cog-PASC vs NS-PASC` also shift downward with `p < 0.05` in `Cog-PASC vs Other-PASC` (median `log2FC = -0.673`, proteome-wide `r = 0.802`); because both contrasts use the same `Cog-PASC` samples, that agreement is not an independent replication. `Other-PASC vs NS-PASC` shows `0 / 43` at `p < 0.05` (`min p = 0.0799`, `r = 0.099`).

### 2.1 UniProt Human Reviewed Enrichment (`2,845 / 2,860` Mapped) & Panel Definition Sensitivity

In `reproduce.py`, `RBC_STRICT` is a curated 49-gene canonical erythrocyte and heme-metabolism list (23 present in the Olink background) assembled during this audit. Sensitivity checks* show that an independently pre-specified red-cell list (written before rows were opened, knowing the audit's claim) yields `OR = 54`*, and database annotation alone yields `OR = 8`*. Note that Fisher p-values treat correlated proteins as independent.

| Annotation category (`42 / 43` down-DEPs mapped; unmapped `BOLA2_BOLA2B`) | In 43 Down-DEPs | In Olink background | Odds ratio | Two-sided Fisher `p` |
|---|---:|---:|---:|---:|
| UniProt Signal Peptide | **0 / 42 (0.0%)** | 1,345 / 2,845 (47.3%; **`28.8%`*** var-matched; `48.0%`* non-hits) | **0.00** | `2.36e-12` |
| UniProt Subcellular = Secreted | 1 / 42 (2.4%, `MIF`) | 889 / 2,845 (31.2%) | 0.05 | `4.74e-06` |
| Secreted OR Signal Peptide | 1 / 42 (2.4%) | 1,432 / 2,845 (50.3%) | 0.02 | `5.86e-12` |
| Transmembrane Domain | **0 / 42 (0.0%)** | 773 / 2,845 (27.2%) | **0.00** | `1.92e-06` |
| Intracellular (requiring location annotation)* | **74.4%*** | **36.6%*** | — | — |
| Strictly Intracellular (counting unannotated as intracellular) | **38 / 42 (90.5%)** | 1,177 / 2,845 (41.4%) | **13.88** | `2.85e-11` |
| Curated `RBC_STRICT` panel (23 in 2,860 bg) | **12 / 44 DEPs (27.3%)** | 23 / 2,860 (0.80%) | **95.62** (`54`* pre-spec, `8`* DB-only) | `4.16e-17` |

Out-of-list check (same samples, so not independent evidence): among the **11 remaining** `RBC_STRICT` proteins outside the 44 DEPs (`AHSP`, `PKLR`, `PRDX2`, `CAT`, `UROS`, `SLC4A1`, `HMOX2`, `HBZ`, `HMOX1`, `CPOX`, `GSR`), **10 of 11** shift negatively in `Cog-PASC vs NS-PASC` (6 at `p < 0.05`) and **10 of 11** shift negatively in `Cog-PASC vs Other-PASC` (only `HMOX1` is positive).

## 3. Matched (`Table 4`) vs. Validation (`Table 6`) MRI Summary & `MDE80` Power

Because the tables already label their p-value column `"Adjusted P*"` (footnote: FDR-adjusted tests adjusted for age, sex, and education), the BH columns below represent a further BH pass over the printed table values.

| MRI table (`PMC12658107`) | Metrics (`N`) | Printed `p < 0.05` | Further BH pass all-39 `q < 0.05` (`min q`) | Further BH pass within-domain `q < 0.05` (`min q`) | Notes |
|---|---:|---:|---:|---:|---|
| **Table 4** (Matched, `n = 82`) | 39 | 3 (`a,b`, `a,b`, `a`) | **0 / 39** (`0.4030`) | **0 / 39** (`0.1705`) | No `Cog-PASC vs NS-PASC` difference marked (`a = Cog vs Other`, `b = Other vs NS`) |
| **Table 6** (Validation, `n = 109`) | 39 | 18 | 11 / 39 (`0.0080`) | 13 / 39 (`0.0010`) | Five printed `"Adjusted P*"` values (`0.031, 0.004, 0.045, 0.020, 0.047`) also appear in `MOESM4` Source Data; which are FDR-adjusted is unclear |

Exact two-sample `MDE80` (80% power, Cohen's `d`): Matched Thickness/Volume `Cog(28) vs NS(27)` = **0.77 SD** (`alpha = 0.05`) / **1.15 SD** (`Bonf-39`); Matched DTI `Cog(24) vs NS(21)` = **0.86 SD** / **1.29 SD**; Matched QSM `Cog(12) vs NS(11)` = **1.23 SD** / **1.94 SD**; Validation Thickness/Volume `Cog(16) vs NS(46)` = **0.83 SD** / **1.23 SD**; Validation QSM `Cog(14) vs NS(25)` = **0.96 SD** / **1.46 SD**.

## 4. Printed Table & Source-Data Discrepancy Checklist (Cause Not Known)

1. **Table 4 `Cog-PASC` regional volumes (`8 / 8` identical to `Table 2` `NS-PASC`):** Every regional volume row under `Table 4` `Cog-PASC (n = 28)` (`Frontal`, `Cingulate`, `Temporal`, `Parietal`, `Occipital`, `Insular`, `Subcortical gray matter`, `Cerebellar cortex`) is character-for-character identical to `Table 2` `NS-PASC (n = 74)` (e.g., `Frontal cortex`: `149.0210 [141.7930–159.4625]`).
2. **Table 4 `Radial Diffusivity` duplicates `Fraction Anisotropy`:** Identical medians, IQRs, and `p = 0.197` across all four columns.
3. **Tables 3 & 5 WHO Ordinal Scale row shift (+ Table 5 treatment column shift):** Vaccination rows shifted downward into `WHO Ordinal Scale`, causing mutually exclusive `Score 1` and `Score 3` percentages to sum above 180% in every arm of both tables; in `Table 5`, `Treatment for COVID-19` percentages also shift one column rightward.
4. **Table 6 blank cell & `MOESM4` Row 20:** `Table 6` `Other-PASC` `Cingulate cortex` paramagnetic susceptibility is blank; `MOESM4` (`figures1-4`) Row 20 prints `"ALPS Index p=0.020; Cog-PASC vs Other-PASC, adjusted-p<0.001 (exact p=0.0200111)"`, and Rows 27–28 permute validation arm sizes (`NS-PASC n = 16, Other-PASC n = 46, Cog-PASC n = 47`).
5. **Separate check (not run by `reproduce.py`):** Text extraction of `MOESM2_ESM.pdf` (Peer Review, 130 KB) and `MOESM3_ESM.pdf` (Reporting Summary) confirmed 0 mentions of cross-validation, hemolysis, erythrocyte, or red blood cells, and noted `MOESM3`'s `"Serum and plasma"` wording alongside Methods' CSF biobanking citation (Teunissen et al. 2009).

*Figures marked with an asterisk come from a separate independent re-derivation on the public files outside reproduce.py; all other figures are computed directly by reproduce.py.*
