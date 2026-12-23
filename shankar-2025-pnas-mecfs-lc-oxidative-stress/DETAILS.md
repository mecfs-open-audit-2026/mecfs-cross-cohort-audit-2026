# Shankar et al. (2025, *PNAS*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `PMC12280928` JATS XML (`DOI 10.1073/pnas.2426564122`), `GEO:GSE224615`, and streamed 11-pool `GEO:GSE262861`. Primary flow-cytometry, sorted T-cell mass-spectrometry, and metformin drug-assay data are not publicly deposited and were not re-tested. Zero raw sample, sequencing-run, or individual donor IDs are hardcoded or printed; every `Dx x Sex` cell in `GSE224615` (`15`, `8`, `5`, `8`) and `GSE262861` (`5`, `5`, `5`, `5`) contains `>= 5` donors.

## 1. Author Disclosures & Scope vs. Independent Audit Findings

| Audit item | Paper (`PMC12280928`) statement or disclosure | Independent verification (`PMC12280928`, `GSE262861`, `GSE224615`) | Assessment |
|---|---|---|---|
| Primary Stanford flow, MS & drug data | Data Availability cites only prior external datasets (`45, 46, 55`); states *"All other data are included in the manuscript and/or SI Appendix."* | No FCS/MFI tables, T-cell HILIC-MS tables (`747` metabolites), or drug spreadsheets are deposited; healthy controls came from Stanford Blood Bank vs clinic patients | Primary bench assays unshared and not re-tested here; control-source difference unadjusted |
| Main-text multiplicity & limitations | Discussion closes with one sentence calling for larger cohorts *"with consideration of confounding factors"*; discloses patent & `Turium` COI; notes *"Method details are available in SI Appendix."* | `119` printed P-values in main text/captions with `0` mentions of FDR, Bonferroni, Benjamini, false discovery, multiple testing/comparison, adjusted p, or q-value, and `0` mentions of `limitation` (SI Appendix not audited here) | No multiplicity correction mentioned in main text |
| Fig. 4E (`GPX4` imaging) & Fig. 7E (metformin) | Fig. 4E legend states single-donor-per-arm imaging (hundreds of T cells per arm, `P < 2.2e-16`); Fig. 7E prints `P = 0.041` (`n = 6` F-ME CD4) | Single-donor-per-arm imaging has zero biological degrees of freedom for cell-level t-tests; Fig. 7E is `1 / 18` patient drug tests (`Bonf = 0.246` across `6` F-ME tests, `0.738` across `18` patient tests); CD8, LC, NAC, liproxstatin-1, and all males null | Single-donor cell-level test in Fig. 4E (design disclosed in legend); unadjusted `1 / 18` drug test in Fig. 7E |
| `GSE262861` longitudinal scRNA-seq | Our reading of Fig. 5A legend lists larger donor counts across 4m, 8m, and 24m; female *"central memory T cells"* `GPX4` `P = 0.0024, 0.00077, 0.0032` (paper does not specify `"CD4"`); SI Fig. S6 male `TXN` | Public deposit lists `20` unique donors total (`5` per sex-by-diagnosis cell; `103,072` QC singlets); 4m Pool 1 `.mtx.gz` is corrupted (`572 / 6,576` valid cols, `15,393,050` malformed lines; `.rds.gz` intact); under our `CD4_CM` labels, female `GPX4` donor pseudobulk null at `4m` (`p = 0.907`) and `8m` (`0.975`), nominal at `24m` (`p = 0.000889`, `BH q = 0.9998`, `Dx x Sex p = 0.276`); male PBMC `TXN` null at donor level at all 3 times (`p = 0.100, 0.542, 0.836`) | Not seen in deposited donors at `4m`/`8m` or for `TXN` under our cell labels (donor set & compartment may differ); `24m` fails genome-wide FDR & sex interaction |
| `GSE224615` bulk PBMC RNA-seq | Fig. 5D claims *"statistically significant suppression of PLA2G6 in LC male donors (P = 0.028, two-sided t test)"* (no genome-wide claim) | `36` donors (`18,708` genes): male `PLA2G6` nominal direction **recovered** (`-0.354, p = 0.0093`, `Dx x Sex p = 0.0101`), though `0 / 18,708` pass genome-wide BH-FDR (`PLA2G6` overall `padj = 0.9997`, male `q = 0.966`, `Dx x Sex q = 0.401`); female `GPX4` opposite sign (`-0.236, p = 0.134`) | Nominal male `PLA2G6` direction recovered; zero genome-wide adjusted hits |

## 2. `GSE262861` Streamed Pool Inventory (`11` Pooled Libraries, `20` Unique Donors, `103,072` QC Singlets)

| Timepoint | Libraries streamed | Integrity check | QC singlets | `CD4` T cells | `CD4_CM` cells |
|---|---|---|---:|---:|---:|
| `4m` | Libraries 1–3 (`Pool 1 rep 1` via intact `.rds.gz`; `Pool 2 rep 1–2` via `.mtx.gz`) | Library 1 `.mtx.gz` truncated at col `572 / 6,576` (`15,393,050` malformed lines); `.rds.gz` intact; Libraries 2–3 `0` corrupt lines | `18,034` | `2,629` | `2,209` |
| `8m` | Libraries 4–7 (`Pool 1 & 2, rep 1–2` via `.mtx.gz`) | `0` corrupt lines across all 4 `.mtx.gz` files | `29,789` | `4,940` | `4,104` |
| `24m` | Libraries 8–11 (`Pool 1 & 2, rep 1–2` via `.mtx.gz`) | `0` corrupt lines across all 4 `.mtx.gz` files | `55,249` | `13,298` | `11,388` |
| **Total** | **11 pooled libraries (`5F/5M LC` vs `5F/5M Ctrl`)** | **1 corrupted `.mtx.gz` recovered via intact `.rds.gz`** | **`103,072`** | **`20,867`** | **`17,701`** |

## 3. `GSE262861` Donor-Level Pseudobulk DE vs. Cell-Level Pseudoreplication (`n = 5 vs 5` per Sex)

Counts are summed per donor within each compartment (`CD4_CM`, `CD4_all`, `PBMC`), normalized to `log2(CPM + 1)`, filtered to expressed genes (`>= 10` total counts and `>= 4` donors), and BH-adjusted genome-wide:

| Timepoint | Compartment & target | Expressed genes (`BH < 0.05` hits / `Dx x Sex` hits) | Donor `log2CPM` diff (`5 vs 5`) | Donor pseudobulk `p` | Genome-wide `BH q` | `Dx x Sex` `p` (`BH q`) | Cell-level `p` (pseudorep) |
|---|---|---:|---:|---:|---:|---:|---:|
| `4m` | Female `CD4_CM` `GPX4` | `13,976` (`0` / `0`) | `-0.0328` | **`0.9069`** | `0.9830` | `0.938` (`0.991`) | `0.517` |
| `8m` | Female `CD4_CM` `GPX4` | `15,289` (`1` / `0`) | `+0.0044` | **`0.9749`** | `0.9960` | `0.719` (`0.997`) | `0.202` |
| `24m` | Female `CD4_CM` `GPX4` | `17,350` (`0` / `0`) | `+0.1684` | `0.000889` | **`0.9998`** | **`0.276` (`1.000`)** | `5.26e-6` |
| `4m` | Female `CD4_all` `GPX4` | `14,358` (`0` / `0`) | `+0.0295` | `0.8638` | `0.9779` | `0.751` (`0.974`) | `0.972` |
| `8m` | Female `CD4_all` `GPX4` | `15,651` (`0` / `0`) | `-0.1204` | `0.5187` | `0.9242` | `0.790` (`0.999`) | `0.891` |
| `24m` | Female `CD4_all` `GPX4` | `17,676` (`0` / `0`) | `+0.1730` | `0.002615` | `1.0000` | `0.248` (`1.000`) | `7.81e-7` |
| `4m` | Male `PBMC` `TXN` | `20,358` (`0` / `0`) | `+0.2590` | **`0.0997`** | `1.0000` | `0.055` (`0.999`) | `0.0392` |
| `8m` | Male `PBMC` `TXN` | `21,603` (`0` / `0`) | `+0.0758` | **`0.5420`** | `0.9888` | `0.596` (`1.000`) | `0.0241` |
| `24m` | Male `PBMC` `TXN` | `23,325` (`0` / `0`) | `-0.0352` | **`0.8357`** | `0.9898` | `0.887` (`0.999`) | `0.882` |

Exact noncentral-t `MDE80` (`n = 5 vs 5`, `df = 8`): `2.02 SD` nominal (`alpha = 0.05`) and `8.50 SD` Bonferroni across `15,000` genes.

## 4. `GSE224615` Bulk PBMC RNA-seq Audit (`36` Donors: `15F/8M LC` vs `5F/8M Non-LC`; `18,708` Genes)

Genome-wide BH-FDR (`q < 0.05`) yields `0 / 18,708` genes across ALL (`min q = 0.9999`), MALE (`0.9659`), FEMALE (`0.5667`), and `Dx x Sex` (`0.2446`) under `log2(count + 1)` (and likewise `0 / 18,708` on linear normalized counts). Exact noncentral-t `MDE80` (`alpha = 0.05`): ALL (`23 vs 13`) `1.00 SD`, MALE (`8 vs 8`) `1.51 SD`, FEMALE (`15 vs 5`) `1.53 SD`.

| Gene | Original `DESeq2 padj` | Male `log2` diff (`p`, `BH q`) | Female `log2` diff (`p`) | `Dx x Sex` `p` (`BH q`) |
|---|---:|---:|---:|---:|
| `PLA2G6` | `0.9997` | `-0.354` (`0.0093`, **`0.966`**) | `+0.193` (`0.2403`) | `0.0101` (`0.401`) |
| `GPX4` | `0.9997` | `+0.002` (`0.9918`, `1.000`) | **`-0.236` (`0.1337`)** | `0.3067` (`0.710`) |
| `TXN` | `0.9997` | `-0.021` (`0.9071`, `0.991`) | `-0.274` (`0.1003`) | `0.2932` (`0.703`) |
| `SOD2` | `0.9997` | `+0.307` (`0.1979`, `0.966`) | `-0.318` (`0.1842`) | `0.0620` (`0.528`) |
| `PLA2G4A` | `0.9997` | `+0.062` (`0.7095`, `0.976`) | `+0.960` (`0.3449`) | `0.3961` (`0.759`) |
| `GSR` | `0.9997` | `-0.009` (`0.9369`, `0.992`) | `-0.148` (`0.4371`) | `0.5329` (`0.826`) |
| `GSS` | `0.9997` | `-0.161` (`0.1326`, `0.966`) | `-0.006` (`0.9370`) | `0.2328` (`0.663`) |
| `TXNRD1` | `0.9997` | `+0.015` (`0.9305`, `0.992`) | `-0.021` (`0.8931`) | `0.8751` (`0.964`) |
