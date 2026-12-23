# Mishra et al. (2025, Post-COVID Multimodal MRI) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. All unmarked archive, FreeSurfer SBM, rsfMRI design-matrix, and AFQ dMRI figures below are recomputed directly by `reproduce.py` from `OSF:ua6r3` (`Multimodal_postCOVID_data_2025.zip`, `PMC12658774`). Figures marked with `*` come from separate checks not run by `reproduce.py`: Section 3's peak-voxel sensitivity check (omitted from public code so cross-modality file matching is not published) and a separate independent re-derivation of the deposited files. Zero participant IDs, ID ranges, or small (`n < 5`) counts or count differences are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12658774`) states | Independent verification on `OSF:ua6r3` | Assessment |
|---|---|---|---|
| Archive completeness (`T1w_analysis`) | Data Availability links `OSF:ua6r3`; `T1w_analysis/ReadMe.txt` documents `'ROI-Based Morphological Features'` (FIRST, FAST, `aparc`, ROI scripts) | Across 26,160 ZIP entries (11,229 non-directory, non-`__MACOSX`/`.DS_Store` files: `dMRI 4`, `T1w 666`, `rsfMRI 1,535`, `CBF 9,023`, root `1`), `665/666` T1w files sit in SBM (`+ ReadMe.txt`) and `0` FIRST/FAST/`aparc` ROI files exist (independently confirmed\*). | Subcortical region tables are not in the deposit; that part could not be checked (the title also rests on limbic tracts, which largely reproduce) |
| FreeSurfer SBM contrasts & `Age = 0` centring | Table 2 reports `"Peak t-score"` of `3.4556` (`lh.thickness`, `HC > HP`), `3.7983` (`lh.volume`, `HC > HP`), and `4.222` (`rh.volume`, `HC > CRP`); does not discuss uncentred DODS evaluation at age zero | `CovidStudy_sev.fsgd` declares `Class` `[Hospitalised, Non-hospitalised, control]` while the row order differs from the declared class order. The deposited `control-hospital.mtx` (`0 -1 1 ...`) compares controls with non-hospitalised patients (its weights fit the row order of participants, not the declared class order; how this arose is inferred) and reproduces `3.4556` (cluster area `204.00 mm²`\*) and `3.7983` (`197.44 mm²`\*) to 4 decimals as signed `-log10(p)` at `Age = 0` (`t = 3.69`, `3.92`; independently confirmed\*). All three clusters no longer reach the cluster-forming threshold when age is centred or modelled with a common slope (`DOSS`); cluster-wise inference was not rerun (see §2 for surface/centring details and substitute check\*). | Contrast-order mismatch + mislabelled `-log10(p)` + uncentred age term |
| SBM cluster-correction & scripts | Methods state `"pFDR < 0.05 (punc < 0.001)"`, FreeSurfer `6.0.0`, and an omnibus F-test | `runClustSims.sh` runs `mri_glmfit-sim --cache 2.3 pos` (cross-sectional, `p_unc < 0.005`) and `--cache 3.0 pos` (severity) with `--cwp 0.05 --2spaces` (one-sided Monte Carlo FWE). `Covid_Severity/runGLMs.sh` omits `group_effects.mtx`; `Cross_sectional/runGLMs.sh` cites nonexistent `control-hospital.mtx`; `CovidStudy.fsgd` column order differs from its header; `mris_preproc` log records `7.2.0` and row count differs from stack frame count. | Multiple script and reporting discrepancies |
| rsfMRI Age & Sex covariates & age gap | Methods state `"Age and sex were added as covariates of no interest"`; Discussion and Limitations mention age as a covariate (and Limitations refer more loosely to covariate adjustment for sex) and disclose the >10-year `HP vs NHP` age gap (`"There is a difference of over a decade between the ages of hospitalized patients"`), discussing it for rsfMRI | `Networks14.dr/design.mat` (`108 × 2`) and `Networks14_severity.dr/design.mat` (`100 × 3`) have no age or sex column (`0` other `.mat` files in archive; independently confirmed\*); no group-test log is deposited, so whether these are the files of the published run is not known. In a separate peak-voxel check\*, adding Age+Sex on `dr_stage2` maps weakens 7 of 8 `NHP > HP` peak `t`-scores by 18.1%–39.3%, though all 8 stay nominally significant (`p < 0.05`). | Deposited matrices lack age/sex (published run files unknown); 7/8 peaks weaken but stay nominally significant\* |
| dMRI `AFQ` cross-sectional (`72 CRP` vs `50 HC`) | Reports twelve altered measure-by-tract results in six tracts (`pFDR < 0.05`) | Exact MWU gives `10/80` FDR `< 0.05` (two `MD` measures are borderline at `q = 0.0540` and `0.0654`); `9–15/80` pass across Age+Sex OLS (`11/80`), Rank-ANCOVA (`10/80`), Huber RLM (`12/80`), `\|z\| <= 3` trimming (`9/80`), and 5% Winsorization (`15/80`). `MDE80 d = 0.520` nominal / `0.804` Bonf-80. | Largely reproduces (10 of the paper's 12 measure-by-tract results; two are borderline) |
| dMRI `AFQ` severity (`20 HP` vs ~45 `NHP`) | Abstract states differences were `"more pronounced in the HPs (p < 0.05)"`; Results openly reports post-hoc `NHP vs HP` NS | Omnibus KW gives `7/80` FDR `< 0.05` (`0/7` Dunn `NHP vs HP` significant, `q = 0.056–0.678`). Direct `HP vs NHP` across all 80 measures gives `0/80` FDR under MWU (`min q = 0.600`), Age+Sex robust OLS (`min q = 0.685`; independent ordinary OLS `min adjusted p = 0.56`\*), and Rank-ANCOVA (`min q = 0.768`). `FA_means_Left_Uncinate` moves from `p = 0.0330` to `0.9865` after Age+Sex. `MDE80 d = 0.767` / `1.207`. | Abstract's "more pronounced" wording not supported by the paper's own Results or by the deposit (modest effects open) |

## 2. FreeSurfer SBM Exact DODS & DOSS Verification (Deposited `.mgh` Stacks)

Severity cohort (`CovidStudy_sev.fsgd`, `N = 116`; the paper's Limitations openly disclose the >10-year age gap between hospitalised and non-hospitalised patients): `Hospitalised` Age `38.85 ± 11.90` yrs, `Non-hospitalised` `27.30 ± 7.72` yrs, `control` `31.68 ± 8.80` yrs. Cross-sectional `rh.volume` is analysed in the participants present in both files.

**How the table values were taken:** in `reproduce.py`, the uncentred, demeaned DODS, and DOSS values below are neighbourhood maxima within 12 mm of the printed Table 2 coordinates on the `fsaverage` **pial** surface (`lh.pial` / `rh.pial`), not values strictly at the peak vertex. On the **white** surface, where FreeSurfer's printed coordinates lie, the thickness-cluster maximum under centring is clearly higher than our pial-surface figure though still below the cluster-forming threshold\*. In addition, our "Demeaned DODS" column centres **both age and sex**; when age alone is centred, the right-hemisphere volume maximum is clearly higher than our figure\* (still below the cluster-forming threshold), and with age alone centred and separate slopes a different `HC vs NHP` thickness cluster appeared in an uncorrected substitute permutation test\* (not with a common slope). Cluster-wise inference was not rerun.

| Table 2 cluster (reported value) | Contrast tested | Uncentred DODS (`Age = 0`): `t` / `sig` (`p`) | Demeaned DODS (age & sex centred): `t` / `sig` (`p`) | DOSS (common slope): `t` / `sig` (`p`) |
|---|---|---|---|---|
| `lh.thickness` Left mPFC (`3.4556`, area `204.00 mm²`\*) | `control-hospital.mtx` (`[0,-1,1]` = `HC > NHP`) | `+3.6935` / **`+3.4556`** (`0.00035`) | `+1.6003` / `+0.9490` (`0.1125`) | `+1.8462` / `+1.1705` (`0.0675`) |
| `lh.thickness` Left mPFC (`3.4556`) | `control-nonhospital.mtx` (`[-1,0,1]` = true `HC > HP`) | `+2.8103` / `+2.2301` (`0.00589`) | `+2.2732` / `+1.6018` (`0.0250`) | `+1.7271` / `+1.0609` (`0.0869`) |
| `lh.volume` Left mPFC (`3.7983`, area `197.44 mm²`\*) | `control-hospital.mtx` (`[0,-1,1]` = `HC > NHP`) | `+3.9154` / **`+3.7983`** (`0.00016`) | `+1.1188` / `+0.5755` (`0.2657`) | `+1.1615` / `+0.6057` (`0.2479`) |
| `lh.volume` Left mPFC (`3.7983`) | `control-nonhospital.mtx` (`[-1,0,1]` = true `HC > HP`) | `+1.9528` / `+1.2720` (`0.05346`) | `+1.7536` / `+1.0843` (`0.0824`) | `+1.7152` / `+1.0501` (`0.0891`) |
| `rh.volume` Right STG/insula (`4.222`) | `control-covid.mtx` (`[-1,1]` `HC > CRP`) | `+4.1487` / **`+4.2003`** (`6.3e-5`) | `+1.1892` / `+0.6257` (`0.2367`) | `+1.1874` / `+0.6245` (`0.2374`) |

Under our demeaned DODS (age and sex centred) and DOSS models on `rh.volume`, the right-hemisphere global maximum `sig` moves from `+4.2003` to `+2.7092` (demeaned DODS) and `+2.5499` (DOSS); with age alone centred, the right-hemisphere maximum is clearly higher\*.

## 3. rsfMRI Table 3 Peak Voxels: Unadjusted vs. Age + Sex (Separate Check\*)

Analysed in the COVID-19 severity participants present in both files (`NHP` Age `27.49 ± 8.24` yrs vs `HP` Age `41.21 ± 12.60` yrs; gap `13.73` yrs, disclosed in the paper's Limitations; `MDE80 d = 0.890`). Adding age and sex weakens 7 of 8 peaks, though all 8 remain nominally significant (`p < 0.05`):

| Table 3 peak (`NHP > HP`) | MNI `(x, y, z)` | Component | Unadjusted `t` | Age+Sex adjusted `t` | Age+Sex `p` | `% t`-score drop |
|---|---|---|---:|---:|---:|---:|
| `DMN-A` Left Insula | `(-36, -12, -9)` | `ic0010` | 5.23 | 3.61 | 0.00072 | +31.0% |
| `DMN-A` Posterior Cingulate | `(3, -18, 48)` | `ic0010` | 3.51 | 2.13 | 0.0384 | +39.3% |
| `DMN-C` Precuneus | `(-6, -51, 12)` | `ic0013` | 4.28 | 2.64 | 0.0112 | +38.4% |
| `DMN-C` Inferior Frontal Gyrus | `(39, 3, 12)` | `ic0013` | 4.79 | 5.22 | 3.62e-6 | -9.0% |
| `SMN-A` Postcentral | `(-45, -9, 27)` | `ic0006` | 4.91 | 4.02 | 0.00020 | +18.1% |
| `SMN-B` Heschl | `(63, -42, 18)` | `ic0002` | 4.50 | 3.54 | 0.00088 | +21.2% |
| `SMN-B` Bilateral Caudate | `(-12, 12, 9)` | `ic0002` | 4.45 | 3.00 | 0.00419 | +32.4% |
| `SMN-B` Supramarginal Gyrus | `(54, -33, 51)` | `ic0002` | 4.20 | 2.63 | 0.0114 | +37.5% |

*(Whole-brain TFCE survival with Age+Sex covariates and correction across 14 networks × 6 contrasts = 84 maps cannot be settled from peak voxels alone and remains open.)*

## 4. dMRI (`AFQ`) Cross-Sectional Sensitivity Matrix (`72 CRP` vs `50 HC`, 80 Measures)

BH-FDR `q`-values across all 6 models for the 10 exact MWU FDR `< 0.05` measure-by-tract results plus the 2 borderline `MD` measures reported among the paper's twelve measure-by-tract results across six tracts:

| AFQ tract feature | Exact MWU `q` | Age+Sex OLS `q` | Rank-ANCOVA `q` | Huber RLM `q` | `\|z\| <= 3` Trim `q` | 5% Winsor `q` |
|---|---:|---:|---:|---:|---:|---:|
| `FA_means_Left_Uncinate` | 0.0000 | 0.0001 | 0.0000 | 0.0000 | 0.0001 | 0.0001 |
| `FA_means_Right_CH` | 0.0001 | 0.0001 | 0.0000 | 0.0000 | 0.0001 | 0.0000 |
| `RD_means_Left_Uncinate` | 0.0007 | 0.0008 | 0.0007 | 0.0001 | 0.0008 | 0.0005 |
| `RD_means_Right_CH` | 0.0027 | 0.0005 | 0.0033 | 0.0007 | 0.0005 | 0.0005 |
| `FA_means_Right_ILF` | 0.0230 | 0.0210 | 0.0180 | 0.0183 | 0.0262 | 0.0226 |
| `FA_means_Right_CC` | 0.0231 | 0.0210 | 0.0287 | 0.0183 | 0.0262 | 0.0226 |
| `RD_means_Right_TR` | 0.0313 | 0.0442 | 0.0258 | 0.0339 | 0.0646 | 0.0278 |
| `AD_means_Right_CC` | 0.0313 | 0.0201 | 0.0386 | 0.0183 | 0.0262 | 0.0226 |
| `AD_means_Left_CC` | 0.0313 | 0.0543 | 0.0386 | 0.0414 | 0.0616 | 0.0333 |
| `MD_means_Left_CC` | 0.0422 | 0.0543 | 0.0386 | 0.0515 | 0.1198 | 0.0333 |
| `MD_means_Right_CH` *(borderline)* | 0.0540 | 0.0155 | 0.0630 | 0.0201 | 0.0157 | 0.0226 |
| `MD_means_Left_Uncinate` *(borderline)* | 0.0654 | 0.0785 | 0.0546 | 0.0361 | 0.1017 | 0.0391 |
| **Total `q < 0.05` across 80 measures** | **10 / 80** | **11 / 80** | **10 / 80** | **12 / 80** | **9 / 80** | **15 / 80** |

\*Figures marked with an asterisk come from separate checks not run by `reproduce.py`: the peak-voxel `dr_stage2` sensitivity check (omitted from public code so cross-modality file matching is not published) and a separate independent re-derivation of the deposited files.
