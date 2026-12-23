# Yang et al. (2025, *BMC Medicine*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from Springer Nature `12916_2025_3971_MOESM2_ESM.zip` (`Table S3.xlsx` and `Table S4.docx`) (`PMC11881263`). Raw mass-spectrometry files sit at iProX/[`PXD061113`](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD061113). Zero raw participant IDs and zero `< 5` integer personal counts are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC11881263`) discloses or claims | Independent verification on `MOESM2_ESM.zip` | Assessment |
|---|---|---|---|
| Baseline clinical PFT & HRCT findings | `Figure 2` and `Table S2` report longitudinal pulmonary-function (`DLco`) and HRCT abnormalities | Direct clinical measurements unaffected by plasma handling or `Table S4` modeling errors; Limitations note first-wave recruitment, absent vaccination/treatment metadata, and need for external validation | Clinical respiratory findings hold up |
| `aDLco-6m (27) vs nDLco-6m (43)` multi-omics | Selects a 3-marker panel (`HNRNPK`, pentadecyl-glycerol, `arachidonoyl-EA`) for abnormal lung diffusion | Only **1 / 37** proteins (`DNAH11`, `FDR = 0.0211`) and **0 / 49** metabolites (`min FDR = 0.0514`) pass `FDR < 0.05`; all 3 panel markers fail (`FDR = 0.326–0.924`) and `HNRNPK` is *lower* in `aDLco` (`FC = 0.594`) | Diagnostic panel lacks multiple-testing support in `aDLco vs nDLco` |
| Deuterated synthetic reference annotations | Main text refers to `"arachidonoyl-EA"` without `(D8)` | `Table S3.2` & `S3.4` list `Arachidonoyl-Ea(D8)` (`m/z = 378.3211`, `+8.0000 Da` above unlabeled `370.3211`) and `Cerotic Acid(D3)` (`m/z = 438.3788`, `FC = 0.046–0.133`) across `vs CON` contrasts | Synthetic deuterated annotation (spiked standard vs library mis-annotation unrecorded) |
| Pre-analytical plasma batch & `700 × g` PRP shifts | Pre-pandemic physical-exam controls; single-spin `700 × g` for 20 min; Results Fig. 6C singles out `aDLco` on metabolites (*"particularly those with abnormal DLco"*) while Discussion also links proteomic glycolysis activation to diffusion impairment | `10 / 10` RBC proteins are `2.5×–11.6×` higher in pre-pandemic `CON` (also what haemolysis in control samples would produce); `22 / 26` (84.6%) platelet/cytoskeletal proteins and **6 of 8** (75.0%) glycolytic proteins rise more in the normal-diffusion group (`nDLco`) and double further at 3y | Opposing control-haemolysis and `700 × g` platelet-rich plasma patterns |
| `Table S4` train/test split & reporting | Methods state `7:3` split; Results mention *"We used tenfold cross-validation to assess each model's accuracy and error rate (Additional file 2: Table S4)"*, claim Decision Tree won with `AUC = 0.863`, and quote swapped test sensitivity/specificity; Discussion cites `nDLco vs CONs` | Reading `Table S4.docx` as a single split shows the printed metrics fit a split other than 7:3 (**60:40**, `Fisher p = 0.000943`) where reconstructed positive-class precision is low and the table reports weighted F1 (`0.755`); Decision Tree is absent, Train AUC `0.863` is quoted over Test `0.760`, prose swaps Sens/Spec, and `Neutral Network` `aDLco/con` prints impossible `F1 = 0.871` alongside 100% Acc | Five direct internal contradictions in `Table S4` and prose |

## 2. `Table S3.1–S3.4` Contrast Counts & BH-FDR Summary

Exact two-sample `MDE80` for `aDLco-6m (27) vs nDLco-6m (43)`: **0.698 SD** (`alpha = 0.05`), **1.033 SD** (`Bonf-37`), and **1.055 SD** (`Bonf-49`).

| Sheet | Contrast | Listed rows (`N`) | `FDR < 0.05` (`%`) | Min `FDR` |
|---|---|---:|---:|---:|
| `Table S3.1` (Longit Prot) | `6m / 1y / 2y / 3y vs CON` | 193 / 143 / 189 / 269 | 173 (89.6%) / 104 (72.7%) / 148 (78.3%) / 251 (93.3%) | `< 0.0001` |
| `Table S3.2` (Longit Metab) | `6m / 1y / 2y / 3y vs CON` | 574 / 585 / 625 / 585 | 496 (86.4%) / 490 (83.8%) / 573 (91.7%) / 522 (89.2%) | `< 0.0001` |
| `Table S3.3` (6m DLco Prot) | `aDLco-6m vs CON` / `nDLco-6m vs CON` | 182 / 199 | 123 (67.6%) / 164 (82.4%) | `< 0.0001` |
| `Table S3.3` (6m DLco Prot) | **`aDLco-6m vs nDLco-6m`** | **37** | **1 (2.7%)** (`DNAH11`) | **0.0211** |
| `Table S3.4` (6m DLco Metab) | `aDLco-6m vs CON` / `nDLco-6m vs CON` | 565 / 620 | 478 (84.6%) / 566 (91.3%) | `< 0.0001` |
| `Table S3.4` (6m DLco Metab) | **`aDLco-6m vs nDLco-6m`** | **49** | **0 (0.0%)** | **0.0514** |

## 3. Three Diagnostic Biomarkers & Deuterated Reference Annotations

| Marker / entry | Sheet / contrast | Exact `m/z` | Fold change (`FC`) | Raw `p` | `FDR` | Audit note |
|---|---|---:|---:|---:|---:|---|
| `DNAH11` *(not in panel)* | `Table S3.3` `aDLco vs nDLco` | — | 1.827 | `2.42e-05` | **0.0211** | Sole `FDR < 0.05` protein in `aDLco vs nDLco` |
| `HNRNPK` *(Panel #1)* | `Table S3.3` `aDLco vs nDLco` | — | **0.594** *(lower)* | `0.0387` | **0.5908** | Fails FDR; higher in `nDLco vs CON` (`2.75×`) than `aDLco vs CON` (`1.63×`) |
| `1-O-(2r-Hydroxy-Pentadecyl)-Sn-Glycerol` *(Panel #2)* | `Table S3.4` `aDLco vs nDLco` | `336.3117` | 2.090 | `5.13e-04` | **0.3262** | Fails FDR in `aDLco vs nDLco` |
| **`Arachidonoyl-Ea(D8)`** *(Panel #3)* | `Table S3.4` `aDLco vs nDLco` | **`378.3211`** | 1.667 | `0.0135` | **0.9239** | Fails FDR; exactly **`+8.0000 Da`** above unlabeled `370.3211`; `(D8)` omitted in text |
| `Arachidonoyl-Ea` *(unlabeled)* | `Table S3.4` `aDLco vs CON` | **`370.3211`** | 0.204–0.261 | — | — | Unlabeled counterpart (`LMFA08040001`) |
| **`Cerotic Acid(D3)`** | `Table S3.2` & `S3.4` (6 `vs CON` contrasts) | **`438.3788`** | `0.046–0.133` | — | `3.97e-12` to `3.76e-07` | Second deuterated reference annotation across all 6 `vs CON` contrasts |

## 4. Pre-Analytical RBC Protein, `700 × g` Platelet & Glycolysis Gradients

| Protein panel (present in both `aDLco/CON` & `nDLco/CON`) | Pattern summary | Representative fold changes (`aDLco/CON` vs `nDLco/CON` -> `3y/CON`) |
|---|---|---|
| RBC proteins (`10 / 10` lower vs `CON`) | `2.5×–11.6×` higher in pre-pandemic controls (also what haemolysis in control samples would produce) | `HBA2` (`0.106×` vs `0.137×` -> `0.140×`), `HBB` (`0.105×` vs `0.142×` -> `0.139×`), `CA1` (`0.098×` vs `0.125×` -> `0.117×`), `BLVRB` (`0.086×` vs `0.132×` -> `0.105×`), `PRDX2` (`0.159×` vs `0.228×` -> `0.199×`) |
| Platelet / cytoskeletal (**`22 / 26` = 84.6%** higher in `nDLco`) | Stronger elevation in normal-DLco than abnormal-DLco, doubling again at 3 years | `PLEK` (`11.52×` vs `16.49×` -> `30.72×`), `TAGLN2` (`8.51×` vs `10.80×` -> `17.98×`), `TMSB4X` (`8.00×` vs `10.29×` -> `14.73×`), `PFN1` (`7.36×` vs `9.25×` -> `16.64×`), `ACTB` (`5.07×` vs `6.49×` -> `11.85×`), `TLN1` (`3.11×` vs `4.08×` -> `8.54×`), `PPBP` (`2.25×` vs `2.81×` -> `5.18×`), `PF4` (`1.80×` vs `2.39×` -> `3.80×`) |
| Glycolysis (**`6 / 8` = 75.0%** higher in `nDLco`) | 6 of 8 glycolytic proteins rise more in the normal-diffusion group (Results Fig. 6C singles out `aDLco` on metabolites; Discussion also links proteomic glycolysis to `aDLco`) | `PKM` (`2.92×` vs `4.06×` -> `6.64×`), `ENO1` (`2.38×` vs `2.76×` -> `4.47×`), `GAPDH` (`2.06×` vs `2.67×` -> `3.88×`), `ALDOA` (`1.95×` vs `2.38×` -> `3.74×`), `LDHB` (`1.81×` vs `1.98×` -> `3.24×`), `PGK1` (`1.81×` vs `1.88×` -> `3.06×`) |

## 5. Algebraic Reconstruction of `Table S4.docx` (`aDLco-6m / nDLco-6m`, `N = 70`)

While Methods describe a `7:3` split and Results state *"We used tenfold cross-validation to assess each model's accuracy and error rate (Additional file 2: Table S4)"*, solving the rounded metrics in `Table S4.docx` across all five classifiers as a single split fits a split other than 7:3 — specifically a **60:40** split of the 70 six-month participants (`27` abnormal-DLco, `43` normal-DLco) in which the test set held very few abnormal-DLco cases (`Fisher exact p = 0.000943`). Decision Tree is absent from `Table S4`. Because the test set is heavily skewed toward normal-DLco, reconstructed positive-class precision is low on Logistic, KNN, Random Forest, and Neural Network while the table reports majority-weighted F1 (matching printed `f1-score` to `<= 0.0003`; SVM predicts positive only, giving weighted F1 = 0.036; exact test-set class counts and invertible test-set rates are omitted here to avoid small-cell inversion).

| Classifier (`Table S4` exact label) | Train AUC | Test AUC (`95% CI`) | Published `f1-score` | Matches majority-weighted `F1`? | Notes |
|---|---:|---|---:|:---:|---|
| `Logistic` | **0.863** | **0.760** (`0.554–0.966`) | `0.755` | Yes (`\|diff\| = 0.0001`) | Train AUC quoted as Test; prose swaps test Sens/Spec^a |
| `KNN` | 0.908 | 0.719 (`0.393–1.000`) | `0.601` | Yes (`\|diff\| = 0.0001`) | Reconstructed positive-class precision & F1 sit well below weighted F1 |
| `Neutral Network` *(sic)* | 0.757 | 0.688 (`0.299–1.000`) | `0.319` | Yes (`\|diff\| = 0.0003`) | Separate `aDLco/con` row prints 100% Acc with `F1 = 0.871` |
| `Random Forest` | 0.828 | 0.604 (`0.146–1.000`) | `0.666` | Yes (`\|diff\| = 0.0002`) | Reconstructed positive-class precision & F1 sit well below weighted F1 |
| `SVM` | 1.000 | 0.562 (`0.495–0.630`) | `0.036` | Yes (`\|diff\| = 0.0003`) | Degenerate positive-only test predictions |

^a Results prose quotes Logistic's Training AUC `0.863` instead of Test `0.760`, reverses Logistic's published test sensitivity and specificity relative to `Table S4`, attributes the win to an absent Decision Tree, and Discussion mislabels `0.863` as `nDLco vs CONs`. Separately, `Table S4`'s `Neutral Network` `aDLco-6m/con` row prints Test `AUC = 1`, `Sensitivity = 1`, `Specificity = 1`, and `Accuracy = 1` alongside `f1-score = 0.871`, which is mathematically impossible because 100% accuracy implies `F1 = 1.000`.
