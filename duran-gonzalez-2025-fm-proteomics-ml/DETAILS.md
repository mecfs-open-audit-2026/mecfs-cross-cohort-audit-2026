# Durán-González et al. (2025, PRIDE `PXD059894` Proteomics & ML) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every deposit figure below is recomputed directly by `reproduce.py` from `raw_data_proteomics.xlsx` and `checksum.txt` in PRIDE `PXD059894` (`PMC12528038`); separate re-derivation checks (cross-variant non-nested range `0.66–0.80` and raw-file size run-order check) are marked below. Zero individual sample IDs and zero `< 5` personal cells are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12528038`) discloses | Independent verification on `PXD059894` | Assessment |
|---|---|---|---|
| Cohort & matrix match (`250` profiled; `242` analysed) | Profiled 250 participants (`206` FM, `44` controls), narrowed to 242 in the final analysis after exclusions described in Methods; all samples collected March 2020–September 2020 | Exact Perseus `Difference`, `t`, and `p` reconstruction (`max abs err = 1.7e-4`) across `250` runs and `319` proteins (`SEL DATA`: `617`; `2pepts`: `440`). Overall, `46/319` proteins reach nominal `p < 0.05` vs median `15` under shuffled labels (`p = 0.0005`–`0.001`), showing a real overall group difference. | Exact match; overall group difference holds |
| Non-nested pre-CV selection & validation-AUC stopping | Methods describe selecting `p < 0.05` markers before 10×5 CV, scaling to `[0, 1]`, and training a 4-layer MLP with validation-AUC early stopping (`patience = 250`); paper calls for *"further blinded studies"* | Our re-implementation differs in counts (`250` vs `242`; `319` vs `242`) and unstated details. Across non-nested protocol variants (separate check), shuffled labels average `AUC = 0.66–0.80` (`14%–38%` reaching real-label AUC); our script yields `0.757` (L2) and `0.815` (MLP val-stop) on shuffled labels vs `0.792–0.826` on real labels and paper's `0.77`. | Non-nested selection inflates AUC by an unknown amount |
| Clean nested CV (selection inside training folds) | Not reported | Strictly nested 10×5 CV yields `~0.62` on clean 5-fold L2 (`obs = 0.625`, 200-perm `p = 0.045`), `0.550–0.664` on raw/in-fold-imputed matrices, and `0.653–0.694` on pre-imputed Perseus 319. In one subset covering about half the samples, nested AUC was `0.55`; random subsets of that size average `~0.60`. | Weak residual signal (`~0.62`) when properly nested |
| Plate layout & run order (**withdrawal note**) | Not disclosed | `checksum.txt` lists 250 `.d.RAW` Bruker runs (`6219–6480`) across three 96-well trays (`T1`: 96, `T2`: 96, `T3`: 58). Controls were run at regular intervals, four in every 24 runs. **Withdrawal:** The deposit does not link samples to wells; an earlier version of this note assumed spreadsheet column order matched run order, which raw-file size checks do not support, so that plate-well point has been withdrawn. | No technical plate confound demonstrated |
| Numeric sample code (`1–300`) | Meaning of sample code not documented | Higher in controls (`median 238.0 vs 138.5`, MWU `p = 6.73e-8`, `AUC = 0.76`, 95% CI `0.67–0.84`). Correlation with proteins aligns weakly with group differences (within-group shuffle `p = 0.03` all proteins, `0.014` in controls, `0.17` in FM for Table 3 in independent check; `0.056 / 0.020 / 0.19` in 2,000 shuffles here). Adjusting for it leaves `0/319` at 5% FDR, but an uninformative number with the same imbalance also leaves `0` in `~56%` of trials, and Table 3 proteins keep `~91%` of their size and `29/30` their sign. | Weak alignment; does not demonstrate confounding |
| Multiple testing & Table 3 proteins | Reported 30 proteins at unadjusted `p < 0.05` in Table 3; Discussion linked `DSG1` and `DSG2` to barrier tissues | Unadjusted BH-FDR gives `4/319` Student-t (`q = 0.0473`: `CO8G`, `FA10`, `PRG4`, `PSB3`) and `3/319` MWU (`q = 0.0366`: `CO8G`, `FA10`, `DSG1`), dropping to `0/319` under Welch t-test (`min q = 0.1815`). `8–10/30` Table 3 proteins are also found in skin, platelets, or blood cells, but the 5 skin proteins do not move together (mean pairwise rank corr `~0.0`), so whether they reflect contamination is not established. | Test-sensitive single-protein FDR; contamination not established |
| Stool 16S metagenomics (`HRA009721`) | Reported 19 DESeq2 `padj < 0.05` taxa and `AUC = 0.78` (stool) / `0.85` (combined) | Raw stool reads (`HRA009721`), stool model, and combined model were **not** tested here; note only that Methods describe the same non-nested workflow. | Scope boundary |

## 2. Proteins Reaching Unadjusted 5% BH-FDR (Student's t-Test or Mann-Whitney U)

*(Exact zero rates below 5% are shown as `< 5%` to avoid small-cell counts.)*

| Accession | Entry | Student t BH q | MWU BH q | Welch p | MWU p | Median Ctrl vs FM | Raw zero rate (FM / Ctrl) | In Table 3? |
|---|---|---:|---:|---:|---:|---|---:|---|
| `P07360` | `CO8G_HUMAN` | 0.0473 | 0.0366 | 0.00114 | 0.00026 | 13.08 vs 12.85 | 0% / 0% | Yes |
| `P00742` | `FA10_HUMAN` | 0.0473 | 0.0366 | 0.00185 | 0.00032 | 10.13 vs 9.19 | `< 5%` / 0% | Yes |
| `Q02413` | `DSG1_HUMAN` | 0.1684 | 0.0366 | 0.00306 | 0.00034 | 13.28 vs 12.65 | `< 5%` / 0% | Yes |
| `Q92954` | `PRG4_HUMAN` *(median-matched)* | 0.0473 | 0.9667 | 0.03084 | 0.80320 | 14.52 vs 14.55 | `< 5%` / `< 5%` | Yes |
| `P49720` | `PSB3_HUMAN` *(mostly missing in FM)* | 0.0473 | 0.2042 | 0.00882 | 0.01108 | 7.25 vs 6.44 | 64.6% / 43.2% | No |

## 3. Non-Nested vs. Strictly Nested 10×5 Cross-Validation Table

*(In a separate re-derivation across non-nested protocol variants differing in unstated scaling/epoch choices, shuffled labels average `AUC = 0.66–0.80`, with `14%–38%` of shuffles reaching real-label AUC.)*

| Protocol / Matrix / Classifier | Mean AUC | SD | Notes |
|---|---:|---:|---|
| **Non-nested re-implementation — REAL labels (L2, `k = 46`)** | 0.7921 | 0.0681 | Pre-CV `p < 0.05` + full-data `[0, 1]` scaling |
| **Non-nested re-implementation — REAL labels (4-layer MLP val-stop)** | 0.8257 | — | Paper published proteomics `AUC = 0.77` |
| **Non-nested re-implementation — SHUFFLED labels (L2, 10 perms)** | 0.7571 | — | Range `0.6818–0.8173` on shuffled labels |
| **Non-nested re-implementation — SHUFFLED labels (MLP val-stop, 5 perms)** | 0.8146 | — | Range `0.7602–0.8719` on shuffled labels |
| Clean nested CV — Raw 319 non-imputed (`HistGB` native NaN, raw log2) | 0.5501 | 0.0896 | Zero pre-CV imputation or scaling |
| Clean nested CV — Raw 319 non-imputed (`HistGB`, per-sample median-norm) | 0.5810 | 0.0890 | Zero cross-sample preprocessing |
| Clean nested CV — Raw 319 in-fold median imputed (`Nested L2`) | 0.6375 | 0.0889 | In-fold imputation + inner-tuned C |
| Clean nested CV — Raw 319 in-fold median imputed (`Random Forest`) | 0.6289 | 0.0909 | In-fold imputation |
| Clean nested CV — Raw 440 2-peptide matrix (`Nested L2`) | 0.6347 | 0.1008 | `log2(x + 1)` |
| Clean nested CV — Raw 617 full matrix (`Nested L2`) | 0.6640 | 0.1105 | `log2(x + 1)` |
| Clean nested CV — Perseus 319 pre-imputed (`Nested L2` Standard / `RobustScaler` / Quantile) | 0.6543 / 0.6558 / 0.6530 | 0.080–0.088 | Uses authors' pre-imputed Perseus table |
| Clean nested CV — Perseus 319 pre-imputed (`Random Forest` / `Linear SVM` / `PLS-DA`) | 0.6938 / 0.6533 / 0.6556 | 0.081–0.090 | Clean 5-fold L2 200-perm `p = 0.0448` (`obs = 0.625`) |
| Benchmark — Numeric sample code alone (`1..300`, no proteins) | 0.7594 | — | 95% CI `0.674–0.837`; meaning undocumented |

## 4. Table 3 Proteins Also Found in Skin, Platelets, or Blood Cells (`8–10` of `30`)

- **Also found in skin/epidermis (5):** `K1C23` (`Q9C075`, keratin 23), `INVO` (`P07476`, involucrin), `CASPE` (`P31944`, caspase-14), `DSG1` (`Q02413`, epidermal desmoglein-1), and `LX12B` (`O75342`, epidermis-type lipoxygenase 3). These five proteins do **not** move together across samples (mean pairwise Spearman rank correlation `-0.002`, ~0.0; one lower and four higher in patients), so whether they reflect contamination is not established.
- **Also found in intracellular lysis, cytoskeleton, or platelets (5, plus `S10A8`):** `ACTB` (`P60709`, cytoplasmic actin), `ITB3` (`P05106`, platelet integrin beta-3 / GPIIIa), `G3P` (`P04406`, GAPDH), `PSA7` (`O14818`, proteasome subunit alpha-7), and `IMPA2` (`O14732`, inositol monophosphatase 2).
- **Broader 17-protein Geyer plasma platelet panel:** Composite z-score difference in fibromyalgia is borderline (`t = +1.939, p = 0.0536`; Mann-Whitney `p = 0.1219`; panel-level enrichment Mann-Whitney `p = 0.0512`).
