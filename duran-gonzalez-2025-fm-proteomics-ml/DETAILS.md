# Durán-González et al. (2025, PRIDE `PXD059894` Proteomics & ML) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed directly by `reproduce.py` from `raw_data_proteomics.xlsx` and `checksum.txt` in PRIDE `PXD059894` (`PMC12528038`). Zero individual sample IDs or subject-to-well mappings are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12528038`) discloses | Independent verification on `PXD059894` | Assessment |
|---|---|---|---|
| Cohort filtering (`250 -> 242`) | Disclosed 250 profiled participants narrowed to 199 FM + 43 Ctrl (`n = 242`) after excluding 7 incomplete questionnaires and 1 missing stool sample | Exact Perseus `Difference`, `t`, and `p` reconstruction (`max abs err = 1.7e-4`) confirms `206 FM vs 44 Ctrl` (`n = 250`) across `319` proteins (`SEL DATA`: `617`; `2pepts`: `440`). | Exact match |
| Pre-CV selection & validation-AUC early stopping | Verbatim Methods describe selecting `p < 0.05` markers and `[0, 1]` scaling before 10×5 CV and training a 4-layer MLP with validation-AUC early stopping (`patience = 250`) | On completely scrambled random labels, this exact protocol yields mean `AUC = 0.757` (L2, 10 perms, range `0.682–0.817`) and `0.815` (MLP val-stop, 5 perms, range `0.760–0.872`) vs paper's `0.77`. | Double ML leakage confirmed |
| Clean nested CV & plate-matched CV | Not reported | Strictly nested 10×5 CV yields `0.550–0.664` on raw/in-fold-imputed matrices (`0.653–0.694` on pre-imputed Perseus 319; 5-fold L2 200-perm `p = 0.045`), falling to `0.545 ± 0.106` within matched even plate rows (`42 Ctrl vs 78 FM`). | Sharp drop after removing leakage & plate geometry |
| MS run order vs sample number & 96-well layout | Not disclosed (what numeric sample IDs `1..300` encode is not stated) | `checksum.txt` (250 `.d.RAW` Bruker runs 6219–6480 across plates `T1`: 96, `T2`: 96, `T3`: 58) confirms MS plates (chi2 p = 0.780) and run sequence (MWU p = 0.329) were balanced. Instead, numeric sample IDs (Ctrl med 238.0 vs FM 138.5, p = 6.73e-8, ID-alone AUC = 0.759) track Table 3 (within-Ctrl rho = -0.624, p = 2.3e-4), and 40/44 controls vs 0/206 FM sit in even-row edge wells (cols 1, 2, 3, 12). | Confounded by sample number & plate-edge geometry |
| Multiple testing & Table 3 pre-analytical markers | Reported 30 proteins at unadjusted `p < 0.05` in Table 3 (without FDR, unlike stool DESeq2); Discussion linked desmogleins (`DSG1` and `DSG2`) to intestinal barrier tissues | Unadjusted BH-FDR gives `4/319` Student-t (`q = 0.0473`: `CO8G`, `FA10`, `PRG4`, `PSB3`) and `3/319` MWU (`q = 0.0366`: `CO8G`, `FA10`, `DSG1`), dropping to `0/319` under Welch t-test (`min q = 0.1815`) or sample-number adjustment (`min q = 0.1966`; `0.0577` using within-FM slope only). `8–10/30` Table 3 proteins are epidermal/skin or intracellular lysis/platelet markers; 4 Table 3 entries (`IGKC`, `INVO`, `DOPO`, `K1C23`) are `p >= 0.05` in `n = 250`. | Test-sensitive FDR; high pre-analytical marker share |
| Stool 16S metagenomics (`HRA009721`) | Reported 19 DESeq2 `padj < 0.05` taxa and `AUC = 0.78` (stool) / `0.85` (combined) | Raw stool reads (`HRA009721`) were **not** audited here; note only that stool and combined ML models used the same leaked workflow. | Scope boundary |

## 2. Proteins Reaching Unadjusted 5% BH-FDR (Student's t-Test or Mann-Whitney U)

| Accession | Entry | Student t BH q | MWU BH q | Welch p | MWU p | Median Ctrl vs FM | Raw zero rate (FM / Ctrl) | In Table 3? |
|---|---|---:|---:|---:|---:|---|---:|---|
| `P07360` | `CO8G_HUMAN` | 0.0473 | 0.0366 | 0.00114 | 0.00026 | 13.08 vs 12.85 | 0.0% / 0.0% | Yes |
| `P00742` | `FA10_HUMAN` | 0.0473 | 0.0366 | 0.00185 | 0.00032 | 10.13 vs 9.19 | 3.9% / 0.0% | Yes |
| `Q02413` | `DSG1_HUMAN` *(epidermal)* | 0.1684 | 0.0366 | 0.00306 | 0.00034 | 13.28 vs 12.65 | 2.9% / 0.0% | Yes |
| `Q92954` | `PRG4_HUMAN` *(low-outlier driven)* | 0.0473 | 0.9667 | 0.03084 | 0.80320 | 14.52 vs 14.55 | 0.5% / 4.5% | Yes |
| `P49720` | `PSB3_HUMAN` *(65% missing in FM)* | 0.0473 | 0.2042 | 0.00882 | 0.01108 | 7.25 vs 6.44 | 64.6% / 43.2% | No |

## 3. Complete Leaked vs. Strictly Nested 10×5 Cross-Validation Table

| Protocol / Matrix / Classifier | Mean AUC | SD | Notes |
|---|---:|---:|---|
| **Leaked paper workflow — REAL labels (L2, `k = 46`)** | 0.7921 | 0.0681 | Pre-CV `p < 0.05` + full-data `[0, 1]` scaling |
| **Leaked paper workflow — REAL labels (4-layer MLP val-stop)** | 0.8257 | — | Paper published proteomics `AUC = 0.77` |
| **Leaked paper workflow — SCRAMBLED labels (L2, 10 perms)** | 0.7571 | — | Range `0.6818–0.8173` on random labels |
| **Leaked paper workflow — SCRAMBLED labels (MLP val-stop, 5 perms)** | 0.8146 | — | Range `0.7602–0.8719` (exceeds paper's `0.77`) |
| Clean nested CV — Raw 319 non-imputed (`HistGB` native NaN, raw log2) | 0.5501 | 0.0896 | Zero pre-CV imputation or scaling |
| Clean nested CV — Raw 319 non-imputed (`HistGB`, per-sample median-norm) | 0.5810 | 0.0890 | Zero cross-sample leakage |
| Clean nested CV — Raw 319 in-fold median imputed (`Nested L2`) | 0.6375 | 0.0889 | In-fold imputation + inner-tuned C |
| Clean nested CV — Raw 319 in-fold median imputed (`Random Forest`) | 0.6289 | 0.0909 | In-fold imputation |
| Clean nested CV — Raw 440 2-peptide matrix (`Nested L2`) | 0.6347 | 0.1008 | `log2(x + 1)` |
| Clean nested CV — Raw 617 full matrix (`Nested L2`) | 0.6640 | 0.1105 | `log2(x + 1)` |
| Clean nested CV — Perseus 319 pre-imputed (`Nested L2` Standard / `RobustScaler` / Quantile) | 0.6543 / 0.6558 / 0.6530 | 0.080–0.088 | Uses authors' pre-imputed Perseus table |
| Clean nested CV — Perseus 319 pre-imputed (`Random Forest` / `Linear SVM` / `PLS-DA`) | 0.6938 / 0.6533 / 0.6556 | 0.081–0.090 | 5-fold L2 200-perm `p = 0.0448` (`obs = 0.625`) |
| Clean nested CV — Matched even rows only (`42 Ctrl vs 78 FM`, `Nested L2`) | 0.5452 | 0.1058 | Removes odd-vs-even row imbalance |
| Clean nested CV — Matched edge cols only (`41 Ctrl vs 42 FM`, `Nested L2`) | 0.5940 | 0.1320 | Removes edge-vs-interior column imbalance |
| Benchmark — Numeric sample ID alone (`1..300`, no proteins) | 0.7594 | — | Matches the paper's `0.77` proteomics model |

## 4. Table 3 Pre-Analytical Marker Inventory (`8–10` of `30` Proteins)

- **Epidermal / skin proteins (5):** `K1C23` (`Q9C075`, keratin 23), `INVO` (`P07476`, involucrin), `CASPE` (`P31944`, caspase-14), `DSG1` (`Q02413`, epidermal desmoglein-1 — discussed alongside `DSG2` as a barrier-tissue desmosomal protein), and `LX12B` (`O75342`, epidermis-type lipoxygenase 3).
- **Intracellular lysis, cytoskeletal, and platelet markers (5, plus neutrophil/skin `S10A8`):** `ACTB` (`P60709`, cytoplasmic actin), `ITB3` (`P05106`, platelet integrin beta-3 / GPIIIa), `G3P` (`P04406`, GAPDH), `PSA7` (`O14818`, proteasome subunit alpha-7), and `IMPA2` (`O14732`, inositol monophosphatase 2).
- **Broader 17-protein Geyer plasma platelet panel:** Composite z-score elevation in fibromyalgia is borderline (`t = +1.939, p = 0.0536`; Mann-Whitney `p = 0.1219`; panel-level enrichment Mann-Whitney `p = 0.0512`).
