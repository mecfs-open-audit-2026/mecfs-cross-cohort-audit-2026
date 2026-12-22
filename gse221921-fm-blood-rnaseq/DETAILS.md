# Mohapatra et al. (`GSE221921`, *Scientific Reports* 2024) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) (~20 s) from
`GSE221921_FM_ProcessedData.xlsx` (58 MB, 21,375 unique HGNC gene symbols in
FPKM; N = 189: 96 fibromyalgia vs 93 controls). Zero raw sample or accession
identifiers are embedded or printed. Research use only; not medical advice.

## 1. Metadata Attribution, Sex Imbalance, and Sex-Marker Concordance

- **Paper vs GEO text:** `"matched"` appears 0 times in `PMC10873305`, which
  writes `"96 fibromyalgia and 93 control cases"` and discloses the 91F/5M vs
  41F/52M split in Methods (50.7 percentage points, Fisher p = 3.47e-15), while
  containing 0 matches for `"covariate"`, `"adjusted for"`, or `"batch"`. The
  GEO series summary describes `"93 matched controls"` and `"two major
  fibromyalgia-associated expression signatures"` (44 and 31 patients), whereas
  the paper reports `"three"` subgroups (first group 43) and does not deposit
  subgroup labels.
- **Sex-marker check (`RPS4Y1`, `DDX3Y`, `KDM5D`, `UTY` vs `XIST`):** In 9 of
  189 libraries (4.8%), marker expression does not match annotated sex: 4
  annotated control males have `Y_mean` < 0.5 FPKM (median Y = 0.17, XIST = 9.4
  FPKM), and 5 annotated females (4 FM, 1 Ctrl) have `Y_mean` > 5.0 FPKM
  (median Y = 15.34, XIST = 138.1 FPKM: 2 with XIST < 5 and 3 with XIST >= 5).
  Five additional annotated females fall in 2 < `Y_mean` <= 5 FPKM, and 54 of
  132 annotated females show low-level 0.5–2.0 FPKM Y-gene signal. Thresholds
  were chosen after inspecting the distribution; annotation errors, mapping
  bleed, and cross-sample signal cannot be separated from the processed FPKM
  matrix. Excluding annotated females with `Y_mean` >= 2.0 leaves N = 122
  concordant females (83 FM vs 39 Ctrl).

## 2. Sample-Name Numbers and Unsupervised PCA

- **Sample-name numeric suffix:** Median 597.0 in FM vs 439.0 in Controls (rho
  = +0.380, MWU p = 1.87e-7; 5-fold CV AUC = 0.718 in N = 189, 0.759 in
  concordant females). Tracks `n_det_gt1` (rho = +0.574), `mt_pct` (rho =
  -0.543), and `erythroid` score (rho = +0.517). The deposit does not define
  what the integer represents.
- **Principal components:** Across all samples (PC1 = 26.1%, PC2 = 9.4%),
  within FM patients (PC1 = 24.5%, PC2 = 10.3%), and within controls (PC1 =
  26.8%, PC2 = 8.5%), leading axes track `tot_fpkm` (rho = +0.79 in FM, +0.85
  in Ctrl), `platelet` score (+0.80 FM, +0.71 Ctrl), and `n_det_gt1` (+0.80 FM,
  +0.84 Ctrl on PC2).

## 3. Full Covariate-Decomposed Differential Expression Table

Evaluated on 15,785 expressed genes (mean FPKM >= 1.0):

| Model Specification | Cohort N | BH-FDR < 0.05 | Median Effect Retained | Same Sign (Unadj Hits) | Effect r (All Genes) | % Genes p < 0.05 (p < 0.001) | Median SE Ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| `M0` All Unadjusted | 189 | 7,806 | 100.0% | 100.0% | 1.000 | 55.5% (4,492) | 1.000 |
| `M1` All + `CleanGenSex (Y < 2)` | 189 | 4,585 | 80.5% | 100.0% | 0.973 | 40.7% (2,030) | 1.103 |
| `M1+Lib` All + Sex + `nDet` + `totFPKM` | 189 | 5,567 | 77.4% | 99.0% | 0.941 | 46.1% (2,690) | 1.046 |
| `M1+Ord` All + Sex + `sample_num` | 189 | 4,188 | 75.2% | 99.9% | 0.941 | 40.2% (1,542) | 1.122 |
| `M1+Cell7` All + Sex + 7 cell scores | 189 | 731 | 37.7% | 86.5% | 0.709 | 21.4% (497) | 1.055 |
| `M2` All + Sex + Globin/Lib/Cell7 | 189 | 109 | 24.0% | 82.6% | 0.546 | 13.7% (198) | 1.049 |
| `M3` All + M2 + Order + Ribo + MT | 189 | 89 | 21.4% | 76.3% | 0.467 | 13.5% (197) | 1.109 |
| `F0` Concordant Female Unadjusted | 122 (83/39) | 5,177 | 100.0% | 100.0% | 1.000 | 44.1% (2,074) | 1.000 |
| `F_Lib` Concordant F (`nDet`+`totFPKM`) | 122 (83/39) | 3,446 | 75.1% | 100.0% | 0.948 | 35.4% (1,366) | 0.943 |
| `F_Ord` Concordant F (`sample_num`) | 122 (83/39) | 2,339 | 79.4% | 100.0% | 0.944 | 35.8% (671) | 1.053 |
| `F_Cell7` Concordant F (7 cell scores) | 122 (83/39) | 348 | 48.6% | 97.4% | 0.783 | 18.5% (315) | 0.965 |
| `F2` Concordant F + Globin/Lib/Cell7 | 122 (83/39) | 10 | 36.4% | 93.7% | 0.644 | 14.5% (179) | 0.949 |
| `F3` Concordant F + Cell7+Ord+Ribo+MT | 122 (83/39) | 1 (`ZNF827`) | 33.8% | 89.7% | 0.592 | 14.2% (198) | 0.985 |

Cross-validated classification: inside-fold residualized 5-fold CV AUC is 0.625
(all samples) and 0.687 (concordant females), compared with 0.882 and 0.818
unadjusted and 0.792 from QC plus cell scores alone.

## 4. Targeted Pathway and Gene Panel (N = 189, HC3 OLS)

Once cell-composition scores are included, the following pathway and marker
contrasts attenuate toward null:
- `CLEAR_Lysosomal`: M0 p = 2.59e-4, M2 p = 0.603, M3 p = 0.483.
- `ECM_Collagen`: M0 p = 1.84e-8, M3 p = 0.165.
- `ARHGDIB`: M0 p = 7.88e-4, M3 p = 0.743.
- `Neutrophil_Granule`: M0 p = 5.93e-7, M3 p = 0.062.
- `GC_NR3C1_Stress`: M3 p = 0.738; `IFN_I_ISG`: M3 p = 0.431; `Nuclear_OXPHOS`:
  M3 p = 0.824.
- `PROK2`, `S100A8`, `UGP2`, `NT5C2`, `DDIT4`, `FOXO1`, `SIGLEC10`: M3 p =
  0.073–0.847.
- `F13A1`: reverses sign from -0.424 (p = 0.0032) unadjusted to +0.240 (p =
  2.69e-4) after adjustment.
