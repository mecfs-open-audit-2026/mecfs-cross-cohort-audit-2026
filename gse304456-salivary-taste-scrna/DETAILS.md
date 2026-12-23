# Detailed Verification Tables: Jaishankar et al. (2026) (`GSE304456`)

Full technical output backing [README.md](README.md), recomputed directly from official
NCBI GEO [`GSE304456`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304456)
(`GSE304456_feature_README.txt` and all 12 `GSE304456_count_matrix_*.tsv.gz` files). Zero
raw `GSM` IDs, individual sample names, per-donor rows, or per-group min/max ranges are
printed anywhere. Research use only; not clinical advice.

## 1. Parse Plate-Row Layout and Aggregate Library-Depth Skew

- **Official GEO `GSE304456_feature_README.txt` plate assignment (observed, not inferred):**
  All 6 healthy control libraries were assigned to **Rows A–B** (6 HC, 0 LC-D) and all 6
  Long COVID libraries to **Rows C–D** (0 HC, 6 LC-D), giving an exact two-sided Fisher
  p = 0.002165 (2 / 924).
- **Control sourcing discrepancy:** The GEO series design line describes both groups as
  recruited with WETT taste testing, whereas published Results §2.2 and Methods §4.3 state
  verbatim that all 6 controls were archival cryopreserved pre-COVID saliva-bank samples.
- **Aggregate raw cell & UMI totals:** 23,703 raw cells (9,933 LC-D, 13,770 HC; overall
  median 304 genes/cell). Two high-depth control libraries supply 34.25% of raw HC cells
  and 65.29% of raw HC UMIs; Row A (3 control libraries) supplies 80.61% of raw HC UMIs.
  - At `>= 350` genes/cell (10,264 cells, median 578 genes): the top 2 control libraries
    supply 66.66% of HC cells and 79.29% of HC UMIs.
  - At `>= 400` genes/cell (8,852 cells, median 629 genes): the top 2 control libraries
    supply 69.42% of HC cells and 80.81% of HC UMIs.
- **Aggregate donor-level QC comparison (n = 6 vs 6; medians and IQRs only):**
  - Raw cells/donor: LC-D median 1,734.0 (IQR 1,214.8–2,029.0) vs HC 2,023.0
    (IQR 1,507.2–2,404.5); MWU p = 0.310, Welch p = 0.285.
  - Total UMIs/donor: LC-D median 742,562 (IQR 716,197–764,984) vs HC 948,812
    (IQR 590,665–1,579,144); MWU p = 0.937, Welch p = 0.271.
  - Median UMIs/cell: LC-D 365.5 (IQR 247.8–486.2) vs HC 273.0 (IQR 208.0–440.8);
    MWU p = 0.630, Welch p = 0.992.
  - Median genes/cell: LC-D 343.0 (IQR 235.2–440.6) vs HC 259.8 (IQR 203.5–407.9);
    MWU p = 0.699, Welch p = 0.990.

## 2. Cell-Level Pseudoreplication vs Donor-Level Pseudobulk DE (11 Matrices × 8 Methods)

Cell-level tie-corrected Wilcoxon tests on `log1p(CP10k)` treating individual cells as
independent replicates produce **2,882** genes at 5% BH-FDR across all 23,703 cells (6,758
at nominal p < 0.05) and **13,129** genes at 5% BH-FDR across the 10,264 cells with
`>= 350` genes/cell (14,061 at nominal p < 0.05).

At the donor level (n = 6 vs 6), Python Welch and Mann-Whitney tests on `log2(CPM+1)`
yield **0 of 19,527** genes at 5% BH-FDR across all 7 bulk/equalized matrices (minimum
Welch q = 0.628–0.995; minimum MWU q = 0.972–1.000). R `edgeR` and `limma` results across
all 11 matrices:

| Pseudobulk matrix | Gene filter (n genes) | `edgeR` QL rob (min q) | `edgeR` QL std (min q) | `edgeR` LRT (min q) | `limma-voom` (min q) | `limma-voomQW` (min q) | `limma-trend` (min q) | Passing gene(s) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| All raw cells | `filterByExpr` (15,618) | 1 (0.027) | 0 (0.149) | 1 (0.002) | 0 (0.183) | 0 (0.075) | 0 (0.992) | `OVOS1P` pseudogene |
| All raw cells | `tot >= 10` (19,527) | 1 (0.018) | 0 (0.136) | 1 (0.002) | 0 (0.208) | 0 (0.106) | 0 (0.999) | `OVOS1P` pseudogene |
| QC (`5-MAD, MT<=10%`) | `filterByExpr` (14,657) | 0 (0.079) | 0 (0.240) | 1 (0.015) | 0 (0.247) | 0 (0.176) | 0 (1.000) | `OVOS1P` (LRT only) |
| `>= 350` genes/cell | `filterByExpr` (12,681) | 0 (0.999) | 0 (0.878) | 0 (0.805) | 0 (0.772) | 0 (0.445) | 0 (1.000) | None |
| `>= 400` genes/cell | `filterByExpr` (12,095) | 0 (0.661) | 0 (0.918) | 0 (0.466) | 0 (0.761) | 0 (0.350) | 0 (0.995) | None |
| Equalized raw (1,076/donor) | `filterByExpr` (12,190) | 0 (0.204) | 0 (0.852) | 0 (0.052) | 0 (0.206) | 0 (0.103) | 0 (0.999) | None |
| Equalized raw (1,076/donor) | `tot >= 10` (19,527) | 0 (0.215) | 0 (0.976) | 0 (0.089) | 0 (0.330) | 0 (0.222) | 0 (0.999) | None |
| Equalized QC (852/donor) | `filterByExpr` (9,926) | 0 (1.000) | 0 (0.327) | 0 (0.999) | 0 (0.987) | 0 (0.946) | 0 (0.990) | None |
| Equalized QC (852/donor) | `tot >= 10` (19,527) | 0 (0.999) | 0 (0.203) | 0 (0.701) | 0 (0.986) | 0 (0.989) | 0 (0.441) | None |
| Equalized `>= 350g` (296/donor) | `filterByExpr` (6,071) | 0 (0.156) | 0 (0.496) | 0 (0.277) | 0 (0.893) | 0 (0.764) | 0 (0.445) | None |
| Equalized `>= 350g` (296/donor) | `tot >= 10` (19,527) | 0 (0.102) | 0 (0.849) | 0 (0.235) | 0 (0.992) | 0 (0.995) | 0 (0.723) | None |
| 4 clusters (`cluster_0..3`) | `filterByExpr` (757–2,974) | 0 (0.298–0.996) | 0 (0.574–0.996) | 0 (0.095–0.999) | 0 (0.143–0.994) | 0 (0.094–0.993) | 0 (0.824–0.991) | None |

`ENSG00000214776` (`OVOS1P`, a transcribed unprocessed pseudogene on chromosome 12) is the
sole hit on un-equalized raw/QC `edgeR` models and disappears completely once cell counts
per donor are equalized. Zero taste, epithelial, or immune genes pass 5% BH-FDR in any
model or filter.

## 3. Cluster Proportions (Sparse SVD-15 KMeans-4 on 9,006 `>= 350g` QC Cells)

| Cluster | LC-D donor mean | HC donor mean | Cell-level Fisher p | Donor MWU p (6 vs 6) | Donor Welch p (6 vs 6) |
|---|---:|---:|---:|---:|---:|
| Cluster 0 | 27.5% | 28.9% | 2.23e-01 | 0.699 | 0.756 |
| Cluster 1 | 16.3% | 15.8% | 9.01e-03 | 1.000 | 0.952 |
| Cluster 2 | 42.7% | 38.7% | 5.75e-20 | 0.589 | 0.584 |
| Cluster 3 | 13.5% | 16.6% | 2.42e-24 | 0.699 | 0.508 |

## 4. Focal Headline Markers, Bitter Receptors (`TAS2R*`), and Official HGNC Identity

### Detected `TAS2R*` Bitter-Taste Receptors (2 of ~25 Present in Deposited Matrices)

- `TAS2R14`: 1,226 UMIs (446 LC-D, 780 HC; 4.53% of cells); donor CPM LC-D median 107.4
  (IQR 98.0–111.6) vs HC median 96.2 (IQR 94.3–99.2); Welch p = 0.691, MWU p = 0.589.
- `TAS2R1`: 454 UMIs (147 LC-D, 307 HC; 1.76% of cells); donor CPM LC-D median 34.1
  (IQR 30.4–35.7) vs HC median 37.7 (IQR 34.7–41.6); Welch p = 0.324, MWU p = 0.310.
- All other ~23 `TAS2R*` bitter receptors (including `TAS2R38`) are absent from the
  deposited 19,527-gene matrices.

### Focal Genes Reported in `PMC13072927` (Cell-Level vs Donor Pseudobulk)

| Gene | Cell-level QC Wilcoxon p | Donor `log2(CPM+1)` diff | Donor Welch p | Donor MWU p | `edgeR` QL `logFC` (all) | `edgeR` QL p / q |
|---|---:|---:|---:|---:|---:|---|
| `PATJ` (sole reported up DEG) | 1.38e-06 | +0.059 | 0.895 | 0.818 | -0.226 | 0.602 / 0.9998 |
| `TAS1R1` (umami, HGNC:14448) | 0.935 | +0.221 | 0.408 | 0.485 | +0.075 | 0.701 / 0.9998 |
| `TAS1R2` (sweet, HGNC:14905) | 0.621 | +0.532 | 0.092 | 0.132 | +0.164 | 0.452 / 0.9998 |
| `CD36` (scavenger, HGNC:1663) | 0.867 | +0.122 | 0.220 | 0.240 | +0.093 | 0.342 / 0.9998 |
| `TLR2` | 0.834 | +0.421 | 0.103 | 0.132 | +0.352 | 0.215 / 0.9998 |
| `TLR4` | 0.606 | +0.299 | 0.351 | 0.589 | +0.265 | 0.349 / 0.9998 |
| `TP63` | 0.709 | +0.111 | 0.360 | 0.485 | +0.098 | 0.341 / 0.9998 |
| `ITGA6` | 0.322 | +0.123 | 0.190 | 0.132 | +0.070 | 0.433 / 0.9998 |
| `SNAP25` | 0.284 | -0.032 | 0.836 | 1.000 | -0.078 | 0.522 / 0.9998 |
| `GAD1` | 0.793 | +0.353 | 0.273 | 0.310 | +0.067 | 0.730 / 0.9998 |
| `DSG1` | 0.608 | -0.164 | 0.494 | 0.699 | -0.163 | 0.482 / 0.9998 |

## 5. Exact Statistical Power Bounds for n = 6 vs 6 (Two-Sided t-Test, df = 10)

| Significance threshold | Minimum detectable effect (80% power, Cohen's d) | Power at d = 0.8 | Power at d = 1.0 |
|---|---:|---:|---:|
| Nominal alpha = 0.05 | 1.80 | 24.1% | 34.7% |
| Moderate alpha = 0.005 | 2.63 | 4.7% | 8.2% |
| BH-typical alpha = 1e-4 | 4.32 | 0.2% | 0.4% |
| Bonferroni (0.05 / 15,618) | 6.31 | 0.0% | 0.0% |

Absence of donor-level genome-wide DE at 6 versus 6 donors does not prove the absence of
modest or moderate biological differences; it shows the scRNA-seq cohort cannot support
the reported 172 DEGs or cluster-proportion claims.
