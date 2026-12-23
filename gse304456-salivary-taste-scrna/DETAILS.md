# Detailed Verification Tables: Jaishankar et al. (2026) (`GSE304456`)

Full technical output backing [README.md](README.md), recomputed directly from NCBI GEO
[`GSE304456`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304456)
(`GSE304456_feature_README.txt` and all 12 `GSE304456_count_matrix_*.tsv.gz` files). Zero
raw `GSM` IDs, individual sample names, per-donor rows, specific control-library/row
totals, or per-group min/max ranges are printed anywhere. Figures marked with an asterisk
(`*`) come from a separate independent re-derivation on `GSE304456` outside
`reproduce.py`. Research use only; not clinical advice.

## 1. Plate-Row Listing in README, Deposit Cutoff, and Aggregate Depth Unevenness

- **Cell-count scope:** The paper reports 8,472 cells (3,756 LC-D and 4,716 healthy),
  7,321 after quality control, and cites no GEO accession. The `GSE304456` deposit
  contains 23,703 barcodes (9,933 LC-D, 13,770 HC; overall median 304 genes/cell) across
  19,527 genes; the paper's cell set, gene list, and clusters were not reproduced.
- **Exact 100-count deposit cutoff:** Across all 19,527 deposited genes, the smallest
  pooled UMI count is exactly 100, indicating that deposited matrices were cut at 100
  pooled counts (genes without rows in the deposit sit below that cutoff or were removed).
- **Submitter `GSE304456_feature_README.txt` plate-row listing:** Controls are listed in
  Rows A–B (all 6 controls) and Long COVID patients in Rows C–D (all 6 Long COVID donors) of the plate
  named in the deposit's README. Loading samples in group order is an ordinary
  explanation, and whether plate row affects expression is not shown here.
- **Control sourcing & taste-testing note:** Controls were cryopreserved cells from
  pre-COVID saliva-bank samples; patients' cells were also frozen at −80 °C, so the
  groups differ in collection period and storage time. The GEO series record states that
  both groups underwent taste testing, whereas Methods describe taste testing only for
  patients (the paper does not say whether control donors were taste-tested).
- **Aggregate sequencing-depth unevenness:** Sequencing depth is very uneven among
  controls: most control counts (two thirds to four fifths, depending on the filter) come
  from a minority of control samples (65.3% of raw control UMIs, 79.3%–80.8% at `>= 350`
  to `>= 400` genes per cell, and 69.7% once upper QC filters are applied; 68%–71% across
  paper-like filters). In paper-like filtered cells, median genes per cell are similar
  between groups (LC-D / HC ratio 0.96; 0.86 to 1.07*).
- **Aggregate donor-level QC comparison (n = 6 vs 6; medians and IQRs only):**
  - Raw cells/donor: LC-D median 1,734.0 (IQR 1,214.8–2,029.0) vs HC 2,023.0
    (IQR 1,507.2–2,404.5); MWU p = 0.310, Welch p = 0.285.
  - Total UMIs/donor: LC-D median 742,562 (IQR 716,197–764,984) vs HC 948,812
    (IQR 590,665–1,579,144); MWU p = 0.937, Welch p = 0.271.
  - Median UMIs/cell: LC-D 365.5 (IQR 247.8–486.2) vs HC 273.0 (IQR 208.0–440.8);
    MWU p = 0.630, Welch p = 0.992.
  - Median genes/cell: LC-D 343.0 (IQR 235.2–440.6) vs HC 259.8 (IQR 203.5–407.9);
    MWU p = 0.699, Welch p = 0.990.

## 2. Cell-Level Pseudoreplication (with 462-Split Control) vs Donor-Level Pseudobulk DE

Cell-level tie-corrected Wilcoxon tests on `log1p(CP10k)` treating individual cells as
independent replicates flag **2,882** genes at 5% BH-FDR across all 23,703 barcodes
(6,758 at p < 0.05) and **13,129** genes at 5% BH-FDR across the 10,264 cells with
`>= 350` genes/cell (14,061 at p < 0.05). In an independent shuffled-donor control across
all 462 unique splits of the 12 donors in a paper-like cell set*, per-cell tests gave
medians of 3 to 585 flagged genes depending on the threshold rule (unstated in the paper),
and under every rule tried at least 21% of random splits produced at least as many genes
as the real grouping (no rule reproduced 171 down and 1 up).

At the donor level (n = 6 vs 6), Python Welch and Mann-Whitney tests on `log2(CPM+1)`
yield **0 of 19,527** genes at 5% BH-FDR across all 8 bulk and equalized matrices
(minimum Welch q = 0.628–0.995; minimum MWU q = 0.972–1.000). R `edgeR` and `limma`
results across all 12 matrices:

| Pseudobulk matrix | Gene filter (n genes) | `edgeR` QL rob (min q) | `edgeR` QL std (min q) | `edgeR` LRT (min q) | `limma-voom` (min q) | `limma-voomQW` (min q) | `limma-trend` (min q) | Passing gene(s) |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| All raw barcodes | `filterByExpr` (15,618) | 1 (0.027) | 0 (0.149) | 1 (0.002) | 0 (0.183) | 0 (0.075) | 0 (0.992) | `OVOS1P` pseudogene |
| All raw barcodes | `tot >= 10` (19,527) | 1 (0.018) | 0 (0.136) | 1 (0.002) | 0 (0.208) | 0 (0.106) | 0 (0.999) | `OVOS1P` pseudogene |
| QC (`5-MAD, MT<=10%`) | `filterByExpr` (14,657) | 0 (0.079) | 0 (0.240) | 1 (0.015) | 0 (0.247) | 0 (0.176) | 0 (1.000) | `OVOS1P` (LRT only) |
| `>= 350` genes/cell | `filterByExpr` (12,681) | 0 (0.999) | 0 (0.878) | 0 (0.805) | 0 (0.772) | 0 (0.445) | 0 (1.000) | None |
| `>= 400` genes/cell | `filterByExpr` (12,095) | 0 (0.661) | 0 (0.918) | 0 (0.466) | 0 (0.761) | 0 (0.350) | 0 (0.995) | None |
| `>= 400g` + upper QC | `filterByExpr` (10,320) | 0 (0.499) | 1 (0.044) | 0 (0.253) | 0 (0.715) | 0 (0.476) | 0 (0.993) | 1 gene (QL std only) |
| Equalized raw (1,076/donor) | `filterByExpr` (12,190) | 0 (0.204) | 0 (0.852) | 0 (0.052) | 0 (0.206) | 0 (0.103) | 0 (0.999) | None |
| Equalized raw (1,076/donor) | `tot >= 10` (19,527) | 0 (0.215) | 0 (0.976) | 0 (0.089) | 0 (0.330) | 0 (0.222) | 0 (0.999) | None |
| Equalized QC (852/donor) | `filterByExpr` (9,926) | 0 (1.000) | 0 (0.327) | 0 (0.999) | 0 (0.987) | 0 (0.946) | 0 (0.990) | None |
| Equalized QC (852/donor) | `tot >= 10` (19,527) | 0 (0.999) | 0 (0.203) | 0 (0.701) | 0 (0.986) | 0 (0.989) | 0 (0.441) | None |
| Equalized `>= 350g` (296/donor) | `filterByExpr` (6,071) | 0 (0.156) | 0 (0.496) | 0 (0.277) | 0 (0.893) | 0 (0.764) | 0 (0.445) | None |
| Equalized `>= 350g` (296/donor) | `tot >= 10` (19,527) | 0 (0.102) | 0 (0.849) | 0 (0.235) | 0 (0.992) | 0 (0.995) | 0 (0.723) | None |
| 4 clusters (`cluster_0..3`) | `filterByExpr` (757–2,974) | 0 (0.298–0.996) | 0 (0.574–0.996) | 0 (0.095–0.999) | 0 (0.143–0.994) | 0 (0.094–0.993) | 0 (0.824–0.991) | None |

No gene is stably different at the donor level; isolated single hits depend on the count
model and cell set. In an independent check across four models, three cell sets, two
gene filters, and five equal-cell draws*, count models flagged at least one gene in
30%–33% of random donor splits.

## 3. Cluster Proportions (Our Own Sparse SVD-15 KMeans-4 on 9,006 `>= 350g` QC Cells)

The paper's own clusters were not rebuilt. In our own k-means clustering:

| Cluster | LC-D donor mean | HC donor mean | Cell-level Fisher p | Donor MWU p (6 vs 6) | Donor Welch p (6 vs 6) | Donor MDE80 (pp) |
|---|---:|---:|---:|---:|---:|---:|
| Cluster 0 | 27.5% | 28.9% | 2.23e-01 | 0.699 | 0.756 | 13.7 |
| Cluster 1 | 16.3% | 15.8% | 9.01e-03 | 1.000 | 0.952 | 25.5 |
| Cluster 2 | 42.7% | 38.7% | 5.75e-20 | 0.589 | 0.584 | 21.9 |
| Cluster 3 | 13.5% | 16.6% | 2.42e-24 | 0.699 | 0.508 | 13.7 |

- **462-split shuffled-donor control:** cell-level chi-square tests flag a median of 4/4
  clusters at p < 0.05 (mean 3.42/4) across all 462 unique splits of the 12 donors here
  (median 3/4 in independent clustering*), matching the real grouping's 3/4.
- **Detectable shift bound:** at 6 vs 6 donors, 80% detectable shifts span 14 to 26
  percentage points here (6 to 27 percentage points in independent clustering*), so
  shifts under about 20 percentage points in larger clusters could be missed.

## 4. Focal Headline Markers, Five Printed-Percentage Genes, Bitter Receptors (`TAS2R*`), and HGNC

### `TAS2R*` Bitter-Taste Receptors With Rows in the Deposited Matrices (2 of ~25)

- `TAS2R14`: 1,226 UMIs (446 LC-D, 780 HC; 4.53% of cells); donor CPM LC-D median 107.4
  (IQR 98.0–111.6) vs HC median 96.2 (IQR 94.3–99.2); Welch p = 0.691, MWU p = 0.589.
- `TAS2R1`: 454 UMIs (147 LC-D, 307 HC; 1.76% of cells); donor CPM LC-D median 34.1
  (IQR 30.4–35.7) vs HC median 37.7 (IQR 34.7–41.6); Welch p = 0.324, MWU p = 0.310.
- The other ~23 `TAS2R*` bitter receptors (including `TAS2R38`) have no rows in the
  deposited 19,527-gene matrices; because the smallest pooled count across all deposited
  genes is exactly 100, they sit below a 100-count cutoff or were removed rather than
  necessarily being unexpressed.

### Focal Genes Reported in `PMC13072927` (Cell-Level vs Donor Pseudobulk)

| Gene | Cell-level QC Wilcoxon p | All-barcode donor `log2(CPM+1)` (Welch / MWU p) | `ge400_qc` `limma-voom` log2FC (95% CI) | Independent paper-like log2FC (95% CI)* | Implied log2 change (computed from printed %) |
|---|---:|---|---|---|---|
| `PATJ` (sole reported up DEG) | 1.38e-06 | +0.059 (0.895 / 0.818) | +0.20 (-0.58 to +0.99) | -0.14 (-0.63 to +0.35) | Up |
| `TAS1R1` (umami, HGNC:14448) | 0.935 | +0.221 (0.408 / 0.485) | +0.18 (-0.36 to +0.72) | +0.33 (-0.25 to +0.91) | -0.72 |
| `TAS1R2` (sweet, HGNC:14905) | 0.621 | +0.532 (0.092 / 0.132) | +0.30 (-0.24 to +0.84) | +0.56 (-0.02 to +1.13) | -0.67 |
| `CD36` (fatty-acid/scavenger, HGNC:1663) | 0.867 | +0.122 (0.220 / 0.240) | +0.13 (-0.10 to +0.36) | +0.13 (-0.12 to +0.38) | -0.55 |
| `SNAP25` | 0.284 | -0.032 (0.836 / 1.000) | -0.07 (-0.38 to +0.23) | -0.10 (-0.43 to +0.23) | -0.63 |
| `GAD1` | 0.793 | +0.353 (0.273 / 0.310) | +0.19 (-0.33 to +0.71) | +0.23 (-0.35 to +0.82) | -0.72 |
| `TLR2` (paper reduction is RT-qPCR) | 0.834 | +0.421 (0.103 / 0.132) | -0.07 (-0.86 to +0.71) | — | — |
| `TLR4` (paper reduction is RT-qPCR) | 0.606 | +0.299 (0.351 / 0.589) | +0.38 (-0.33 to +1.09) | — | — |
| `TP63` | 0.709 | +0.111 (0.360 / 0.485) | +0.16 (-0.09 to +0.41) | — | — |
| `ITGA6` | 0.322 | +0.123 (0.190 / 0.132) | +0.09 (-0.12 to +0.31) | — | — |
| `DSG1` | 0.608 | -0.164 (0.494 / 0.699) | +0.06 (-0.55 to +0.67) | — | — |

The values `-0.72`, `-0.67`, `-0.55`, `-0.63`, and `-0.72` are implied log2 changes
computed from the paper's printed percentages (not printed directly in the paper). All
five implied reductions (`TAS1R1`, `TAS1R2`, `CD36`, `SNAP25`, `GAD1`) lie outside both
the `ge400_qc` `limma-voom` intervals and the independent paper-like intervals* (and
remain outside under leave-one-out checks*); on detection percentages per person, the
implied sizes are outside the intervals for all five genes in paper-like cells and inside
for all five when all barcodes are used*. Caution: none of ten cell selections reproduced
the paper's exact cell list or cell percentages, so this compares the deposit with the
paper rather than re-running the paper's exact filter; only 2–3 of 12 named genes shift
in the reported direction per donor, with no clear evidence of an opposite shift either
(random splits give as large a mean shift 2%–11% of the time*). Note also that the
abstract, not the body text, ties `TAS1R1`, `TAS1R2`, and `CD36` to bitter perception;
the body calls them Type II taste cell markers.

## 5. Statistical Power Bounds (Analytical t-Test vs Empirical Spike-In Power)

Analytical two-sided t-test bounds for n = 6 vs 6 (df = 10):

| Significance threshold | Minimum detectable effect (80% power, Cohen's d) | Power at d = 0.8 | Power at d = 1.0 |
|---|---:|---:|---:|
| Nominal alpha = 0.05 | 1.80 | 24.1% | 34.7% |
| Moderate alpha = 0.005 | 2.63 | 4.7% | 8.2% |
| BH-typical alpha = 1e-4 | 4.32 | 0.2% | 0.4% |
| Bonferroni (0.05 / 15,618) | 6.31 | 0.0% | 0.0% |

In standardised units only very large differences were detectable; a **two-fold** change
in a typical gene was found in **59–92%** of spike-in trials (**94%–100%** for
three-fold changes) and a **1.5-fold** change in **7–32%** (one derivation)*.

Unassessed arms (not deposited on GEO or outside this audit): RT-qPCR (including `TLR2`
and `TLR4`), immunofluorescence staining, flow cytometry, the full 172-gene supplementary
table, doublet detection, and raw sequencing reads.
