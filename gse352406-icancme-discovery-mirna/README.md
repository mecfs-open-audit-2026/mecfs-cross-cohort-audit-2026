# Vahdani, Raj, Moreau et al. (`GSE352406`, Dec 2026) — Full Unfiltered Discovery miRNA Microarray Audit

- **Public GEO Discovery Array:** [`GSE352406`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352406) (released December 4, 2026; `N = 20` female plasma samples: `5` ME, `5` ME+POTS, `5` POTS, `5` HC; Agilent `GPL25134` `2,549` unfiltered human miRNAs).
- **Companion Validation qPCR Deposit:** [`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435) (`N = 137`; audited in [`icancme-2026-mirna/`](../icancme-2026-mirna/)).
- **Public Upstream Data (Auto-Downloaded Live, `~4 s` default; `~35 s` with `--include-raw-fe`):** `GSE352406_series_matrix.txt.gz` (`118 KB`), Zenodo `23896435` CSVs (`< 120 KB`), and optionally all `20` raw Agilent Feature Extraction files from NCBI GEO. Zero raw participant, GSM, or sample IDs are printed.

---

## Plain-English Summary

Before validating four circulating miRNAs (`hsa-miR-181a-5p`, `hsa-miR-452-3p`, `hsa-miR-5010-3p`, `hsa-miR-3940-3p`) by qPCR in `Zenodo 23896435`, Vahdani, Raj, Moreau et al. selected those four candidates from a 20-sample Agilent microarray discovery cohort (`GSE352406`, `2,549` miRNAs). Auditing the full unfiltered discovery matrix exposes four severe upstream defects: (1) **zero (`0 / 2,549`) miRNAs pass Benjamini–Hochberg FDR (`q < 0.05`)** in either the 4-group ANOVA (`min q = 0.1330`) or the 3-group Montreal-only ANOVA (`min q = 0.5088`), where the title biomarker `hsa-miR-181a-5p` sits at rank `#1,053 / 2,549` (`p = 0.364, q = 0.875`); (2) **100% of the `5` POTS discovery samples came from Calgary** and suffered a **10×–147× drop in real plasma miRNA yield** (`miR-23a-3p` median `1.02` vs `89–148`, `miR-16-5p` median `0.40` vs `187–400`, raw well-above-background probe rate `0.40%` vs `3.86%` in HC); (3) **quantile-normalizing near-empty Calgary arrays together with signal-rich Montreal arrays created a strong mathematical inversion (`Pearson r = -0.684, p < 1e-300`)**, pushing `48 / 50` top real plasma miRNAs down in POTS while pushing `424 / 500` noise-floor probes up—which turned **`hsa-miR-452-3p` (rank `#2,476 / 2,549`, negative raw background-subtracted signal in all four groups, `0%` well above background in `19/20` arrays)** into the apparent `#1` upregulated POTS marker; and (4) **`11 / 24` (`45.8%`) of discovery-vs-validation fold-change directions reverse sign** between `GSE352406` and `Zenodo 23896435`—including **`6 / 6` (`100%`) sign reversals for `hsa-miR-3940-3p`** and **`8 / 12` (`66.7%`) sign reversals across same-site Montreal contrasts**.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Across all `2,549` unfiltered miRNAs in `GSE352406`, `0 / 2,549` pass BH-FDR `q < 0.05` in 4-group ANOVA (`min q = 0.1330`) and `0 / 2,549` pass in 3-group Montreal-only ANOVA (`min q = 0.5088`). The four headline miRNAs have 4-group ANOVA `q = 0.250–0.505` (ranks `#23`, `#37`, `#57`, `#111`), and `hsa-miR-181a-5p` is null across Montreal (`p = 0.364, q = 0.875, rank #1,053`).
  - Quantile normalization across severely yield-imbalanced sites produces a genome-wide abundance-vs-fold-change inversion (`r = -0.6839, p < 1e-300`; `rho = -0.5396, p = 1.28e-192`): `48 / 50` top Montreal plasma miRNAs drop in Calgary POTS (`Wilcoxon p = 9.77e-14`), while `424 / 500` bottom noise probes rise (`p = 2.08e-62`).
  - Adjusting `hsa-miR-181a-5p` for the canonical plasma housekeeping marker `hsa-miR-23a-3p` renders every pairwise contrast non-significant (`p = 0.173–0.398`).
  - In the raw pre-quantile Agilent Feature Extraction files (`--include-raw-fe`), `hsa-miR-452-3p` has negative mean raw signal in all four groups (`HC -1.239`, `ME+POTS -0.288`, `ME -0.275`, `POTS -0.024`) with `0%` probes well above background in `19/20` arrays; `hsa-miR-5010-3p` has `0.0%` well above background across all `20/20` arrays; and `hsa-miR-181a-5p` has `0.0%` well above background in all `5` POTS and all `5` ME arrays.
  - Comparing `GSE352406` directly against `Zenodo 23896435` shows `11 / 24` (`45.8%`) sign reversals overall, `8 / 12` (`66.7%`) in same-site Montreal contrasts, and `6 / 6` (`100%`) for `hsa-miR-3940-3p`.
- **Remains open (not established by this check):**
  - Why the `5` Calgary POTS plasma samples yielded `~10×–147×` lower canonical plasma miRNA signal than the `15` Montreal samples (e.g., EDTA vs heparin/citrate tube type, freeze-thaw history, shipping/storage duration, or hemolysis/centrifugation protocol) cannot be determined from the GEO headers alone.
  - Prospective, single-protocol multi-site cohorts with balanced case-control collection at every site and spike-in RNA yield normalization would be required to test whether any circulating miRNA genuinely differentiates POTS, ME/CFS, and ME+POTS.

## Specific Questions for Authors / Reviewers

1. **Pre-analytical plasma yield drop in Calgary POTS:** Why did canonical plasma housekeeping and abundant miRNAs (`miR-23a-3p`, `miR-16-5p`, `miR-223-3p`, `miR-451a`) drop `25×–470×` and raw Agilent well-above-background detection drop `10×` (`0.40%` vs `3.86%`) specifically in the `5` Calgary POTS discovery samples?
2. **Quantile normalization of noise-floor probes (`hsa-miR-452-3p`):** Why was `hsa-miR-452-3p` selected as a candidate biomarker when its raw background-subtracted Agilent signal (`gProcessedSignal`) was negative in all four groups and `gIsWellAboveBG = 0` in `19 / 20` discovery arrays?
3. **Discovery-to-validation sign reversals:** Why did `hsa-miR-3940-3p` reverse direction in `6 / 6` pairwise contrasts (e.g., `-1.72 log2FC` down in discovery `POTS vs HC` vs `11.4×` up in qPCR validation) and why did `3 / 4` biomarkers (`miR-452-3p`, `miR-5010-3p`, `miR-3940-3p`) flip sign between discovery and validation in `ME+POTS vs ME`?

---

## Exact Numbers & Reproduction

| Diagnostic / QC Metric (`GSE352406`, `2,549` Unfiltered miRNAs) | Observed Value |
|---|---|
| `4`-group ANOVA BH-FDR `q < 0.05` survivors (`N = 20`) | **`0 / 2,549`** (`min q = 0.1330`) |
| `3`-group Montreal-only ANOVA BH-FDR `q < 0.05` survivors (`N = 15`) | **`0 / 2,549`** (`min q = 0.5088`; `miR-181a-5p` `p = 0.364, rank #1,053`) |
| Quantile-normalization inversion (`Montreal abundance` vs `Calgary-vs-Montreal log2FC`) | **`Pearson r = -0.6839` (`p < 1e-300`), `Spearman rho = -0.5396` (`p = 1.28e-192`)** |
| Top-50 abundant Montreal plasma miRNAs in Calgary POTS | **`48 / 50` DOWN** (`median -1.464 log2FC, Wilcoxon p = 9.77e-14`) |
| Bottom-500 noise-floor probes in Calgary POTS | **`424 / 500` UP** (`median +0.428 log2FC, Wilcoxon p = 2.08e-62`) |
| Raw pre-quantile `hsa-miR-452-3p` (`--include-raw-fe`) | Negative mean in `4/4` groups (`HC -1.239`, `POTS -0.024`); `0%` well-above-BG in `19/20` arrays |
| Discovery (`GSE352406`) vs qPCR Validation (`Zenodo 23896435`) sign flips | **`11 / 24` (`45.8%`) overall; `8 / 12` (`66.7%`) same-site; `6 / 6` (`100%`) `miR-3940-3p`** |

### Run

```bash
python gse352406-icancme-discovery-mirna/reproduce.py
# Optional: --include-raw-fe  (streams all 20 raw Agilent FE files, ~35 s)
# Optional: --cache-dir /path/to/cache
```
