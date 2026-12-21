# Vahdani, Raj, Moreau et al. (`GSE352406`, Dec 2026) — Full Unfiltered Discovery miRNA Microarray Audit

- **Public GEO Discovery Array:** [`GSE352406`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352406) (released December 4, 2026; `N = 20` female plasma samples: `5` ME, `5` ME+POTS, `5` POTS, `5` HC; Agilent `GPL25134` `2,549` unfiltered human miRNAs).
- **Companion Validation qPCR Deposit:** [`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435) (`N = 137`; audited in [`icancme-2026-mirna/`](../icancme-2026-mirna/)).
- **Public Upstream Data (Auto-Downloaded Live, `~4 s` default; `~35 s` with `--include-raw-fe`):** `GSE352406_series_matrix.txt.gz` (`118 KB`), Zenodo `23896435` CSVs (`< 120 KB`), and optionally all `20` raw Agilent Feature Extraction files from NCBI GEO. Zero raw participant, GSM, or sample-title suffixes are printed.

---

## Plain-English Summary

Before validating four circulating miRNAs (`hsa-miR-181a-5p`, `hsa-miR-452-3p`, `hsa-miR-5010-3p`, `hsa-miR-3940-3p`) by qPCR in `Zenodo 23896435`, Vahdani, Raj, Moreau et al. selected those four candidates from a 20-sample Agilent microarray discovery screen (`GSE352406`, `2,549` miRNAs). Auditing the full unfiltered discovery matrix and raw Feature Extraction files highlights four concrete upstream properties: (1) **as expected at `n = 5` per group, no miRNA (`0 / 2,549`) passes Benjamini–Hochberg FDR (`q < 0.05`)** in either the 4-group ANOVA (`min q = 0.1330`) or the 3-group `EM-/TEM-` ANOVA (`min q = 0.5088`, where `hsa-miR-181a-5p` sits at rank `#1,053 / 2,549`, `p = 0.364, q = 0.875`); the array served as a discovery screen to nominate qPCR candidates; (2) **all `5 / 5` POTS arrays (which carry a distinct sample-title format; collection site is not given in GEO) show a sharp drop in abundant plasma miRNA intensities** (`miR-23a-3p` median `1.02` vs `89–148`, `miR-16-5p` median `0.40` vs `187–400`, raw well-above-background probe median `0.44%` vs `3.92%` in HC), while **raw well-above-background signal is also several-fold lower in ME (`median 0.65%`) and ME+POTS (`median 1.20%`) than in controls (`3.92%`) and varies roughly tenfold within groups** (`HC 0.47%–7.98%`, `ME 0.50%–5.49%`, `POTS 0.09%–0.59%`); (3) **quantile-normalizing the five low-yield POTS arrays together with the fifteen higher-yield `EM-/TEM-` arrays creates a strong abundance-vs-fold-change inversion** (`r = -0.684` overall; non-circular disjoint correlation **`r(HC mean, POTS − ME) = -0.653`** vs **`-0.032`** for `ME+POTS − ME`), pushing `48 / 50` top abundant plasma miRNAs down in POTS while shifting `424 / 500` low-signal probes up — which **produces an apparent increase of `hsa-miR-452-3p` (abundance rank `#2,476 / 2,549`, negative raw background-subtracted signal in all four groups, `0%` well above background in `19/20` arrays)**; and (4) **`11 / 24` (`45.8%`) of discovery-vs-validation fold-change directions reverse sign** between `GSE352406` and `Zenodo 23896435`, including **`6 / 6` (`100%`) sign reversals for `hsa-miR-3940-3p`** and **`8 / 12` (`66.7%`) sign reversals across the three `EM-/TEM-` contrasts**.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Across all `2,549` unfiltered miRNAs in `GSE352406`, `0 / 2,549` pass BH-FDR `q < 0.05` in 4-group ANOVA (`min q = 0.1330`) and `0 / 2,549` pass in 3-group `EM-/TEM-` ANOVA (`min q = 0.5088`). The four headline miRNAs have 4-group ANOVA `q = 0.250–0.505` (ranks `#23`, `#37`, `#57`, `#111`), and `hsa-miR-181a-5p` is null across the three `EM-/TEM-` groups (`p = 0.364, q = 0.875, rank #1,053`).
  - Quantile normalization across severely yield-imbalanced arrays produces an abundance-vs-fold-change inversion specific to the five POTS arrays: `Pearson r = -0.6839` (`Spearman rho = -0.5396`) across all arrays, confirmed on **disjoint** arrays as **`r(HC mean, POTS − ME) = -0.6533`** versus **`r(HC mean, ME+POTS − ME) = -0.0320`** (no independence `p`-value is claimed because the `2,549` probes are correlated): `48 / 50` top abundant `EM-/TEM-` plasma miRNAs drop in POTS (`median -1.464 log2FC`), while `424 / 500` bottom low-signal probes rise (`median +0.428 log2FC`).
  - Adjusting `hsa-miR-181a-5p` for the canonical plasma housekeeping marker `hsa-miR-23a-3p` renders every pairwise contrast non-significant (`p = 0.173–0.398`).
  - In the raw pre-quantile Agilent Feature Extraction files (`--include-raw-fe`), raw well-above-background detection is lowest in POTS (`median 0.44%`, range `0.09%–0.59%`; mean `0.40%`), also substantially reduced in ME (`median 0.65%`, range `0.50%–5.49%`) and ME+POTS (`median 1.20%`, range `0.50%–3.50%`) compared with HC (`median 3.92%`, range `0.47%–7.98%`; mean `3.86%`). On those raw arrays, `hsa-miR-452-3p` has negative mean raw background-subtracted signal in all four groups (`HC -1.239`, `ME+POTS -0.288`, `ME -0.275`, `POTS -0.024`) with `0%` probes well above background in `19/20` arrays; `hsa-miR-5010-3p` has `0.0%` well above background across all `20/20` arrays; and `hsa-miR-181a-5p` has `0.0%` well above background in all `5` POTS and all `5` ME arrays.
  - Comparing `GSE352406` directly against `Zenodo 23896435` shows `11 / 24` (`45.8%`) sign reversals overall, `8 / 12` (`66.7%`) across the three `EM-/TEM-` contrasts, and `6 / 6` (`100%`) for `hsa-miR-3940-3p`.
- **Remains open (not established by this check):**
  - GEO does not include a collection-site field (only distinct sample-title formats separating the five POTS arrays from the fifteen `EM-/TEM-` arrays), nor tube type, freeze-thaw history, or RNA-extraction yield metadata, so the exact pre-analytical source of the low plasma miRNA yield in POTS (and the wide within-group variation in ME, ME+POTS, and HC) cannot be determined from GEO alone.
  - Prospective, single-protocol multi-site cohorts with balanced case-control collection at every site and spike-in RNA yield normalization would be required to test whether any circulating miRNA reliably differentiates POTS, ME/CFS, and ME+POTS.

## Specific Questions for Authors / Reviewers

1. **Pre-analytical plasma yield drop & within-group spread:** Why did canonical plasma miRNAs (`miR-23a-3p`, `miR-16-5p`, `miR-223-3p`, `miR-451a`) drop `10×–147×` in the five POTS discovery arrays (which carry a distinct sample-title format from the `15` `EM-/TEM-` arrays), and why did raw well-above-background detection also drop several-fold in ME (`0.65%`) and ME+POTS (`1.20%`) vs controls (`3.92%`) with `~10×` variation within groups?
2. **Quantile normalization of background-level probes (`hsa-miR-452-3p`):** Why was `hsa-miR-452-3p` nominated as an upregulated POTS candidate when its raw background-subtracted Agilent signal (`gProcessedSignal`) was negative in all four groups and `gIsWellAboveBG = 0` in `19 / 20` discovery arrays?
3. **Discovery-to-validation sign reversals:** Why did `hsa-miR-3940-3p` reverse direction in `6 / 6` pairwise contrasts (e.g., `-1.72 log2FC` down in discovery `POTS vs HC` vs `11.4×` up in qPCR validation) and why did `3 / 4` biomarkers (`miR-452-3p`, `miR-5010-3p`, `miR-3940-3p`) flip sign between discovery and validation in `ME+POTS vs ME`?

---

## Exact Numbers & Reproduction

| Diagnostic / QC Metric (`GSE352406`, `2,549` Unfiltered miRNAs) | Observed Value |
|---|---|
| `4`-group ANOVA BH-FDR `q < 0.05` survivors (`N = 20`; discovery screen `n = 5/grp`) | **`0 / 2,549`** (`min q = 0.1330`; expected under low `n = 5/grp` power) |
| `3`-group `EM-/TEM-` ANOVA BH-FDR `q < 0.05` survivors (`N = 15`) | **`0 / 2,549`** (`min q = 0.5088`; `miR-181a-5p` `p = 0.364, rank #1,053`) |
| Quantile-normalization inversion (overall & disjoint-array check) | **`r = -0.6839`** overall; **disjoint `r(HC mean, POTS − ME) = -0.6533`** vs **`-0.0320`** (`ME+POTS − ME`) |
| Top-50 abundant `EM-/TEM-` plasma miRNAs / bottom-500 low-signal probes in POTS | **`48 / 50` DOWN** (`median -1.464 log2FC`) / **`424 / 500` UP** (`median +0.428 log2FC`) |
| Raw well-above-background probe medians & ranges (`--include-raw-fe`) | `HC 3.92%` (`0.47–7.98%`), `ME+POTS 1.20%` (`0.50–3.50%`), `ME 0.65%` (`0.50–5.49%`), `POTS 0.44%` (`0.09–0.59%`) |
| Raw pre-quantile `hsa-miR-452-3p` (`--include-raw-fe`) | Negative mean in `4/4` groups (`HC -1.239`, `POTS -0.024`); `0%` well-above-BG in `19/20` arrays |
| Discovery (`GSE352406`) vs qPCR Validation (`Zenodo 23896435`) sign flips | **`11 / 24` (`45.8%`) overall; `8 / 12` (`66.7%`) `EM-/TEM-` contrasts; `6 / 6` (`100%`) `miR-3940-3p`** |

### Run

```bash
python gse352406-icancme-discovery-mirna/reproduce.py
# Optional: --include-raw-fe  (streams all 20 raw Agilent FE files, ~35 s)
# Optional: --cache-dir /path/to/cache
```
