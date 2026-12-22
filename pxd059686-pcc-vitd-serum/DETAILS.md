# Detailed Verification Notes — Xie et al. (2025, `PXD059686` / `IPX0010784000`)

Technical supplement to [README.md](README.md). All results below are computed live in
~24 s via [`reproduce.py`](reproduce.py) directly from `download.iprox.org`
(`IPX0010784000`, `sub004` [N = 50 PCC serum samples x 336 proteins] and `sub007`
[N = 74 unannotated runs x 248 proteins]). Zero raw sample IDs are emitted.

## 1. Multiple-Testing and Uniform-Null Check (`sub004`, 336 Proteins)

The deposited regulation columns are labeled `_(Pvalue_0.05_FC_1)_regulated` (unadjusted
p < 0.05 with any FC > 1.0). In `sub004`, `low-VD_vs_medium-VD` lists 8 up and 4 down,
the exact sign inversion of the abstract's "4 upregulated, 8 downregulated" for VD
deficiency vs VD insufficiency — consistent with a `second / first` ratio orientation
in the deposited table (unverifiable directly without sample-to-stratum keys). Note
also two typographical variants in the public PubMed abstract: `JCHAJN` (`JCHAIN`) and
`GHV4-34` (`IGHV4-34`).

| Contrast | Proteins (M) | Null expected p < 0.05 | Observed raw p < 0.05 (up / down) | BH-FDR q < 0.10 | Min raw p | Min BH q | 5th / 50th pct p |
|---|---:|---:|---:|---:|---:|---:|---:|
| `medium-VD vs high-VD` | 336 | 16.8 | 15 (4 / 11) | 0 / 336 | 0.00326 | 0.8345 | 0.054 / 0.436 |
| `low-VD vs high-VD` | 336 | 16.8 | 8 (4 / 4) | 0 / 336 | 0.00530 | 0.9986 | 0.108 / 0.552 |
| `low-VD vs medium-VD` | 336 | 16.8 | 12 (8 / 4) | 0 / 336 | 0.00692 | 0.7848 | 0.073 / 0.420 |

## 2. Abstract-Named Proteins (7) and Additional Unadjusted `sub004` Hits (2)

Approximate 95% CIs on `log2FC` are reconstructed directly from each protein's
deposited `log2FC` and two-sided `Pvalue` (`SE = |log2FC| / z`), because
sample-to-stratum keys are not deposited in `sub004`.

| Group | Gene | UniProt | Floor < 1e4 (/50) | Best vitamin D contrast | Deposited `log2FC` | Reconstructed 95% CI | Raw p | BH-FDR q |
|---|---|---|---:|---|---:|---|---:|---:|
| Abstract | `JCHAIN` | `P01591` | 6 / 50 | `medium-VD vs high-VD` | -1.814 | [-3.12, -0.50] | 0.0067 | 0.8345 |
| Abstract | `ALB` | `P02768` | 0 / 50 | `low-VD vs medium-VD` | +0.349 | [+0.07, +0.63] | 0.0142 | 0.7848 |
| Abstract | `IGHV4-34` | `P06331` | 0 / 50 | `medium-VD vs high-VD` | -1.089 | [-2.02, -0.16] | 0.0222 | 0.8345 |
| Abstract | `IGLV1-47` | `P01700` | 5 / 50 | `low-VD vs medium-VD` | +0.943 | [+0.12, +1.77] | 0.0249 | 0.7848 |
| Abstract | `IGLV2-11` | `P01706` | 0 / 50 | `medium-VD vs high-VD` | -0.888 | [-1.73, -0.04] | 0.0396 | 0.8345 |
| Abstract | `IGHV4-28` | `A0A0C4DH34` | 1 / 50 | `medium-VD vs high-VD` | -1.115 | [-2.20, -0.03] | 0.0435 | 0.8345 |
| Abstract | `IGHM` | `P01871` | 0 / 50 | `medium-VD vs high-VD` | -1.275 | [-2.53, -0.02] | 0.0471 | 0.8345 |
| `sub004` (p < 0.05) | `C7` | `P10643` | 0 / 50 | `medium-VD vs high-VD` | +0.431 | [+0.04, +0.83] | 0.0326 | 0.8345 |
| `sub004` (p < 0.05) | `CD5L` | `O43866` | 0 / 50 | `medium-VD vs high-VD` | -1.995 | [-3.85, -0.14] | 0.0350 | 0.8345 |

## 3. Floor Imputation (`sub004`) and Companion Batch Asymmetry (`sub007`)

- **Floor imputation in `sub004`:** 1,270 of 16,800 matrix cells (7.56%) fall below
  1e4 (median 5,597.9 vs overall matrix median 1.32e7, > 2,300-fold lower), including
  6 of 50 samples for `JCHAIN` and 5 of 50 for `IGLV1-47`.
- **Companion table `sub007` (N = 74, `Ren-N vs Ren-H`, 248 proteins):** Lacks
  clinical group metadata keys and displays sharp prefix-level zero asymmetry
  (`FLNA`: 29 of 30 zeros in prefix A/B vs 5 of 44 in prefix C/D; `CFL1`: 25 of 30 vs
  0 of 44), which tracks its 4 of 207 BH q < 0.10 hits.
