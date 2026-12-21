# Tate / Peppercorn / Sharma (2025) RRBS DNA Methylation Audit (`GSE297189` & `GSE304805`)

- **Target Studies:**
  1. Peppercorn, Sharma, Chatterjee, Tate et al., *"Common and Unique DNA Methylation Signatures of Long COVID and ME/CFS"*, *IJMS* (Jul 2025, [`PMC12294161`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12294161/), NCBI GEO [`GSE297189`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297189): `5` HC / `5` Long COVID / `5` ME/CFS).
  2. Sharma, Hodges, Chatterjee, Tate et al., *"Dynamic DNA Methylation Changes During Post-Exertional Malaise in ME/CFS"*, *IJMS* (Sep 2025, [`PMC12429597`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12429597/), NCBI GEO [`GSE304805`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE304805): `5` ME/CFS & `2` HC × `0h / 24h / 48h` post-CPET).
- **Upstream Public Files (Auto-Downloaded Live from NCBI GEO FTP):**
  - `GSE297189_LC_ME_PBMC_processed.txt.gz` (`22.3 MB`)
  - `GSE304805_ME_PEM_PBMC_processed.txt.gz` (`35.1 MB`)
  - `GSE304805_Controls_PEM_PBMC_processed.txt.gz` (`21.9 MB`)

**Bottom line:** Downloading all three raw GEO FTP RRBS tables reproduces the exact published DMAP ANOVA p-values (`r = 0.99999`) and documents three statistical limitations (noting that at `n = 5` per group, zero FDR survivors is expected for all but very large effects, so this is absence of detectable signal rather than proof of no methylation difference):
1. **Zero BH-FDR survivors in BOTH complete-case methylomes (`0 / 73,239`, `min q = 0.3179` in `GSE297189`; `0 / 188,343`, `min q = 0.6724` in `GSE304805_ME`)**, with unadjusted `p < 0.05` fractions **below** the `5.0%` uniform null (`4.59%` and `2.80%`). Adjusting all `342,055` rows of `GSE297189` yields `388` nominal BH hits, of which `300` are `Pr == 0` zero-within-group-spread degeneracies in sparse incomplete rows; requiring `≥ 3` values per group and `≥ 12` total leaves **`1 / 178,221`** passing BH-FDR (`7 / 212,672` without the `≥ 12` filter).
2. **Unpaired longitudinal ANOVA bug in `GSE304805`:** DMAP ran an unpaired 1-way ANOVA `F(2, 12)` on 15 repeated draws from 5 patients, ignoring **`36.9%` median subject-identity variance**; fixing to a **proper paired repeated-measures ANOVA `F(2, 8)`** still yields **`0 / 188,343` BH-FDR (`min q = 0.9952`)**, `0 / 0 / 0` across all three paired t-tests (`24v0`, `48v0`, `48v24`), and a nominal `p < 0.05` rate of **`4.27%`** versus **`4.47%` (range `3.83%–5.46%`)** under within-person time-label shuffling — no excess at all.
3. **Circular `p < 0.05` double-dipped PCA:** Unbiased full-methylome PCA yields **no group or timepoint separation** (`GSE297189 Sil = -0.0294, F = 1.00`; `GSE304805 Time Sil = -0.2026, F = 0.04` vs `Subject F = 39.34`), whereas pre-filtering to `p < 0.05` noise produces `PC1+PC2 = 49.7%` (reproducing the paper's `49.2%`) and a **`2,170×` jump in Time `F` (`0.04 → 84.23`)** — surpassed by **`50×` pure Gaussian white noise** under the identical filter (`Sil = +0.9509, F = 1,838.9`).

---

## Live-Reproduced Findings (`~12.7 s` cold from NCBI GEO FTP)

### 1. Exact Multiple-Testing & Repeated-Measures Audit

| Dataset & Test | Complete Fragments | `p < 0.05` (%) | Median `p` (Null `0.500`) | **BH-FDR `q < 0.05`** (`min q`) | Notes |
|---|---:|---:|---:|---:|---|
| **`GSE297189`** (`5 HC / 5 LC / 5 ME`) — DMAP 1-way ANOVA | `73,239` | `3,363` (**`4.59%`**) | **`0.4998`** | **`0`** (`0.3179`) | Exact `r = 0.99999` vs recomputed ANOVA; pairwise t-tests ME `0` (`min q = 0.8434`), LC `0` (`0.3927`) |
| **`GSE304805_ME`** (`5 ME × 0/24/48h`) — Paper Unpaired `F(2,12)` | `188,343` | `5,272` (**`2.80%`**) | **`0.5829`** | **`0`** (`0.6724`) | Ignores **`36.9%`** median subject-identity variance |
| **`GSE304805_ME`** — **PROPER Paired RM-ANOVA `F(2,8)`** | `188,343` | `8,034` (**`4.27%`**) | **`0.5046`** | **`0`** (`0.9952`) | Restores exact null median `p`, still zero FDR |
| **`GSE304805_ME`** — Paired t-tests (`24v0` / `48v0` / `48v24`) | `188,343` | — | — | **`0 / 0 / 0`** | `min q = 0.0536 / 0.6911 / 0.8681` |
| **`GSE304805_HC`** (`2 HC × 0/24/48h`) — Proper RM-ANOVA `F(2,2)` | `367,711` | — | — | **`0`** (`0.5818`) | Non-degenerate finite `F` (excludes `15` exact `n = 2` zero-error ties; DMAP's `45` `q < 0.05` rows include `8` exact `Pr == 0`) |

- **Incomplete-row artifacts in full `GSE297189` (`342,055` rows):** Adjusting the entire table yields `388` rows at `BH q < 0.05` (`382` incomplete); **`323 / 382`** have `≤ 1` sample in at least one group and **`300`** have exact `Pr == 0` zero within-group variance degeneracies. Requiring `≥ 3` observations per group and `≥ 12` total leaves **`1 / 178,221`** passing BH-FDR (`7 / 212,672` without the `≥ 12` total filter).
- **Within-person time-label shuffle check (`GSE304805_ME`):** Paired RM-ANOVA yields `4.27%` of complete fragments at `p < 0.05`, compared to **`4.47%` (range `3.83%–5.46%` across `25` permutations)** when time labels are shuffled within each person — showing zero excess over chance.
- **Same-lab participant overlap:** `2 / 5` ME/CFS subjects appear in both `GSE297189` and `GSE304805` (counted strictly internally without printing any sample identifiers).

### 2. Circular `p < 0.05` Double-Dipped PCA vs. Unbiased PCA & Pure White Noise

| PCA Input | `PC1 + PC2` Var (%) | Group / Time Silhouette | Group / Time `pseudo-F` | Subject Silhouette (`F`) |
|---|---:|---:|---:|---:|
| **`GSE297189` Unbiased Full Methylome (`73,239` frags)** | `27.3%` | **`-0.0294`** | **`1.00`** | — |
| **`GSE297189` Circular `p < 0.05` (`3,363` frags)** | `51.6%` | `+0.7278` | `62.01` | — |
| **`GSE304805_ME` Unbiased Full Methylome (`188,343` frags)** | `37.1%` | **`-0.2026`** | **`0.04`** | **`+0.3799` (`39.34`)** |
| **`GSE304805_ME` Circular `p < 0.05` (`5,272` frags)** | **`49.7%`** *(paper `49.2%`)* | `+0.7778` | **`84.23` (`2,170×` jump!)** | `-0.3378` |
| **`50×` Pure Gaussian White Noise (`5/5/5 × 20k`, `p < 0.05`)** | **`48.1% ± 0.3%`** | **`+0.9509`** | **`1,838.9` (`min 777.6`)** | — |

*External context:* Cross-cohort lookup of Tate's `GSE297189` ME-DMF intervals (`±500 bp`, `466` EPIC CpGs) and `18` headline promoter/exon genes (`746` EPIC CpGs) in independent `GSE327255` EPIC (`N = 75`, 14 slides) likewise yields **`0 / 1,212`** slide-adjusted BH-FDR CpGs and coin-flip sign concordance (`52.1%` / `48.9%`). (Not auto-downloaded here to keep runtime `< 15 s`.)

---

## Run

```bash
python tate-2025-rrbs-methylation/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 50
```
