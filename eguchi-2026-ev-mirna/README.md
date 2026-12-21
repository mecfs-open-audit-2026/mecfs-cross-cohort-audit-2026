# Eguchi et al. (2026) Circulating EV-miRNA Biomarker Audit (`PMC13425937`)

- **Target Study:** Eguchi, Kuratsune, Watanabe et al., *"Circulating extracellular vesicles-microRNAs as potential biomarkers for the identification of myalgic encephalomyelitis/chronic fatigue syndrome"*, *J Transl Med* (Jul 27, 2026), DOI [`10.1186/s12967-026-08695-w`](https://doi.org/10.1186/s12967-026-08695-w) ([`PMC13425937`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13425937/))
- **Upstream Public Files (Auto-Downloaded Live):**
  - Springer ESM workbooks [`MOESM5`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM5_ESM.xlsx), [`MOESM6`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM6_ESM.xlsx) (`550` miRNAs × `20` subjects: `6` ME/CFS, `6` ICF, `8` Depression), [`MOESM7`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM7_ESM.xlsx) (`114`-miRNA classifier panel), and [`MOESM8`](https://static-content.springer.com/esm/art%3A10.1186%2Fs12967-026-08695-w/MediaObjects/12967_2026_8695_MOESM8_ESM.xlsx).
  - NCBI PMC JATS XML (`PMC13425937`) for Table 1 and healthy-control (`n = 4`) demographics.
  - Independent public ME/CFS EV-miRNA cohort: NCBI GEO [`GSE141770`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141770) (`GSE141770_series_matrix.txt.gz`, `15` ME/CFS EV vs `15` HC EV on NanoString `GPL26945`, `798` human miRNA probes).

**Bottom line:** The claimed `30×–65×` circulating EV-miRNA separation in `MOESM6` collapses into a **single overall EV-miRNA abundance / low-RNA comparison-sample axis under 75th-percentile scaling (`PC1 = 74.7%` of all variance across 550 miRNAs; `62/550` miRNAs individually achieve `AUC = 1.0000`)**. Crucially, this is **not** specific RBC hemolysis: erythrocyte `miR-451a` rises by **`+4.99 log₂`**, and hemolysis-insensitive `miR-23a-3p` rises by **`+4.49 log₂`**, leaving the standard **Blondal hemolysis index (`miR-451a − miR-23a-3p`) flat between groups (`ME +1.51 vs Non-ME +1.01, MWU p = 0.9680, AUC = 0.4881`)**. Instead, all `115` rising detectable miRNAs move up together (median `+2.95 log₂`, `7.7×`), while in the `14` comparison samples normally dominant plasma EV miRNAs (`miR-451a`, `miR-16-5p`, `miR-21-5p`, `miR-223-3p`) sit near the bottom of the 550-probe table (median ranks `428.5–509.0`; `miR-451a` in top 100 in only `1/14`). Even **inside non-ME/CFS controls alone (`n = 14`, zero ME/CFS patients)**, each miRNA's correlation with `miR-451a` predicts its claimed ME/CFS effect across all `550` miRNAs at **`r = +0.6203 (p = 8.51e-60)`**. Adjusting for two abundance proxies (`miR-451a + miR-223-3p`) reduces significant features **`485 → 34 (-93.0%)`**, Top-114 **`108 → 9 (-91.7%)`**, and leaves **`0 / 7` tested non-covariate (`0 / 9` total) headline biomarkers** passing BH-FDR — matching **`0 / 9` replication** and **no global EV-miRNA abundance excess (`-0.11 log₂, p = 0.6187`)** in independent ME/CFS EVs (`GSE141770`, where `miR-451a` is `#1` in both cases and controls).

---

## Live-Reproduced Findings (`~7.2 s` cold from Springer + PMC + GEO)

### 1. Single Overall EV-miRNA Abundance Axis (`PC1 = 74.7%`, `PC2 = 5.2%`) & Flat Hemolysis Index

All `115` rising detectable miRNAs load on the same dominant abundance axis (`62/550` individually achieve `AUC = 1.0000`), including both abundant plasma/blood-cell miRNAs and the hemolysis-insensitive comparator `hsa-miR-23a-3p`:

| Marker / Axis (`MOESM6`, `N = 20`) | Role (`MOESM5` Rank) | `r` with `PC1` (`p`) | Single-Marker ROC-AUC |
|---|---|---:|---:|
| **`PC1`** (`74.71%` of all `550`-miRNA variance) | Global EV-miRNA abundance axis | `+1.0000` | **`1.0000`** |
| **`hsa-miR-223-3p`** | Abundant plasma / myeloid (`#7` ME vs Dep) | **`+0.9699`** (`1.71e-12`) | **`1.0000`** |
| **`hsa-miR-16-5p`** | Abundant plasma / RBC (`#1` ME vs ICF) | **`+0.9693`** (`2.06e-12`) | **`1.0000`** |
| **`hsa-miR-23a-3p`** | **Hemolysis-insensitive comparator** | **`+0.9461`** (`2.99e-10`) | **`1.0000`** |
| **`hsa-miR-126-3p`** | Abundant plasma / endothelial (`#3` ME vs ICF) | **`+0.9423`** (`5.48e-10`) | **`1.0000`** |
| **`hsa-miR-451a`** | Erythrocyte reference (`#9` ME vs ICF) | **`+0.8886`** (`1.66e-07`) | **`0.9524`** |
| **`Sum_550`** | Total signal across all `550` miRNAs | `+0.9326` (`2.13e-09`) | `0.9048` |

- **Standard hemolysis index (`Blondal: miR-451a − miR-23a-3p`) is flat between groups:** `miR-451a` shifts by **`+4.99 log₂`** (`31.7×`) and hemolysis-insensitive `miR-23a-3p` shifts by **`+4.49 log₂`** (`22.5×`), so their difference is essentially unchanged between ME/CFS and comparison samples (**`+1.51` vs `+1.01`, MWU `p = 0.9680`, `AUC = 0.4881`**).
- **Low-RNA comparison samples under 75th-percentile scaling:** Across all `550` probes, the `115` rising detectable miRNAs shift by median **`+2.95 log₂` (`7.7×`)** while the remaining `435` stay near background (`-0.34 log₂`). Every `6 / 6` ME/CFS sample carries ordinary plasma EV-miRNA ranks (`Sum_550 = 206.8–367.8`), whereas `8 / 14` ICF + Depression comparison samples sit at the exact detection floor (`< -5.0`) on `miR-16-5p`, `miR-126-3p`, and `miR-21-5p`, pushing usually dominant plasma miRNAs near the bottom of the 550-probe table:

| Abundant Plasma EV miRNA | `MOESM6` ME/CFS Median Rank (`n = 6`, of 550) | `MOESM6` Comparison Median Rank (`n = 14`, of 550) | `GSE141770` Median Rank (`15 ME` / `15 HC`, of 798 human probes) |
|---|---:|---:|---:|
| `hsa-miR-451a` | `27.0` | **`436.0`** *(top 100 in `1/14`)* | **`#1.0` / `#1.0`** |
| `hsa-miR-223-3p` | `33.5` | **`428.5`** *(top 100 in `0/14`)* | **`#4.0` / `#5.0`** |
| `hsa-miR-16-5p` | `136.0` | **`509.0`** *(top 100 in `0/14`)* | **`#18.0` / `#20.0`** |
| `hsa-miR-21-5p` | `130.5` | **`509.0`** *(top 100 in `0/14`)* | `#109.0` / `#302.0` |

### 2. Within-Controls-Only Proof & Panel Collapse Under Abundance-Proxy Adjustment

- **Inside non-ME/CFS controls alone (`n = 14` ICF + Dep, zero ME/CFS patients):** Each miRNA's within-control Pearson `r` with `hsa-miR-451a` predicts its claimed ME/CFS raw effect across all `550` miRNAs at **`r = +0.6203 (p = 8.51e-60)`** — showing that the same abundance-axis correlation structure exists purely among comparison samples.
- **Panel-wide BH-FDR (`q < 0.05`) collapse:**
  - Unadjusted raw (`ME vs ICF+Dep`): **`485 / 550`**, Top-114 **`108 / 114`** (`median |beta| = 2.55`)
  - `+ Adj Blondal Index (451a − 23a)`: `481 / 550 (-0.8%)`, Top-114 `106 / 114 (-1.9%)` *(confirms hemolysis index does not explain the axis)*
  - **`+ Adj miR-451a + miR-223-3p` (two abundant plasma-EV proxies):** **`34 / 550 (-93.0%)`**, Top-114 **`9 / 114 (-91.7%)`** (`median |beta| = 0.61`, `4.2×` drop)
- **All `0 / 7` tested non-covariate (`0 / 9` total) headline biomarkers fail BH-FDR (`q < 0.05`):**

| Headline miRNA | Raw `Beta` (`BH q`) | `Adj miR-451a + miR-223-3p` `Beta` (`BH q`) | Within-Control `r` w/ `miR-451a` |
|---|---:|---:|---:|
| `hsa-miR-16-5p` | `+5.65` (`0.00030`) | **`-0.05` (`q = 0.9498`)** | `+0.923` |
| `hsa-miR-126-3p` | `+5.03` (`0.00075`) | **`-0.68` (`q = 0.4028`)** *(sign flip)* | `+0.937` |
| `hsa-miR-21-5p` | `+5.89` (`0.00006`) | **`+0.97` (`q = 0.2023`)** | `+0.908` |
| `hsa-miR-20a-5p` | `+5.31` (`0.00007`) | **`+0.96` (`q = 0.3298`)** | `+0.849` |
| `hsa-let-7f-5p` | `+5.63` (`0.00003`) | **`+1.81` (`q = 0.1533`)** | `+0.750` |
| `hsa-miR-26b-5p` | `+5.48` (`0.00003`) | **`+1.89` (`q = 0.1695`)** | `+0.691` |
| `hsa-miR-6073` | `+4.89` (`0.000004`) | **`+2.69` (`q = 0.0504`)** | `+0.404` |
| `hsa-miR-451a` / `hsa-miR-223-3p` | `+4.99` / `+5.09` | *[abundance-proxy covariates]* | `+1.000` / `+0.814` |

### 3. Demographic Collinearity (`PMC13425937` XML) & Pre-Split Leakage

- **Sex imbalance:** ME/CFS `0M / 6F` (`100% F`) vs ICF `4M / 2F` (`33% F`, Fisher `p = 0.0606`), HC `3M / 1F` (`25% F`, `p = 0.0333`), all non-ME `9M / 9F` (`p = 0.0519`).
- **Age & duration imbalance:** HC cohort (`n = 4`) is **`+15.67 years` older** (`56.00 ± 3.46` vs `40.33 ± 6.12`, Welch `p = 0.0009`), and Depression duration is `28.4×` shorter (`0.50` vs `14.20` years).
- **Pre-split `top-114` selection leakage (`30×` pure Gaussian white noise, `N = 20`, `P = 2,565`):** Selecting the top `114` features on all `20` samples before LOOCV yields `AUC = 1.0000 ± 0.0000` (`30/30` runs `≥ 0.95`) for L2-LR vs proper nested `0.4052 ± 0.1758` (L1-LR `C=1.0`: `0.5294 ± 0.2914` vs nested `0.4087 ± 0.3057`).

### 4. Zero Independent Replication & No Global Abundance Shift in `GSE141770` ME/CFS EVs (`15 ME vs 15 HC`)

Across all **`9`** tested Eguchi markers present on `GPL26945` (`8` exact single-miRNA probes + compound probe `hsa-miR-20a-5p+hsa-miR-20b-5p`; `hsa-miR-6073` is absent from NanoString `GPL26945`), **`0 / 9` reach nominal `p < 0.05`**, and the **50 most abundant control EV miRNAs show `-0.11 log₂` (`MWU p = 0.6187`, `Welch p = 0.5588`)** — ruling out a reproducible across-the-board EV-miRNA excess:
- `hsa-miR-451a`: `0.99×` (`ranksums p = 0.9504`, `MWU p = 0.9669`) — median rank `#1.0` in both ME/CFS and HC
- `hsa-miR-16-5p`: `0.91×` (`p = 0.6936`)
- `hsa-miR-26b-5p`: `1.18×` (`p = 0.7875`)
- `hsa-let-7c-5p`: `1.00×` (`p = 0.6936`)
- `hsa-miR-20a-5p` (`+20b-5p`): `1.11×` (`p = 0.6334`)
- `hsa-let-7f-5p`: `1.51×` (`p = 0.2372`)
- `hsa-miR-21-5p`: `1.58×` (`p = 0.1585`)
- `hsa-miR-126-3p`: `2.33×` (`p = 0.1409`)
- `hsa-miR-223-3p`: `2.48×` (`p = 0.0852`)

*Scope note:* This audit evaluates the published EV-miRNA count tables (`MOESM5–8`) and public `GSE141770` replication; it does not re-analyze the separate flow-cytometry calcein-staining experiments in the paper. From `MOESM6` alone, the single abundance axis could reflect higher EV-RNA yield in the 6 ME/CFS samples or lower RNA recovery/loading in the 14 comparison samples — the `GSE141770` comparison points most simply to low-RNA comparison samples in `MOESM6`, and in either case the multi-miRNA signature represents one abundance observation rather than specific neuronal pathway biomarkers.

---

## Run

```bash
python eguchi-2026-ev-mirna/reproduce.py
# Optional: --cache-dir /path/to/cache --mc-reps 30
```
