# Duan, Yang, Zhao, Chen, Yang & Cai (2025, *Biomedicines*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Sections 1–3 are recomputed live by `reproduce.py` directly from `PMC12109099` XML (`DOI 10.3390/biomedicines13051200`) and `biomedicines-13-01200-s001.zip` (`biomedicines-3585362-supplementary.xlsx`, Sheets `S1`–`S4`). Section 4 documents the optional DecodeME replication (`--decodeme-dir`, `15,579` cases / `259,909` controls). All data are aggregate GWAS summary statistics (zero individual-level records).

## 1. Author Disclosures & Text Misstatements (`PMC12109099` XML)

Verbatim disclosures credited:
- Null mediation (Results 3.4): *"Nevertheless, none of these mediation effects reached statistical significance, with all p-values exceeding 0.05. These findings imply that inflammatory cytokines are unlikely to play a significant role in mediating the connection between immune cells and ME/CFS."*
- Modest effect sizes & replication need (Discussion): *"While MR minimizes confounding, modest effect sizes (e.g., CXCL5 OR = 1.02) may reflect polygenic contributions or residual pleiotropy. Replication in larger cohorts is critical."*
- Self-report caveat (Discussion): *"Finally, the ME/CFS data are derived from self-reports and are subject to potential classification errors, but the dataset is the current ME/CFS dataset with a large sample size."*

Verified Methods misstatements:
- Section 2.2.2 contradicts Discussion and `ukb-b-8961` documentation: *"ME/CFS was a self-reported diagnosis from the UK Biobank, with cases confirmed using CDC criteria."* (`ukb-b-8961` is MRC-IEU's BOLT-LMM GWAS of UK Biobank Data-Field `20002` coding `1482`, `2,076` self-reported cases / `460,857` controls, with zero CDC verification.)
- Section 2.3 mislabels `p < 1e-5`: *"single nucleotide polymorphisms (SNPs) were selected based on their meeting the genome-wide significance threshold (p < 1 × 10−5)"*.

## 2. Multiple-Testing Audit (`731` Immune Traits + `91` Cytokines = `822` Tests)

| Exposure panel | Tested (`M`) | Expected at `p < 0.05` | Expected at `p < 0.01` | Observed in paper | Exact lower-bound `BH-FDR q` | Pass `q < 0.05` / Bonf |
|---|---:|---:|---:|---:|---|---:|
| Immune cells (Fig. 2) | `731` | `36.55` | `7.31` | `13` (`p = 0.012–0.049`, `0` at `< 0.01`) | `1.000` for all `13` traits | `0 / 731` (`Bonf 6.84e-5`) |
| Cytokines (Fig. 3) | `91` | `4.55` | `0.91` | `3` (`TNF 0.007`, `CCL20 0.023`, `CXCL5 0.040`) | `TNF 0.637`, `CCL20 1.000`, `CXCL5 1.000` | `0 / 91` (`Bonf 5.49e-4`) |
| Combined | `822` | `41.10` | `8.22` | `16` | `min q = 1.000` | `0 / 822` |

## 3. Supplementary Workbook Forensics (`S1`, `S2`, `S3`)

| Sheet | Rows (`unique traits / SNPs`) | True GWS (`p < 5e-8`) | Fail `p < 5e-8` | `R² >= 1.0` | Negative `F` | Reported `F < 10` | True Wald `(b/se)² < 10` | Reported `R²` range | Reported `F` range |
|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| `S1` (Immune -> ME/CFS) | `5,038` (`724` / `3,591`) | `765` (`15.2%`) | `4,273` (`84.8%`) | `20` | `20` | `22` | `0` | `0.0028` to `184.08` | `-56,550.21` to `49,824.97` |
| `S2` (Cytokines -> ME/CFS) | `799` (`91` / `759`) | `166` (`20.8%`) | `633` (`79.2%`) | `0` | `0` | `0` | `0` | `0.0012` to `0.10` | `16.89` to `1,532.72` |
| `S3` (Mediation) | `73` (`3` / `72`) | `15` (`20.5%`) | `58` (`79.5%`) | `0` | `0` | `0` | `0` | `0.0068` to `0.19` | `19.55` to `677.84` |

- Exact formula verification: `S1` matches `R² = 2 * eaf * (1 - eaf) * beta²` (`max |diff| = 2.84e-14`) and `F = R² * (N - 2) / (1 - R²)` (`med |diff| = 2.49e-14`). Applying that standardized-trait formula to three unstandardized CD8+ T-cell traits (`CD45RA- CD28- CD8+ T cell Absolute Count`, `CD45RA- CD28- CD8+ T cell %CD8+ T cell`, and `CD45RA+ CD28- CD8+ T cell %CD8+ T cell`, where `|beta|` reaches `22.81`) produces `20` rows with `R² >= 1.0` (`1.064` to `184.08`) and negative `F` (`-3,424.60` to `-56,550.21`), plus `2` rows with `0 < F < 10` (`9.66`, `9.82`).
- **Fair nuance:** `0 / 16` claimed causal traits contain any `F < 10` or negative-`F` row, and true Wald `F = (beta / se)²` is `>= 19.55` across all `5,038` `S1` rows; however, `7 / 16` claimed traits (including `TNF`, `0 / 8`) have zero genome-wide significant (`p < 5e-8`) variants.

## 4. Optional DecodeME Replication (`--decodeme-dir`) & Exact Power (`MDE80`)

Not executed by default when running `reproduce.py` from public downloads alone; reproducible by passing `--decodeme-dir` containing DecodeME `ME_all.parquet` (`15,579` cases / `259,909` controls; `4,144 / 4,341 = 95.5%` unique deposited SNPs matched).

| Claimed trait (Figs. 2–3) | Paper OR (`p`) | DecodeME `k` | DecodeME IVW OR [95% CI] | `p_RE` | `q_BH` (`16` claimed) | Same sign? |
|---|---:|---:|---|---:|---:|:---:|
| `TNF` (`Tumor necrosis factor levels`) | `0.97` (`0.007`) | `8` | `0.970 [0.759, 1.241]` | `0.8100` | `0.926` | Yes |
| `CCL20` (`C-C motif chemokine 20 levels`) | `1.03` (`0.023`) | `9` | `0.952 [0.834, 1.087]` | `0.4704` | `0.753` | No |
| `CXCL5` (`C-X-C motif chemokine 5 levels`) | `1.02` (`0.040`) | `13` | `1.092 [1.001, 1.192]` | `0.0478` | `0.668` | Yes (`GWS k=4: p=0.278`) |
| `CD8+ Natural Killer T %T cell` | `1.02` (`0.012`) | `9` | `1.023 [0.918, 1.139]` | `0.6837` | `0.841` | Yes |
| `TCRgd T cell %T cell` | `0.98` (`0.013`) | `5` | `0.938 [0.852, 1.033]` | `0.1932` | `0.668` | Yes |
| `CD80 on CD62L+ myeloid Dendritic Cell` | `1.01` (`0.015`) | `8` | `1.056 [0.992, 1.124]` | `0.0856` | `0.668` | Yes |
| `Monocyte Absolute Count` | `1.01` (`0.017`) | `8` | `1.044 [0.952, 1.144]` | `0.3645` | `0.668` | Yes |
| `CD80 on myeloid Dendritic Cell` | `1.01` (`0.019`) | `9` | `1.030 [0.970, 1.093]` | `0.3315` | `0.668` | Yes |
| `CD19 on IgD+ CD38- B cell` | `1.01` (`0.020`) | `9` | `0.997 [0.920, 1.080]` | `0.9353` | `0.989` | No |
| `CD3 on naive CD8+ T cell` | `0.99` (`0.022`) | `9` | `0.976 [0.940, 1.013]` | `0.1945` | `0.668` | Yes |
| `CD3 on CD28+ CD45RA- CD8+ T cell` | `0.99` (`0.030`) | `7` | `1.000 [0.950, 1.052]` | `0.9890` | `0.989` | Yes |
| `Activated & secreting CD4 Treg %CD4 Treg` | `1.01` (`0.032`) | `4` | `0.961 [0.894, 1.032]` | `0.2756` | `0.668` | No |
| `TCRgd T cell %lymphocyte` | `0.99` (`0.034`) | `7` | `0.951 [0.878, 1.030]` | `0.2180` | `0.668` | Yes |
| `CD8+ Natural Killer T %lymphocyte` | `1.02` (`0.040`) | `9` | `1.031 [0.927, 1.147]` | `0.5758` | `0.838` | Yes |
| `CD19 on memory B cell` | `0.99` (`0.042`) | `6` | `1.019 [0.938, 1.108]` | `0.6528` | `0.841` | No |
| `FSC-A on CD8+ T cell` | `0.99` (`0.049`) | `7` | `0.955 [0.863, 1.057]` | `0.3758` | `0.668` | Yes |

- **Claimed 16 summary (deposited `p < 1e-5`):** `0 / 16` pass `BH-FDR q < 0.05` (`min q = 0.668`); `0 / 13` immune traits reach nominal `p < 0.05`; `12 / 16` share point-estimate direction (`p_binom = 0.077`, likely reflecting partial UKB control overlap and correlated trait pairs). Restricted to strict `p < 5e-8`: `7 / 16` have zero GWS SNPs and `0 / 9` testable traits reach `p < 0.05` (`min p = 0.0522`, opposite sign).
- **Full-panel DecodeME scan:** `Immune S1` (`p < 1e-5`, `M = 724`): `31` nominal (`4.3%`), `0 / 724` `q_BH < 0.05` (`min q = 0.186`); `Cytokine S2` (`p < 1e-5`, `M = 91`): `5` nominal (`5.5%`), `0 / 91` `q_BH < 0.05` (`min q = 0.528`); strict GWS `p < 5e-8`: `0 / 433` immune (`min q = 0.178`) and `0 / 62` cytokines (`min q = 0.974`).
- **Exact MR power benchmark (`R² = 2%` exposure variance, 80% power, `nct.sf + finite_neg_tail`):** `ukb-b-8961` (`2,076` cases) nominal `OR >= 1.55`, Bonferroni-822 `OR >= 2.13`; DecodeME (`15,579` cases) nominal `OR >= 1.18`, Bonferroni-822 `OR >= 1.33`.
