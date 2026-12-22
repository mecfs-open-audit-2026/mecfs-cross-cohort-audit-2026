# Huang et al. (2026) — UK Biobank NMR Metabolite GWAS in ME/CFS (`PMC12796752`)

> **Research use only — not clinical advice.** This audit evaluates statistical, methodological, and reproducibility properties of published summary statistics; it does not diagnose, treat, or provide medical guidance for any individual.

- **Publication:** Huang K, Muneeb M, Thomas N, Schneider-Futschik EK, Gooley PR, Ascher DB, Armstrong CW. *Exploring a genetic basis for the metabolic perturbations in ME/CFS using UK biobank.* *iScience* **29**(1):114316 (Jan 2026). PMID: `41536999` | PMCID: `PMC12796752` | DOI: [`10.1016/j.isci.2025.114316`](https://doi.org/10.1016/j.isci.2025.114316)
- **Public Upstream Data (Auto-Downloaded Live):**
  - Official supplementary workbook (`mmc2.xlsx`, Data S1–S8) and Supplemental Information (`mmc1.pdf`, Table S2) from NCBI's public Open Access AWS S3 archive (`pmc-oa-opendata`).
  - Complete genome-wide summary statistics for both ME/CFS and healthy controls deposited by the authors on Mendeley Data ([`doi:10.17632/ch3mb4x8jk.1`](https://doi.org/10.17632/ch3mb4x8jk.1): `MECFS_complete_sumstats.txt` and `HC_complete_sumstats.txt`), containing both ordinary-regression estimates (`_betaMA`, `_pvalMA`, no metabolite proxies) and Covariate Multi-phenotype Studies (CMS) conditioned estimates (`_betaMC`, `_pvalMC`, `_Yrsq`, `_Ncov`), streamed and SHA-256 verified on the fly via Mendeley's public zip API without retaining 8.8 GB uncompressed files on disk (`~3.5 min` cold; `--skip-mendeley` runs workbook-only checks in `~6 s`).
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (zero authentication, zero hardcoded headline numbers, zero participant IDs).

---

## Plain-English Summary

Huang et al. (*iScience*, 2026) analyzed `135` nuclear magnetic resonance (NMR) blood metabolites (`114/135` are lipids, lipoproteins, or fatty acids by panel design) in `875` UK Biobank participants with self-reported ME/CFS and `36,033` healthy controls (HCs) who reported no baseline medical conditions. The authors transparently note self-reported diagnosis and winner's curse as limitations and describe their findings as preliminary. The paper reports four main sets of results: (1) widespread unadjusted blood metabolite differences between ME/CFS and controls, (2) `112` metabolite quantitative trait loci (mQTLs) in ME/CFS — highlighting `HSD11B1` and `SCGN` in the abstract plus `LINC01701` in the results as ME/CFS-specific — (3) `65` SNP–metabolite pairs with statistically heterogeneous genetic effects between ME/CFS and controls (including `CPS1 rs1047891–Gly`, which the paper notes as the one pair significant in both groups and discusses as shared, alongside immune-regulatory loci `ADAP1`, `NR1H3`, and `CD40`), and (4) `24` latent genetic–metabolic components (DeGAs) mapped via GREAT's stated `±1,000 kb` window to genes including `SLC18A1` (neurotransmitter transport; the paper notes `SLC18A1` was not significant in its own summary statistics), `NLRC5` (innate immunity), and `DDR1` (collagen receptor / mechanical signaling).

Reanalyzing both the deposited workbook (`mmc2.xlsx`), Supplemental Table S2 (`mmc1.pdf`), and the authors' **complete public Mendeley summary statistics** (`doi:10.17632/ch3mb4x8jk.1`) settles the heterogeneity question directly using the authors' own ordinary regression estimates (`_betaMA`, `_pvalMA`) and clarifies the exact analytical mechanism:

1. **What DOES reproduce:**
   - **Shared general-population mQTLs:** `104/112` ME/CFS hits in `Data S3` replicate at `P < 5e-8` (`107/112` at `P < 1e-3`) in the `36,033` UK Biobank HCs — solid, well-known population lipid and amino-acid mQTLs (`CETP`, `LPL`, `LIPC`, `FADS1/2`, `CPS1`, `APOE`).
   - **Unadjusted NMR distributions (`Data S2`):** `87/135` metabolites differ at `BH p.adj < 0.05` in raw unadjusted Wilcoxon tests (e.g., elevated `GlycA` `d = +0.335 [+0.268, +0.402]`, `VLDL_TG` `+0.122 [+0.055, +0.189]`; lower `HDL_CE` `-0.146 [-0.213, -0.079]`, `Creatinine` `-0.173 [-0.240, -0.106]`). As `PMC12796752` Table 1 reports, the two cohorts differ sharply at baseline in sex (`75.2% vs 53.2%` female), medications (`19.4% vs 0.8%` cholesterol-lowering; `40.1% vs 0.2%` blood-pressure), and listed comorbidities (`6.5%–25.5%` in ME/CFS vs `0%` in HCs).
2. **Ordinary regression settles the heterogeneity test: `0 / 65` and `0 / 4,050` survive Bonferroni correction:**
   - Testing patient-vs-control effect-size differences directly on the authors' own **ordinary regression** estimates (`_betaMA` and their own standard errors from `_pvalMA`) yields **`0 / 65`** of the published heterogeneity hits and **`0 / 4,050`** computable rows in `Data S6` at Bonferroni `P < 1.23e-5`.
   - The single smallest ordinary-regression heterogeneity p-value across all `4,050` pairs is **`P = 9.78e-5`** at `HSD11B1` (`rs2179311–XL_VLDL_PL`, ordinary `β = +0.324 vs +0.006`), which misses the `1.23e-5` threshold (`SCGN`: `P = 0.0931`; `LINC01701`: `P = 0.0680`).
   - *Power bound:* In ordinary regression, the median standard error of the ME/CFS-minus-HC difference is `0.0516` (vs `0.0224` under CMS), giving `80%` power at `P < 1.23e-5` only for differences of about **`0.27 SD`** — so smaller real patient–control genetic differences are not excluded.
3. **Exact METAL reproduction (`4,050 / 4,050` to rounding) — and why unequal conditioning, not METAL's scheme alone, is the main driver:**
   - All **`4,050`** computable heterogeneity statistics in `Data S6` are reproduced to the printed three decimals (`r = 1.000000`, median ratio `1.0000`, `max |Q_repro − HetChiSq| = 0.0005`) by METAL's sample-size Z-score formula using per-variant sample sizes (`Data S7`), `p = 0` entered as `1e-300`, and **only the sign of the Winner's-Curse-adjusted patient effects** (`cfs_beta_adj`, which changes sign relative to raw `cfs_beta` on `95` rows while ignoring magnitudes). Inverse-variance formulations correlate only at `r = 0.26–0.55`.
   - **Crucially, changing METAL's weighting scheme alone would NOT remove the heterogeneity hits:** running the exact same sample-size Z formula on ordinary p-values yields only `2 / 4,050` hits (both zero-p underflow rows), whereas switching to inverse-variance weighting on the CMS estimates yields **`499 / 4,050`** hits (`30 / 65`: `22` HC-only, `8` ME/CFS-only) using unadjusted CMS effects and **`534 / 4,050`** (`17 / 65`: `15` HC-only, `2` ME/CFS-only) using WC-adjusted CMS effects — **more** than the paper's `65`.
   - **The main mechanism is unequal CMS conditioning acting through two distinct routes:** Across the `61` non-underflow hits, all covariates together absorbed a median **`89.0%` vs `20.4%`** of variance in ME/CFS vs HCs (ordinary covariates alone: `13.4%` vs `14.2%`); **the metabolite proxies alone absorbed `87.1%` vs `0.6%`**:
     - *Route 1 — `38` "ME/CFS only" pairs (variance/p-value shrinkage):* Conditioning on a median `8.0` vs `0.0` metabolite proxies left the patient-on-control slope near constant (`+1.34` ordinary → `+1.36` CMS) while shrinking patient p-values in **`38 / 38`** pairs, producing Z-score divergence.
     - *Route 2 — `26` "HC only" pairs (effect-size removal in patients):* Conditioning on many more correlated proxies in patients (`median 15.0` vs `2.5` in HCs) **removed most of the patient effect itself**, collapsing the patient-on-control slope from **`+0.73` (ordinary) to `-0.07` (CMS)** (and shrinking patient p-values in only `8/26` pairs). For example, at `LDLR` (`rs6511720–LDL_P`, `23` proxies in patients vs `0` in HCs), the patient effect drops from **`+0.156` (ordinary) to `-0.013` (CMS)** while the control effect stays **`+0.222`** — creating an apparent effect-size difference that inverse-variance testing on CMS estimates cannot remove. Across all `275` HC-only rows with patient `Yrsq ≥ 0.80` and HC `Yrsq < 0.30`, the patient-on-control slope collapses identically from **`+0.99` (ordinary) to `+0.04` (CMS)**.
   - *Important exception — asymmetry is not universal:* `SCGN` (`94% vs 99%` absorbed variance, `11 vs 10` proxies), `ADAP1` (`95% vs 91%`), and `CD40` (`85% vs 71%`) show high absorbed variance in **both** groups, so the asymmetric-conditioning explanation does not apply to those three loci. Furthermore, under CMS standard errors, `HSD11B1`, `SCGN`, `LINC01701`, `ADAP1`, `NR1H3`, and `CD40` all pass `P < 1.23e-5` when using **unadjusted** CMS effects (`P = 5.59e-10` to `9.56e-6`), and only fail (`0/3`, `0/3`) after Winner's-Curse shrinkage (`P = 2.58e-5` to `0.0107`); it is the **ordinary-regression comparison (`0/65`, `0/4,050`)** that settles them cleanly.
4. **Four zero-p underflow rows (including `CPS1`):**
   - `31` rows in `Data S6` have `c2_pval = 0` in the `36,033` controls; **`4`** of the `65` heterogeneity hits are zero-p rows entered as `1e-300`: `CPS1 rs1047891–Gly` (`reported Q = 69.95, P = 6.07e-17`), `TMEM258 rs102275–Unsaturation` (`Q = 33.70, P = 6.44e-9`), `TMEM258 rs102275–Omega_3_pct` (`Q = 22.79, P = 1.81e-6`), and `TMEM258 rs102274–Omega_3` (`Q = 19.62, P = 9.44e-6`).
   - `CPS1 rs1047891–Gly` shows **no significant difference in any version (`p = 0.034–0.939` before correcting for `4,053` tests)**: ordinary regression `β = -0.668 vs -0.572 (P = 0.034)`, unadjusted CMS `P = 0.289`, WC-adjusted CMS `P = 0.939`. For `rs102275–Unsaturation`, replacing the `1e-300` cap on the Z scale still leaves `Q = 15.7–20.2` (so underflow is only part of the reason on the Z scale), whereas effect-size comparison is cleanly null (`P = 0.497` ordinary, `0.905` unadjusted CMS, `0.758` WC-adjusted CMS).
5. **Context on the three ME/CFS-specific loci (`HSD11B1`, `SCGN`, `LINC01701`):**
   - The paper transparently prints the ordinary p-values in `Data S3` (`6.503e-5`, `0.04877`, `0.05321`) and notes that CMS found `4.3×` more associations. In fact, `91 / 112` ME/CFS hits require CMS to reach `1.61e-9` — and **`83 / 91`** of those are genome-wide significant in controls' ordinary regression — so needing CMS alone is not evidence against a hit. The stronger observation for `HSD11B1`, `SCGN`, and `LINC01701` is that none show association in `36,033` controls (`HC ordinary P = 0.064–0.613`, `HC CMS P = 0.564–0.613`) and none pass ordinary-regression heterogeneity (`P = 9.78e-5`, `0.0931`, `0.0680`).
6. **DeGAs/GREAT pathways (`Table S2` & `Data S8`):**
   - By panel design, `114 / 135` NMR traits are lipids, lipoproteins, or fatty acids; parsing Supplemental Table S2 from `mmc1.pdf` confirms lipoproteins and fatty acids account for **`99.97%–100.00%`** of biomarker variance across all `24` DeGAs components (non-lipid max `0.024%`).
   - Within GREAT's stated `±1,000 kb` window (`Data S8`), **`18/18`** variants assigned to `SLC18A1` (`20/24` PCs; which the paper itself notes was not significant in its own summary statistics) are shared directly with `LPL`, **`6/7`** `NLRC5` variants (`10/24` PCs) with `CETP`, **`8/9`** `AQP9` variants (`8/24` PCs) with `LIPC`, and **`4/8`** `FEN1` variants with `FADS1` (`TMEM258`: `0/7` shared with `FADS1`). `DDR1` is discussed by the paper as a collagen receptor / mechanical-signaling locus (distinct from inflammation).

---

## What Is Verified vs. What Remains Open

| Domain | Verified Directly from Public Data (`mmc2.xlsx`, `mmc1.pdf`, Mendeley `ch3mb4x8jk.1`) | What Remains Open |
|---|---|---|
| **Raw UKB metabolite shifts (`Data S2`)** | **Reproduces:** `87/135` metabolites differ at `BH p.adj < 0.05` in unadjusted Wilcoxon tests (`GlycA d = +0.335 [+0.268, +0.402]`, `VLDL_TG +0.122 [+0.055, +0.189]`, `HDL_CE -0.146 [-0.213, -0.079]`, `Creatinine -0.173 [-0.240, -0.106]`). | `Data S2` tests raw unadjusted distributions while ME/CFS vs HCs differ in sex (`75.2% vs 53.2%` female), medications (`19.4% vs 0.8%` cholesterol-lowering; `40.1% vs 0.2%` blood-pressure), and listed comorbidities (`6.5%–25.5%` vs `0%`); covariate-adjusted shifts require individual-level UK Biobank data. |
| **Shared general-population mQTLs (`Data S3`)** | **Reproduces:** `104/112` replicate in UKB HCs at `P < 5e-8` (`107/112` at `P < 1e-3`). `91/112` require CMS in ME/CFS, of which `83/91` are genome-wide significant in controls' ordinary regression. | None — these are robust population mQTLs. |
| **`65` heterogeneity hits (`Data S6` + Mendeley full stats)** | **Settled at `0/65` (`0/4,050`) in ordinary regression:** Exact METAL sample-size Z match across all `4,050/4,050` computable rows (`r = 1.000000`, max err `0.0005`, adjusted signs used on `95` flipped rows). Main driver is unequal CMS conditioning (`87.1% vs 0.6%` proxy variance; in `26` HC-only pairs patient-on-control slope drops `+0.73 → -0.07`; IVW on CMS gives `499` unadj / `534` adj hits) plus `4` zero-p rows entered as `1e-300`. | Ordinary regression has `80%` power at `P < 1.23e-5` only for differences of `~0.27 SD` (median `SE_diff = 0.0516`), so smaller real `G × ME/CFS` interactions are not excluded. |
| **`3` ME/CFS-specific loci (`HSD11B1`, `SCGN`, `LINC01701`)** | No association in `36,033` controls (`HC ord P = 0.064–0.613`, `HC CMS P = 0.564–0.613`); ordinary ME/CFS-vs-HC heterogeneity `P = 9.78e-5` (`HSD11B1`, smallest of `4,050`), `0.0931` (`SCGN`), `0.0680` (`LINC01701`). Under CMS SEs, all 3 pass unadjusted (`5.59e-10–9.56e-6`) and fail WC-adjusted (`2.58e-5–0.0107`). Note `SCGN` has similar absorbed variance in both groups (`94% vs 99%`). | Independent external replication without multi-metabolite CMS conditioning is needed to evaluate `HSD11B1 rs2179311` (`ordinary P = 9.78e-5`). |
| **DeGAs/GREAT pathways (`Table S2`, `Data S8`)** | `114/135` panel traits are lipids/fatty acids by design; lipoproteins + fatty acids carry `99.97%–100.00%` of variance across all `24` PCs. Within GREAT's stated `±1,000 kb` window, `18/18` `SLC18A1` variants share `LPL`, `6/7` `NLRC5` share `CETP`, `8/9` `AQP9` share `LIPC`. | Fine-mapping/colocalization against non-lipid traits has not been performed. |

---

## Specific Questions for Authors / Reviewers

1. **Ordinary vs. CMS heterogeneity (`0 / 4,050` in ordinary regression):** Because comparing the authors' own deposited ordinary-regression estimates (`_betaMA`, `_pvalMA` in Mendeley `doi:10.17632/ch3mb4x8jk.1`) yields `0 / 65` (`0 / 4,050`) Bonferroni-significant heterogeneity hits, while unequal CMS proxy selection (`median 15 vs 2.5` proxies in the `26` HC-only pairs) collapses the patient-on-control effect slope from `+0.73` to `-0.07`, could future analyses evaluate ME/CFS–control genetic heterogeneity using matched covariate sets or ordinary regression?
2. **Exact `METAL` configuration and zero-p handling:** Could the authors confirm that `Data S6` used METAL's sample-size Z-score scheme with `p = 0` entered as `1e-300` and signs taken from `cfs_beta_adj` (`4,050/4,050` exact match to 3 decimals)?
3. **Covariate-adjusted metabolite comparison (`Data S2`):** In UK Biobank, how many of the `87/135` unadjusted NMR differences remain significant after adjusting for age, sex, BMI, fasting time, physical activity, medications (`19.4%–40.1%` vs `0.2%–0.8%`), and comorbidities (`6.5%–25.5%` vs `0%`)?
4. **GREAT regulatory window sensitivity (`±1,000 kb`):** If GREAT enrichment on the `24` DeGAs components is restricted to proximal windows or conditioned on lead variants at `LPL`, `CETP`, `LIPC`, and `FADS1/2`, do distal attributions such as `SLC18A1`, `NLRC5`, and `AQP9` persist?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`, `requests`, `openpyxl`, `pypdf`):

```bash
# Full live reproduction including streamed SHA-256-verified Mendeley full summary statistics (~3.5 min cold):
OMP_NUM_THREADS=1 python reproduce.py

# Fast workbook-only checks (~6 s):
OMP_NUM_THREADS=1 python reproduce.py --skip-mendeley
```

### Heterogeneity Survival Across Formulations (`P < 1.23e-5`, All `4,050` Computable Rows)

| Heterogeneity Formulation | Of `65` Published Hits | Of All `4,050` Rows | Note |
|---|---:|---:|---|
| **Ordinary regression (authors' own `_betaMA` & SEs)** | **`0 / 65`** | **`0 / 4,050`** | Min `P = 9.78e-5` (`HSD11B1`); `80%` power MDE `= 0.27 SD` (`med SE_diff = 0.0516`) |
| Sample-size Z formula on ordinary p-values (`_pvalMA`) | `2 / 65` | `2 / 4,050` | Both are `p = 0` underflow rows |
| Inverse-variance on CMS estimates (unadjusted `cfs_beta`) | `30 / 65` (`22` HC-only, `8` ME-only) | **`499 / 4,050`** | Switching METAL scheme alone gives *more* hits, not fewer |
| Inverse-variance on CMS estimates (WC-adjusted `cfs_beta_adj`) | `17 / 65` (`15` HC-only, `2` ME-only) | **`534 / 4,050`** | Canonical lipid loci with severe proxy imbalance |
| Published `METAL` sample-size Z on CMS (`p=0 -> 1e-300`, `adj` sign) | `65 / 65` | `65 / 4,050` | Exact `4,050/4,050` reproduction (`r = 1.000000`, max err `0.0005`) |

### Highlighted Loci Detail (Ordinary vs. CMS Estimates from Mendeley `doi:10.17632/ch3mb4x8jk.1`)

| Gene (`gene_ass`) | SNP | Biomarker | Ordinary `β` (`ME vs HC`) | Ordinary `P` | CMS Unadj `P` | CMS WC-Adj `P` | Absorbed Var (`ME vs HC`, Proxies) |
|---|---|---|---:|---:|---:|---:|---:|
| `CPS1` | `rs1047891` | `Gly` | `-0.668 vs -0.572` | `0.0337` | `0.289` | `0.939` | `39% vs 0%` (`24 vs 8`) |
| `HSD11B1` (`CAMK1G`) | `rs2179311` | `XL_VLDL_PL` | `+0.324 vs +0.006` | **`9.78e-5`** | `8.13e-9` | `0.00552` | `89% vs 23%` (`11 vs 0`) |
| `SCGN` (`CARMIL1`) | `rs13203202` | `Total_FA` | `-0.095 vs -0.013` | `0.0931` | `5.59e-10` | `2.58e-5` | `94% vs 99%` (`11 vs 10`) |
| `LINC01701` | `rs12402423` | `LDL_FC` | `+0.191 vs +0.008` | `0.0680` | `9.56e-6` | `0.0107` | `96% vs 4%` (`17 vs 0`) |
| `ADAP1` | `rs10951261` | `ApoB` | `-0.074 vs +0.025` | `0.0435` | `2.88e-7` | `0.00208` | `95% vs 91%` (`13 vs 4`) |
| `NR1H3` | `rs4752983` | `L_HDL_P` | `+0.023 vs -0.040` | `0.221` | `6.65e-9` | `0.000232` | `94% vs 66%` (`6 vs 6`) |
| `CD40` | `rs10432735` | `L_LDL_CE` | `+0.053 vs -0.032` | `0.204` | `2.58e-7` | `0.00144` | `85% vs 71%` (`6 vs 3`) |

### Four Control `p = 0` Underflow Rows Among the `65` Hits (`Data S6` + Mendeley)

| Gene | SNP | Biomarker | Reported `Q` (`P`) | Uncapped-Z `Q` | Ordinary `β` (`ME vs HC`, `P`) | CMS Raw `P` / WC-Adj `P` |
|---|---|---|---:|---:|---:|---:|
| `CPS1` | `rs1047891` | `Gly` | `69.95` (`6.07e-17`) | `5.2–9.6` | `-0.668 vs -0.572` (`0.034`) | `0.289` / `0.939` |
| `TMEM258` | `rs102275` | `Unsaturation` | `33.70` (`6.44e-9`) | `15.7–20.2` | `+0.325 vs +0.356` (`0.497`) | `0.905` / `0.758` |
| `TMEM258` | `rs102275` | `Omega_3_pct` | `22.79` (`1.81e-6`) | `3.0–5.5` | `+0.463 vs +0.412` (`0.252`) | `0.566` / `0.871` |
| `TMEM258` | `rs102274` | `Omega_3` | `19.62` (`9.44e-6`) | `6.7–9.7` | `+0.432 vs +0.357` (`0.102`) | `0.111` / `0.240` |
