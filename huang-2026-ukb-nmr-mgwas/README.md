# Huang et al. (2026) — UK Biobank NMR Metabolite GWAS in ME/CFS (`PMC12796752`)

- **Publication:** Huang K, Muneeb M, Thomas N, Schneider-Futschik EK, Gooley PR, Ascher DB, Armstrong CW. *Exploring a genetic basis for the metabolic perturbations in ME/CFS using UK biobank.* *iScience* **29**(1):114316 (Jan 2026). PMID: `41536999` | PMCID: `PMC12796752` | DOI: [`10.1016/j.isci.2025.114316`](https://doi.org/10.1016/j.isci.2025.114316)
- **Public Upstream Data (Auto-Downloaded Live, `~6–7 s`):** Official supplementary workbook (`mmc2.xlsx`, Data S1–S8) and Supplemental Information (`mmc1.pdf`, Table S2), fetched directly from NCBI's public Open Access AWS S3 archive (`pmc-oa-opendata`).
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (zero authentication, zero hardcoded headline numbers, zero participant IDs).

---

## Plain-English Summary

Huang et al. (*iScience*, 2026) analyzed 135 nuclear magnetic resonance (NMR) blood metabolites in 875 UK Biobank participants with self-reported ME/CFS and 36,033 healthy controls (HCs) who reported no baseline medical conditions. The paper reported four headline findings: (1) widespread blood metabolite differences between ME/CFS and controls, (2) 112 metabolite quantitative trait loci (mQTLs) in ME/CFS including ME/CFS-specific variants mapped to `HSD11B1`, `SCGN`, and `LINC01701`, (3) 65 SNP–metabolite pairs with statistically heterogeneous genetic effects between ME/CFS and controls — highlighting `CPS1` (`rs1047891–Gly`) and immune-regulatory loci `ADAP1`, `NR1H3`, and `CD40` — and (4) 24 latent genetic–metabolic components (DeGAs) enriched via GREAT for neurotransmitter transport (`SLC18A1`), innate immunity (`NLRC5`), and extracellular matrix / collagen binding (`DDR1`).

Reanalyzing the authors' deposited summary workbook (`mmc2.xlsx`) and Supplemental Table S2 (`mmc1.pdf`) cleanly separates solid general-population biochemistry from analytical artifacts:

1. **What DOES reproduce:** Most of the 112 ME/CFS mQTLs are real, well-known general-population lipid and amino-acid mQTLs (`104/112` replicate at `P < 5e-8` and `107/112` at `P < 1e-3` in the 36,033 UK Biobank HCs), and the raw unadjusted case–control metabolite differences (`87/135` at `BH p.adj < 0.05`, e.g., elevated `GlycA` `d = +0.335 [0.268, 0.402]` and `VLDL_TG`, lower `HDL_CE` and `Creatinine`) accurately reproduce the unadjusted UK Biobank distributions (where `PMC12796752` Table 1 reports `75.2% vs 53.2%` female, `19.4% vs 0.8%` cholesterol-lowering medication, and `40.1% vs 0.2%` blood-pressure medication in ME/CFS vs HCs).
2. **Exact reverse-engineering of a `METAL` configuration mismatch (`r = 0.998706`):** Although the authors computed Winner's-Curse-adjusted ME/CFS effect sizes (`cfs_beta_adj`) and ran Cochran's `Q` heterogeneity tests in `METAL`, exact reverse-engineering across all `3,954` non-underflow rows of `Data S6` (`Pearson r = 0.998706`, median ratio `Q_repro / HetChiSq = 0.99975`, median absolute difference `0.00133`) confirms that `METAL` ran its default **`SCHEME SAMPLESIZE`** (converting raw `CMS` p-values into sample-size-weighted Z-scores with `N = 875` vs `N = 36,033`) rather than inverse-variance weighting on effect sizes and standard errors.
3. **Two mechanical failure modes explain the 65 reported heterogeneity hits:**
   - **Double-precision `P = 0` underflow (`4` of the `65` hits):** In the `N = 36,033` HC cohort, 31 massive population mQTLs underflowed double precision (`c2_pval = 0`), capping the HC Z-score while leaving the ME/CFS Z-score uncapped. Consequently, the study's single strongest heterogeneity hit — `CPS1 rs1047891–Gly` (reported `METAL Q = 69.95, P = 6.07e-17`) — has virtually identical effect sizes in ME/CFS and HCs (`cfs_beta_adj = -0.5757` vs `c2_beta = -0.5726`, a `0.6%` difference; true IVW `diff = -0.0032 [-0.0895, +0.0832], Q = 0.0052, P = 0.9428`). The exact same underflow produced spurious heterogeneity across three `FADS/TMEM258` rows: `rs102275–Unsaturation` (`true Q = 0.0882, P = 0.7664` vs reported `P = 6.44e-9`), `rs102275–Omega_3_pct` (`true Q = 0.0245, P = 0.8755` vs `1.81e-6`), and `rs102274–Omega_3` (`true Q = 1.2995, P = 0.2543` vs `9.44e-6`).
   - **Asymmetric CMS variance reduction (`R² = 0.885` vs `0.197`):** Across the `61` non-underflow heterogeneity hits, Covariate Multi-phenotype Studies (CMS) conditioning absorbed a median **`88.5%`** of residual variance in ME/CFS (`IQR 0.727–0.944`) versus only **`19.7%`** in HCs (`IQR 0.140–0.288`), shrinking ME/CFS p-values relative to HC p-values without reflecting genuine biological divergence (compounded by adjusting for cholesterol-lowering medication and comorbidities that are `19.4%–40.1%` prevalent in ME/CFS vs `0.2%–0.8%` in HCs). Using standard GWAS standard errors, **`0 / 65`** heterogeneity hits survive Bonferroni correction (`P < 1.23e-5`, min `P = 4.326e-5` raw CMS betas; `7.022e-5` WC-adjusted betas). Even using CMS standard errors with Winner's-Curse-adjusted betas, **`0 / 3`** ME/CFS-unique loci (`HSD11B1`, `SCGN`, `LINC01701`), **`0 / 3`** immune-regulatory loci (`ADAP1`, `NR1H3`, `CD40`), and **`0 / 1`** `CPS1` survive `P < 1.23e-5`; the `17 / 65` rows that remain are canonical lipid loci (`LDLR`, `LPL`, `LIPC`, `FADS2`, `CELSR2`, `PLTP`, `TRIB1`, `ZPR1`, `SMARCA4`, plus two `CETP` variants `rs1800775`/`rs1532624` annotated `NLRC5` in `Data S6`) exhibiting extreme ME/CFS implied `R²` (`median 0.974` vs `0.205` in HCs).
4. **The 3 ME/CFS-unique mQTLs depend entirely on high-`R²` CMS conditioning:** Neither `HSD11B1` (`rs2179311–XL_VLDL_PL`), `SCGN` (`rs13203202–Total_FA`), nor `LINC01701` (`rs12402423–LDL_FC`) reaches genome-wide significance in standard linear GWAS (`Standard_pval = 6.503e-5`, `0.04877`, and `0.05321`, respectively). They cross `1.61e-9` only after CMS conditions on `11–17` correlated NMR metabolites (`CMS R² = 0.726–0.873`, inflating effective sample size `3.7x–7.9x`), none replicate in `36,033` HCs (`c2_pval = 0.564–0.613`), and **`0 / 3`** survive Bonferroni heterogeneity (`P < 1.23e-5`) under raw standard-GWAS differences (`p = 3.78e-4`, `0.0516`, `0.0879`), WC-adjusted Standard-SE tests (`P_STD_WC = 0.321`, `0.295`, `0.530`), or CMS-SE WC-adjusted tests (`P_CMS = 3.20e-5` to `0.0113`).
5. **DeGAs/GREAT non-lipid pathways reflect `±1 Mb` bystander attribution near canonical lipid and MHC loci:** Parsing Supplemental Table S2 directly from `mmc1.pdf` shows lipoproteins and fatty acids account for **`99.97%–100.00%`** of biomarker variance across every single one of the 24 DeGAs components (amino acids, ketones, inflammation, fluid balance, and glycolysis combined contribute `<= 0.024%` in every component). GREAT's `±1,000 kb` distal regulatory window maps variants from canonical lipid loci (`LPL`, `CETP`, `FADS1/2`, `LIPC`) and the extended MHC to nearby bystander genes: `SLC18A1` (`20/24` PCs, `200 kb` from `LPL`), `NLRC5` (`10/24` PCs, `30 kb` from `CETP`), `FEN1`/`TMEM258`/`MYRF` (`10–50 kb` from `FADS1/2`), `AQP9` (`8/24` PCs, `290 kb` from `LIPC`), and `NOTCH4`/`C6orf10`/`DDR1` (extended MHC).

---

## What Is Verified vs. What Remains Open

| Domain | Verified Directly from Public Data (`mmc2.xlsx` & `mmc1.pdf`) | What Remains Open |
|---|---|---|
| **Raw UKB metabolite shifts (`Data S2`)** | **Reproduces:** `87/135` metabolites differ at `BH p.adj < 0.05` in unadjusted Wilcoxon tests (`GlycA d = +0.335 [0.268, 0.402]`, `VLDL_TG d = +0.122 [0.055, 0.189]`, `HDL_CE d = -0.146 [-0.213, -0.079]`, `Creatinine d = -0.173 [-0.240, -0.106]`). | Because `Data S2` tests raw unadjusted distributions while ME/CFS and HC cohorts differ sharply in sex (`75.2% vs 53.2%` female), BMI, physical activity, and statin/antihypertensive use (`19.4% vs 0.8%`; `40.1% vs 0.2%`), how much of the unadjusted UKB shift persists after full covariate adjustment requires individual-level UK Biobank data. |
| **Shared general-population mQTLs (`Data S3`)** | **Reproduces:** `104/112` ME/CFS hits replicate at `P < 5e-8` (`107/112` at `P < 1e-3`) in the 36,033 UKB HCs — confirming genuine canonical lipid/amino-acid genetics (`CETP`, `LPL`, `LIPC`, `FADS1/2`, `CPS1`, `APOE`). | None — these are robust population mQTLs. |
| **65 `METAL` heterogeneity hits (`Data S6`)** | **Does not survive IVW testing:** `METAL` ran `SCHEME SAMPLESIZE` (`r = 0.998706`, median ratio `0.99975`, `n = 3,954`), creating spurious hits via `P = 0` underflow (`4` rows: `CPS1`, `TMEM258/FADS`) and asymmetric CMS `R²` (`0.885 vs 0.197`). Standard-SE survival is **`0 / 65`**; CMS-SE + WC-beta survival is **`0 / 3`** ME-unique, **`0 / 3`** `ADAP1`/`NR1H3`/`CD40`, and **`0 / 1`** `CPS1`. | Whether modest `G × ME/CFS` metabolic interactions (`|beta_diff| < 0.15 SD`) exist remains underpowered at `N = 875` cases (`SE_std ≈ 0.05–0.11`). |
| **3 ME/CFS-unique mQTLs (`HSD11B1`, `SCGN`, `LINC01701`)** | **CMS-dependent:** Standard linear GWAS `P = 6.503e-5`, `0.04877`, `0.05321`; HC `P = 0.564–0.613`; `0 / 3` pass Bonferroni heterogeneity (`P < 1.23e-5`) under raw standard-GWAS differences (`p = 3.78e-4–0.0879`), WC Standard-SE (`0.295–0.530`), or WC CMS-SE (`3.20e-5–0.0113`). | Independent replication in an external NMR-genotyped ME/CFS cohort without multi-metabolite CMS conditioning is needed to evaluate whether `rs2179311` (`STD_p = 6.503e-5`) is a weak real signal or chance fluctuation. |
| **DeGAs/GREAT pathways (`Table S2`, `Data S8`)** | **Lipid-dominated + `±1 Mb` bystanders:** `99.97%–100.00%` of variance across all 24 PCs is lipoproteins/fatty acids; top non-lipid gene attributions (`SLC18A1`, `NLRC5`, `FEN1`, `AQP9`, `NOTCH4`, `DDR1`) sit `10–290 kb` from canonical lipid/MHC loci. | Fine-mapping or colocalization of the non-lipid candidate genes in `Data S8` against non-lipid traits has not been performed. |

---

## Specific Questions for Authors / Reviewers

1. **Exact `METAL` configuration and weighting scheme:** Could the authors share the `METAL` script used for `Data S6` and confirm whether `SCHEME STDERR` (using `cfs_beta_adj` and corresponding standard errors) was intended rather than default `SCHEME SAMPLESIZE`?
2. **CMS covariate selection symmetry:** Why did CMS conditioning absorb a median implied `R² = 0.885` in ME/CFS versus `0.197` in HCs across the 61 non-underflow heterogeneity hits, and did including medication/comorbidity covariates that are near-zero in HCs (`0.2%–0.8%`) alter CMS residualization between cohorts?
3. **Covariate-adjusted metabolite comparison (`Data S2`):** In UK Biobank, how many of the `87/135` case–control NMR differences remain significant after adjusting for age, sex, BMI, fasting time, physical activity, and cholesterol-lowering/blood-pressure medications?
4. **GREAT regulatory window sensitivity:** If GREAT enrichment on the 24 DeGAs components is restricted to proximal gene windows (e.g., `±50 kb`) or conditioned on lead variants at `LPL`, `CETP`, `LIPC`, `FADS1/2`, and the MHC, do the neurotransmitter transport (`SLC18A1`), innate immunity (`NLRC5`), or collagen/cytoskeletal (`DDR1`) enrichments remain?

---

## Exact Numbers & Reproduction

Run [`reproduce.py`](reproduce.py) (tested with Python 3.12, `numpy`, `pandas`, `scipy`, `openpyxl`, and `pdfplumber` or `pypdf` for automated `mmc1.pdf` Table S2 extraction):

```bash
python3 reproduce.py
```

### Key Quantitative Audit Results (Reproduced Live by [`reproduce.py`](reproduce.py))

| Audit Check | Reported in Paper | Independent Reproduction (`reproduce.py`) | Verdict |
|---|---|---|---|
| `Data S2` unadjusted NMR shifts (`BH p.adj < 0.05`) | Broad lipid/inflammation differences | `87 / 135` (`GlycA d = +0.335 [0.268, 0.402]`, `VLDL_TG +0.122 [0.055, 0.189]`, `HDL_CE -0.146 [-0.213, -0.079]`) | **Reproduces** (unadjusted raw distributions) |
| `Data S3` shared general-population mQTLs | `112` ME/CFS hits | `104 / 112` replicate in UKB HCs at `P < 5e-8` (`107 / 112` at `P < 1e-3`) | **Reproduces** (canonical population mQTLs) |
| `Data S6` `METAL SCHEME SAMPLESIZE` match (`n = 3,954`) | `"Cochran's Q-test ... through METAL"` | `r = 0.998706`, median ratio `0.99975`, median `|diff| = 0.00133` | **Exact reverse-engineering** of p-value/N weighting |
| `#1` hit `CPS1 rs1047891–Gly` (`c2_pval = 0`) | `Q = 69.95, P = 6.07e-17` | `cfs_WC = -0.5757` vs `HC = -0.5726` (`0.6%` diff); true IVW `diff = -0.0032 [-0.0895, +0.0832], Q = 0.0052, P = 0.9428` | **Underflow artifact** |
| `TMEM258/FADS` underflow rows (`c2_pval = 0`, `3` rows) | `P = 6.44e-9`, `1.81e-6`, `9.44e-6` | True IVW `Q = 0.0882 (P = 0.7664)`, `0.0245 (P = 0.8755)`, `1.2995 (P = 0.2543)` | **Underflow artifact** |
| `65` heterogeneity hits — Standard SEs (`P < 1.23e-5`) | `65` hits | **`0 / 65`** (raw CMS betas min `P = 4.326e-5`; WC betas min `P = 7.022e-5`) | **0 survive** standard SEs |
| `65` heterogeneity hits — CMS SEs + WC betas (`P < 1.23e-5`) | `65` hits (incl. `HSD11B1`, `SCGN`, `LINC01701`, `ADAP1`, `NR1H3`, `CD40`, `CPS1`) | `0/3` ME-unique, `0/3` `ADAP1`/`NR1H3`/`CD40`, `0/1` `CPS1` (`17/65` canonical lipid loci incl. `CETP` [`NLRC5`-annotated], ME/CFS median `R² = 0.974` vs HC `0.205`) | **0 headline novel loci survive** |
| `3` ME/CFS-unique mQTLs (`HSD11B1`, `SCGN`, `LINC01701`) | `CMS P = 2.26e-10, 6.63e-10, 1.47e-9` | `Standard_pval = 6.503e-5, 0.04877, 0.05321`; `CMS R² = 0.726–0.873` (`11–17` covs, `3.7x–7.9x N_eff`); raw `STD_diff P = 3.78e-4–0.0879`, `WC P_STD = 0.295–0.530` | **CMS-dependent**; `0/3` GWS in standard GWAS |
| DeGAs `Table S2` lipoprotein + FA variance (`24` PCs) | Multi-pathway genetic-metabolic patterns | `99.97%–100.00%` lipoproteins + fatty acids (non-lipid max `0.024%`); top GREAT hits `SLC18A1` (`20/24` PCs, `200 kb` from `LPL`), `NLRC5` (`30 kb` from `CETP`), `FEN1`/`TMEM258` (`10–30 kb` from `FADS1`) | **Lipid variance + `±1 Mb` bystanders** |

### Highlighted Loci Interaction Detail (WC-Adjusted Betas, `Data S6`)

| Gene (`gene_ass`) | SNP | Biomarker | Reported `HetPVal` | `WC_diff` (`ME/CFS − HC`) | CMS-SE 95% CI (`P_CMS`) | Standard-SE 95% CI (`P_STD_WC`) |
|---|---|---|---|---|---|---|
| `CPS1` | `rs1047891` | `Gly` | `6.07e-17` | `-0.0032` | `[-0.0895, +0.0832]` (`0.943`) | `[-0.1060, +0.0996]` (`0.952`) |
| `HSD11B1` (`CAMK1G`) | `rs2179311` | `XL_VLDL_PL` | `6.08e-10` | `+0.0887` | `[+0.0254, +0.1521]` (`0.00603`) | `[-0.0866, +0.2640]` (`0.321`) |
| `SCGN` (`CARMIL1`) | `rs13203202` | `Total_FA` | `1.83e-09` | `-0.0511` | `[-0.0752, -0.0270]` (`3.20e-5`) | `[-0.1466, +0.0445]` (`0.295`) |
| `LINC01701` | `rs12402423` | `LDL_FC` | `3.68e-09` | `+0.0673` | `[+0.0152, +0.1193]` (`0.0113`) | `[-0.1430, +0.2775]` (`0.530`) |
| `ADAP1` | `rs10951261` | `ApoB` | `1.60e-06` | `-0.0389` | `[-0.0638, -0.0140]` (`0.00217`) | `[-0.1437, +0.0659]` (`0.467`) |
| `NR1H3` | `rs4752983` | `L_HDL_P` | `3.35e-06` | `+0.0608` | `[+0.0283, +0.0932]` (`2.44e-4`) | `[-0.0639, +0.1854]` (`0.339`) |
| `CD40` | `rs10432735` | `L_LDL_CE` | `3.59e-06` | `+0.0875` | `[+0.0335, +0.1415]` (`0.00149`) | `[-0.0484, +0.2234]` (`0.207`) |
