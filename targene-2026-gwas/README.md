# Slaughter, Beentjes, Khamseh & Ponting (Nov 2026) — TarGene 7-Loci Biobank ME/CFS GWAS Audit

- **Publication:** Slaughter, Labayle, Roskams-Hieter, Dibble, McGrath, Beentjes, Khamseh & Ponting, *medRxiv* v2 (posted Nov 16, 2026), DOI [`10.64898/2026.09.09.26362115v2`](https://doi.org/10.64898/2026.09.09.26362115v2)
- **Public Upstream Data & Code (Auto-Downloaded Live, `~4–5 s`):**
  1. `ME_CFS_supplementary_tables.xlsx` (`medRxiv` v2 `DC1/embed/media-1.xlsx`) — raw case/control genotype counts for all `176` UKB1 discovery (`S1`), `168` UKB2 tested (`S4`), `173` All of Us (AoU) tested (`S5`), and `7` claimed "replicated" SNPs (`S2`, `S3`).
  2. `UKB1_Downsampled_Results.csv` (`github.com/edbiomedai/post_analyses_biobank_mecfs`) — exact estimator column (`WTMLE_TUNEDXGBOOST_TUNEDXGBOOST`).
  3. `TMLE.jl` source (`github.com/TARGENE/TMLE.jl`: `src/counterfactual_mean_based/estimators.jl` and `src/testing.jl`).

---

## Plain-English Summary

Slaughter et al. (*medRxiv* v2, Nov 2026) applied a machine-learning genetic estimator (`TarGene` / `TMLE.jl` with tuned XGBoost) to UK Biobank and *All of Us*, reporting `15` genome-wide significant ME/CFS discovery loci and `7` replicated loci (mostly rare variants where the minor allele appeared protective). When we run standard exact Fisher and Score tests directly on **the preprint's own published genotype count tables**, **zero** UKB2 loci (`0/168`), **zero** *All of Us* loci (`0/173`), and **zero** UKB1 discovery hits (`0/176` at `< 5 × 10⁻⁸`) survive — in fact, **`0/5`** *All of Us* "replications" even reach nominal `p < 0.05`, and `CSMD1 rs73175505` (`6` heterozygous cases vs `1,217` controls) has exact Fisher `p = 0.0348` rather than the reported `3.33 × 10⁻⁷` (`104,474×` smaller). Inspecting the live `TMLE.jl` source code explains why: at `1:89` case–control imbalance and low minor-allele frequency (`MAF ≤ 2%`), evaluating a Wald influence-curve standard error in-sample after non-cross-fitted XGBoost causes the SE to collapse whenever rare-variant case counts fluctuate downward, passing a `Table S9` calibration check at `α = 0.05` while inflating false positives **`~1,500×` to `10,000×`** in the extreme `p < 5 × 10⁻⁸` protective tail. This matters because the reported associations are calibration artifacts of small-count Wald/in-sample inference rather than replicated ME/CFS risk loci, though it does not rule out true genetic signals detectable with properly calibrated GWAS methods (such as saddlepoint-approximated Score tests or larger case cohorts).

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - Computing exact Fisher and 1-df Pearson Score tests on the preprint's own genotype counts yields **`0 / 168`** UKB2 BH-FDR replications (`source-matched min q_BH = 0.298`; `2×2`-het Fisher `0.766`), **`0 / 173`** AoU BH-FDR replications (`0.926` / `1.000`), **`0 / 5`** claimed AoU replications reaching nominal exact `p < 0.05` (`p = 0.0593–0.1433`), and **`0 / 176`** UKB1 hits reaching `< 5 × 10⁻⁸`.
  - By raw genotype counts, `174/176` discovery hits have rarer minor alleles in cases (`158/176 = 89.8%` with `β₁ < 0`), yet in independent UKB2 only `89/168 (53.0%)` keep the discovery direction (median case/control allele-frequency ratio `1.00`).
  - Live source inspection confirms `176/176` rows used non-cross-fitted `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` (`resampling = nothing`) with asymptotic `OneSampleTTest` on `σ̂ = std(IC)`. Exact hypergeometric null checks at the preprint's own `MAF < 2%` counts show near-nominal size at `α = 0.05` (`0.0563`) alongside `1,464×` depletion-side inflation at `p < 5 × 10⁻⁸`.
- **Remains open (not established by this check):**
  - Because individual-level UK Biobank and *All of Us* covariates are controlled-access, this audit evaluates the unadjusted `2×2` / `2×3` genotype tables published in `ME_CFS_supplementary_tables.xlsx` rather than re-running covariate-adjusted individual-level `SAIGE`/`REGENIE` models.
  - This audit demonstrates miscalibration of the current `TMLE.jl` low-MAF binary-trait setup — it does not exclude genuine genetic signals in ME/CFS under properly calibrated GWAS methods (e.g., Firth / SPA Score tests) or cross-fitted TMLE with calibrated small-count inference.

## Specific Questions for Authors / Reviewers

1. **Covariate-adjusted exact / SPA comparison:** If the `7` claimed replicated loci and `15` UKB1 genome-wide hits are tested in UKB1, UKB2, and *All of Us* using a saddlepoint-approximated (SPA) or Firth-corrected Score test (`SAIGE` or `REGENIE`, including full ancestry PCs and covariates), do any reach genome-wide significance or BH-FDR replication?
2. **Cross-fitting & extreme-tail null calibration:** Why did `UKB1_Downsampled_Results.csv` run `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` with `TMLE.jl`'s default `resampling = nothing` (no cross-fitting), and what happens to `Table S9` calibration when evaluated at GWAS thresholds (`p < 10⁻⁵` and `p < 5 × 10⁻⁸`) rather than `α = 0.05`?
3. **Directional asymmetry (`174/176` protective in UKB1 vs `53.0%` in UKB2):** How do the authors reconcile `174/176` discovery hits having rarer minor alleles in cases with near-50/50 directional concordance (`89/168 = 53.0%`, median allele-frequency ratio `1.00`) in independent UKB2?

---

## Exact Numbers & Reproduction

### 1. Exact Recalibration of All 7 Claimed "Replicated" Loci on Their Own Raw Genotype Counts

- **UKB2 replication (`S4`, `168` SNPs):** **`0 / 168`** survive BH-FDR (**source-matched exact `min q_BH = 0.298`**; pure 2×2 heterozygote exact Fisher **`min q_BH = 0.766`**); only `11/168 (6.5%)` reach nominal `p < 0.05` (chance expectation `5%`). At **`CSMD1 rs73175505`**, `6` heterozygous cases vs `1,217` heterozygous controls yields **Exact Fisher `p = 0.0348` (`Score p = 0.0346`)** — the reported TarGene `p = 3.33 × 10⁻⁷` is **`104,474×` smaller than exact Fisher `p`**.
- **All of Us replication (`S5`, `173` SNPs):** **`0 / 173`** survive BH-FDR (**source-matched `min q_BH = 0.926`**; 2×2-het Fisher `1.000`); only `5/173 (2.9%)` reach `p < 0.05`; and **`0 / 5` claimed AoU "replicated" loci even reach nominal exact `p < 0.05`** (`Fisher p = 0.0593–0.1433`, reported `p` is **`114×–1,187×` smaller than exact Fisher `p`**).
- **UKB1 discovery (`S1`, `176` SNPs) & failed direction replication:** **`0 / 176`** reach exact Fisher or Score `p < 5 × 10⁻⁸` (vs `15` claimed GWS hits; `#1` hit `rs115349603` has `15` het cases vs `2,946` ctrls → `Fisher p = 6.74 × 10⁻⁴`, reported `p = 7.20 × 10⁻¹⁰` is **`936,367×` smaller**; median UKB1 ratio `445.2×`). By raw genotype counts, the minor allele is rarer in cases for **`174 / 176`** discovery hits (`158 / 176 = 89.8%` by reported `β₁ < 0`), yet in independent UKB2 only **`89 / 168 (53.0%)`** keep the discovery direction (median UKB2 case/control allele-frequency ratio **`1.00`**).

| Replication Cohort | rsID (Gene) | MAF | Case `het/hom2` | Ctrl `het` | TarGene `β₁` | TarGene `SE₁` | Raw Wald `SE₁` | Exact Score `SE₁` | **TarGene `p`** | **Exact Fisher `p`** | **Score `p`** | **Ratio (`Fisher / TG`)** |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **UKB2** | `rs73175505` (`CSMD1`) | `0.0220` | `6 / 0` | `1,217` | `-0.00710` | **`0.00139`** | `0.00210` | `0.00306` | **`3.33 × 10⁻⁷`** | **`0.0348`** | `0.0346` | **`104,474×`** |
| **UKB2** | `rs117553493` (`CLYBL`) | `0.0205` | `6 / 0` | `1,153` | `-0.00582` | **`0.00165`** | `0.00220` | `0.00314` | **`4.34 × 10⁻⁴`** | **`0.0450`** | `0.0497` | `104×` |
| **AoU** | `rs261902` (`BICD1`, *joint*) | `0.1707` | `98 / 4` | `9,386` | `-0.00114` | `0.00116` | `0.00126` | `0.00129` | **`5.71 × 10⁻⁵`** | **`0.0593` (NS)** | `0.0617` | `1,038×` |
| **AoU** | `rs76847656` (`16p11.2/TUFM`) | `0.0161` | `6 / 0` | `1,063` | `-0.00489` | **`0.00127`** | `0.00236` | `0.00325` | **`1.17 × 10⁻⁴`** | **`0.0997` (NS)** | `0.0829` | `851×` |
| **AoU** | `rs115186419` (`ETV5`) | `0.0132` | `5 / 0` | `869` | `-0.00504` | **`0.00131`** | `0.00262` | `0.00359` | **`1.18 × 10⁻⁴`** | **`0.1405` (NS)** | `0.1254` | `1,187×` |
| **AoU** | `rs74963073` (`GRIN2A`) | `0.0121` | `4 / 1` | `789` | `-0.00528` | **`0.00144`** | `0.00258` | `0.00376` | **`2.52 × 10⁻⁴`** | **`0.1195` (NS)** | `0.1018` | `474×` |
| **AoU** | `rs72741654` (`RORA`) | `0.0169` | `7 / 1` | `1,106` | `-0.00478` | **`0.00148`** | `0.00244` | `0.00319` | **`1.25 × 10⁻³`** | **`0.1433` (NS)** | `0.1227` | `114×` |

- Across the 7 claimed replications, TarGene's reported SE (`se1_tg`) sits **`2.20×`** below the exact null Score SE (`se_score1`) and **`1.65×`** below even the unadjusted small-sample Wald SE (`se_wald1`)!

### 2. Exact Two-Barrel Software Mechanism (Verified Live in `edbiomedai` & `TMLE.jl`)
1. **Barrel 1 — Small-count protective-tail Wald IC SE shrinkage (`1:89` binary imbalance × `MAF ≤ 0.025`):** `TMLE.jl/src/testing.jl` tests `H₀: Ψ = 0` via asymptotic `OneSampleTTest` using `σ̂ = std(IC)` (`estimators.jl`) evaluated at the *observed* cell rates `p̂₁ = c₁ / n₁`. When a rare-variant case count fluctuates down (`c₁ = 6` vs expected `13.6`), `SE_wald` shrinks sharply while upward fluctuations expand `SE_wald` — driving substantial false-positive inflation **exclusively in the protective (`β₁ < 0`) direction** (explaining why `89.8%` of UKB1 hits and `7/7` replications are protective!).
2. **Barrel 2 — Non-cross-fitted `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` (`resampling = nothing`):** Live inspection of `UKB1_Downsampled_Results.csv` confirms all `176/176` rows used vanilla non-cross-fitted `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` (`TMLE.jl` default `resampling = nothing`). Evaluating influence-curve residuals in-sample after tuned XGBoost fitting collapses `se1_tg` an additional `1.4–2.0×` below unadjusted Wald SE in tiny `4–15`-case cells.

### 3. Addressing the Preprint's `Table S9` (`α = 0.05`) Null Check: Exact Hypergeometric Tail Size & `200,000`-SNP Monte Carlo
The preprint's `Table S9` null simulation evaluated coverage at `α = 0.05` (`~95%`), where left-tail excess and right-tail deficit largely cancel — **missing extreme GWAS-tail false-positive inflation at `p < 5 × 10⁻⁸`**:
- **Exact hypergeometric null calculation at the preprint's own UKB1 genotype counts (`MAF < 2%`, `n = 93` S1 variants):** A plain Wald risk-difference test has median size **`0.0563`** at `α = 0.05` (appearing near-nominal in `Table S9`), yet has median depletion-side size **`3.66 × 10⁻⁵` (`1,464×` the one-sided nominal `2.5 × 10⁻⁸`)** at `p < 5 × 10⁻⁸` — exclusively on the protective/depletion side (`174/176` S1 variants). Note that plain Wald accounts for roughly half of the gap between exact and reported `p`-values (`1 / 15` reported GWS hits reaches `5 × 10⁻⁸` under plain Wald alone), with Barrel 2's in-sample XGBoost SE deflation supplying the remainder.
- **`200,000`-SNP null Monte Carlo (`N = 114,400`, `1.11%` prevalence, `MAF = 0.015`):**

| Method (`MAF = 0.015`, `200,000` Null SNPs) | `95%` Coverage | `FPR (p < 10⁻⁴)` (`Fold`) | `FPR (p < 10⁻⁵)` (`Fold`) | **`FPR (p < 5 × 10⁻⁸)` (`Fold`)** | `% Protective (β < 0)` at `p < 10⁻⁴` |
|---|---:|---:|---:|---:|---:|
| **`Score_ExactNull`** (`SAIGE`/`REGENIE`-style) | `95.5%` | `2.15 × 10⁻⁴` (`2.2×`) | `4.0 × 10⁻⁵` (`4.0×`) | **`0.0` (`0 / 200,000`)** | `9.3%` |
| **`Wald_IC_SmallCount`** (Barrel 1 alone) | `94.4%` | `1.11 × 10⁻³` (`11.1×`) | `2.45 × 10⁻⁴` (`24.5×`) | **`2.5 × 10⁻⁵` (`500×`)** | **`100.0%`** |
| **`Wald_IC × 1.15` SE deflation** | `91.1%` | `2.08 × 10⁻³` (`20.8×`) | `1.11 × 10⁻³` (`110.5×`) | **`1.30 × 10⁻⁴` (`2,600×`)** | **`98.1%`** |
| **`Wald_IC × 1.35` SE deflation** *(still milder than UKB2/AoU `1.65×`!)* | `86.0%` | `7.25 × 10⁻³` (`72.5×`) | `3.73 × 10⁻³` (`373×`) | **`5.35 × 10⁻⁴` (`10,700×`)** | **`91.9%`** |

### 4. Context From External Public GWAS Summary Statistics (Not Downloaded by `reproduce.py`)
*Scope transparency:* `reproduce.py` downloads only the lightweight (`<250 KB`) `medRxiv` and GitHub files above and runs in `<5 s`. Separately, checking public GWAS summary statistics from `DecodeME` (`15,579` cases, `OSF rgqs3`), US Veterans `MVP` (`GCST90479178`), and `FinnGen R13 PVFS` (`G6_POSTVIRFAT`) shows **`0 / 13`** replication across all 7 loci + 5 `CLYBL` credible-set variants + the canonical functional loss-of-function stop-gain **`CLYBL Arg259*` (`rs41281112`, DecodeME GWAS-1 `p = 0.946`, MVP `p = 0.204`, FinnGen `p = 0.517`)**, and **`0 / 176`** UKB1 discovery SNPs surviving BH-FDR in DecodeME (`4.8%` `p < 0.05`, median `p = 0.489`), MVP (`3.0%`), or FinnGen (`6.9%`).

### Run

```bash
python targene-2026-gwas/reproduce.py
# Optional: --n-sim 50000  (default 200000 runs in ~4–5 seconds total)
```
