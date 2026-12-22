# Slaughter et al. (Nov 2026, TarGene GWAS) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every number in Sections 1–3 is computed live by `reproduce.py` from `ME_CFS_supplementary_tables.xlsx` (`medRxiv` v2 `DC1/embed/media-1.xlsx`), `UKB1_Downsampled_Results.csv` (`github.com/edbiomedai/post_analyses_biobank_mecfs`), and `TMLE.jl` source (`github.com/TARGENE/TMLE.jl`).

## 1. Exact Recalibration of All 7 Claimed Replicated Loci

Running exact Fisher and 1-df Pearson Score tests on the preprint's published genotype counts yields:

- **UKB2 replication (Table S4, 168 SNPs):** 0 of 168 pass BH-FDR (source-matched exact min q = 0.298; 2x2 heterozygote exact Fisher min q = 0.766). Only 11 of 168 (6.5%) reach nominal p < 0.05, close to the 5% chance rate. At CSMD1 `rs73175505` (6 heterozygous cases vs 1,217 controls), exact Fisher p = 0.0348 (Score p = 0.0346), whereas the reported TarGene p = 3.33e-7 is 104,474-fold smaller.
- **All of Us replication (Table S5, 173 SNPs):** 0 of 173 pass BH-FDR (source-matched min q = 0.926; 2x2 heterozygote Fisher min q = 1.000). Only 5 of 173 (2.9%) reach p < 0.05, and 0 of 5 claimed All of Us replications reach nominal exact p < 0.05 (exact Fisher p = 0.0593 to 0.1433; reported p-values are 114-fold to 1,187-fold smaller).
- **UKB1 discovery (Table S1, 176 SNPs) and direction check:** 0 of 176 reach exact Fisher or Score p < 5e-8 (versus 15 reported genome-wide hits; the top hit `rs115349603` has 15 heterozygous cases vs 2,946 controls, exact Fisher p = 6.74e-4 vs reported 7.20e-10, a 936,367-fold gap; median UKB1 ratio 445.2-fold). By raw counts, the minor allele is rarer in cases for 174 of 176 discovery hits (158 of 176, 89.8%, with negative beta1), whereas in independent UKB2 only 89 of 168 (53.0%) keep the same direction (median case/control allele-frequency ratio 1.00).

| Cohort | rsID (Gene) | MAF | Case het/hom2 | Ctrl het | TarGene beta1 | TarGene SE1 | Raw Wald SE1 | Exact Score SE1 | TarGene p | Exact Fisher p | Score p | Fisher / TG ratio |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| UKB2 | `rs73175505` (CSMD1) | 0.0220 | 6 / 0 | 1,217 | -0.00710 | 0.00139 | 0.00210 | 0.00306 | 3.33e-7 | 0.0348 | 0.0346 | 104,474x |
| UKB2 | `rs117553493` (CLYBL) | 0.0205 | 6 / 0 | 1,153 | -0.00582 | 0.00165 | 0.00220 | 0.00314 | 4.34e-4 | 0.0450 | 0.0497 | 104x |
| AoU | `rs261902` (BICD1, joint) | 0.1707 | 98 / 4 | 9,386 | -0.00114 | 0.00116 | 0.00126 | 0.00129 | 5.71e-5 | 0.0593 | 0.0617 | 1,038x |
| AoU | `rs76847656` (16p11.2/TUFM) | 0.0161 | 6 / 0 | 1,063 | -0.00489 | 0.00127 | 0.00236 | 0.00325 | 1.17e-4 | 0.0997 | 0.0829 | 851x |
| AoU | `rs115186419` (ETV5) | 0.0132 | 5 / 0 | 869 | -0.00504 | 0.00131 | 0.00262 | 0.00359 | 1.18e-4 | 0.1405 | 0.1254 | 1,187x |
| AoU | `rs74963073` (GRIN2A) | 0.0121 | 4 / 1 | 789 | -0.00528 | 0.00144 | 0.00258 | 0.00376 | 2.52e-4 | 0.1195 | 0.1018 | 474x |
| AoU | `rs72741654` (RORA) | 0.0169 | 7 / 1 | 1,106 | -0.00478 | 0.00148 | 0.00244 | 0.00319 | 1.25e-3 | 0.1433 | 0.1227 | 114x |

Across all 7 loci, TarGene's reported standard error (`se1_tg`) averages 2.20-fold below the exact null Score standard error and 1.65-fold below even the unadjusted small-sample Wald standard error.

## 2. Two-Part Software Mechanism in `edbiomedai` and `TMLE.jl`

1. **Small-count protective-tail Wald SE shrinkage (1:89 case-control ratio, MAF <= 0.025):** `TMLE.jl/src/testing.jl` tests the null hypothesis using an asymptotic `OneSampleTTest` on `std(IC)` (`src/counterfactual_mean_based/estimators.jl`) evaluated at observed cell proportions. Whenever a rare-variant case count fluctuates downward (for example, 6 instead of an expected 13.6), the Wald standard error shrinks sharply, whereas upward fluctuations widen it. That asymmetry inflates false positives exclusively in the protective direction (matching 89.8% negative beta1 in UKB1 and 7 of 7 claimed replications).
2. **Non-cross-fitted tuned XGBoost (`resampling = nothing`):** Live inspection of `UKB1_Downsampled_Results.csv` confirms all 176 rows ran `WTMLE_TUNEDXGBOOST_TUNEDXGBOOST` with `TMLE.jl`'s default `resampling = nothing`. Evaluating influence-curve residuals in-sample after tuned XGBoost fitting further deflates `se1_tg` by 1.4-fold to 2.0-fold below the raw Wald standard error in 4-to-15-case cells.

## 3. Why Table S9 (alpha = 0.05) Missed Extreme GWAS-Tail Inflation

The preprint's Table S9 simulation evaluated coverage at alpha = 0.05 (about 95%), where left-tail excess and right-tail deficit roughly cancel.

- **Exact hypergeometric null check on UKB1 counts (MAF < 2%, 93 S1 variants):** Plain Wald risk-difference inference gives median size 0.0563 at alpha = 0.05 (appearing close to nominal), yet median depletion-side size 3.66e-5 at p < 5e-8 (1,464-fold above the one-sided nominal 2.5e-8). Plain Wald explains roughly half the gap between exact and reported p-values (1 of 15 reported genome-wide hits reaches 5e-8 under plain Wald alone), with in-sample XGBoost SE deflation accounting for the rest.
- **200,000-SNP null Monte Carlo (N = 114,400, 1.11% prevalence, MAF = 0.015):**

| Method (200,000 null SNPs, MAF = 0.015) | 95% Coverage | FPR at p < 1e-4 (fold) | FPR at p < 1e-5 (fold) | FPR at p < 5e-8 (fold) | % Protective at p < 1e-4 |
|---|---:|---:|---:|---:|---:|
| Score exact null (`SAIGE`/`REGENIE`-style) | 95.5% | 2.15e-4 (2.2x) | 4.0e-5 (4.0x) | 0.0 (0 / 200,000) | 9.3% |
| Wald IC small-count (Mechanism 1 alone) | 94.4% | 1.11e-3 (11.1x) | 2.45e-4 (24.5x) | 2.5e-5 (500x) | 100.0% |
| Wald IC with 1.15x SE deflation | 91.1% | 2.08e-3 (20.8x) | 1.11e-3 (110.5x) | 1.30e-4 (2,600x) | 98.1% |
| Wald IC with 1.35x SE deflation (milder than UKB2/AoU 1.65x) | 86.0% | 7.25e-3 (72.5x) | 3.73e-3 (373x) | 5.35e-4 (10,700x) | 91.9% |

## 4. Context From External Public GWAS Summary Statistics (Not Downloaded by `reproduce.py`)

`reproduce.py` downloads only the lightweight (< 250 KB) medRxiv and GitHub files above. Separately inspecting public GWAS summary statistics from DecodeME (15,579 cases, `OSF rgqs3`), US Veterans MVP (`GCST90479178`), and FinnGen R13 PVFS (`G6_POSTVIRFAT`) finds 0 of 13 replications across the 7 loci, 5 CLYBL credible-set variants, and the functional loss-of-function stop-gain CLYBL Arg259* (`rs41281112`: DecodeME GWAS-1 p = 0.946, MVP p = 0.204, FinnGen p = 0.517), and 0 of 176 UKB1 discovery SNPs passing BH-FDR in DecodeME (4.8% p < 0.05, median p = 0.489), MVP (3.0%), or FinnGen (6.9%).
