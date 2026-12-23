# Bragée et al. (2026, ME/CFS CSF Proteomics) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unmarked figure below is recomputed directly by `reproduce.py` from Springer Nature `41598_2026_46965_MOESM1_ESM.xlsx` (`PMC13194927`; raw MS data `PXD076216`); figures marked with `*` come from a separate independent re-derivation of the deposited workbook not run by `reproduce.py`. Zero sample column identifiers, `< 5` subgroup counts, or subtraction-recoverable subgroup remainders are printed.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC13194927`) discloses | Independent verification on `MOESM1_ESM.xlsx` | Assessment |
|---|---|---|---|
| Cohort, controls & power | `N = 31` ME/CFS CSF samples (mild, moderate, severe; POTS vs NoPOTS); discloses absence of healthy/POTS-only controls and small sample size | `902 × 31` matrix (mean `781.9` quantified/sample, `13.31%` overall missingness, `458/902` complete, `79/902` `> 50%` missing). At `N = 31`, 80% power is limited to large differences (roughly `1.2 SD` or more nominal; above `2 SD` after 902-protein correction). Small per-subgroup counts omitted. | Fair credit to disclosures; low power for modest effects |
| Single-protein `limma` FDR | Explicitly discloses `0/902` proteins pass `FDR < 0.05` across all contrasts (also reports IPA pathway signals at `FDR < 0.05`) | Confirmed both in `DEPs_LIMMA` (`min adj.P.Val`: `POTS` `0.274`, `SvM` `0.144`, `SvL` `0.285`, `MvL` `0.995`) and in independent empirical Bayes refits (`0/902` FDR). | Confirmed verbatim |
| Table 2 pairwise protein ratios | Results and Table 2 present pairwise ratios as FDR-significant (`q = 0.043–0.046`, `\|rho\| >= 0.75`); the Abstract states only that the analysis "identified four biologically interpretable severity-associated protein ratios". Methods/Discussion call the ratio analysis exploratory ("While exploratory, this ratio-based analysis offers distinct mechanistic hypotheses"), disclose nominal pre-filtering ("DEPs were pre-filtered based on nominal statistical criteria"), and note that ratios need validation. | Authors' ratio code is not public. Our 112-protein POTS-unadjusted severity reconstruction (`3/14` proteins absent from `DEPs_LIMMA` -> `6,063` pairs, `n = 10–15`, `51.6%–67.7%` missing) reproduces every Table 2 `n`, correlation, and `p` verbatim (independently confirmed\*) and brings our Storey q-values to `0.047–0.050` via a low estimated null proportion (`pi0 = 0.245`), near the printed `0.043–0.046` (an independent 131-protein no-fold-change reconstruction matches printed q-values within `0.0012`\*). Inside the pool, BH-FDR on Kruskal–Wallis `p`-values passes none (`q = 0.191–0.203`), while BH-FDR on Spearman `p`-values passes `44` pairs\* (`0` with `\|rho\| >= 0.75`, `min q = 0.0439`) and at least one in `> 50%` of shuffles\*. Full `393,951`-pair scan without pre-selection yields `0` hits (`min q = 0.678–0.867`). | Adjusted significance not supported (adjustment does not account for selection; selection is the root issue) |
| Permutation null & nested CV | Not performed in manuscript | In our reconstructed workflow, 200 shuffles beat `\|rho\| >= 0.836` in `79.5%` (Pipeline A) and `78.5%` (Pipeline B) and yield false Storey hits in `75.0%` (median `17.5`). Independently confirmed across 1,000 shuffles\*: `72–73%` pass with fold-change filter, `83%` without, `77%` reach max correlation, vs `0–0.6%` without selection. Nested CV is scheme-dependent: our 20-repeat 5-fold CV averages `+0.056` (median `+0.119`, top-1 `-0.029`); a separate rerun gave `+0.029`\* (20-repeat blocks `-0.02` to `+0.11`\*); an independent nested scheme gave median `-0.06` (`5–95%` range `-0.35` to `+0.29`\*). Power for a few true ratios untested; 10 planted `r = 0.5` ratios gave median `0.44`\* and were detected in `69%` of runs\*. | Shuffled labels give similar tables; no out-of-sample support detected (scheme-dependent; does not prove ratios are unrelated to severity) |
| CSF blood / plasma axis | A few samples with blood contamination were excluded; highlights complement and fibrin-clot pathways | `HBA1`/`HBB` IQR `107–417×` (P10–P90 `2,430–6,964×`); `APOB` P10–P90 `73×`, `FGA` `27×`, `C3` `27×`, `C4BPA` `16×`. PC1 (`19.0%` var) correlates with plasma proteins (composite BBB/plasma `rho = -0.673, p = 3.40e-5`; leakage itself was not tested). Nominal severity hits are within the chance range before and after adjustment: `64/901` unadjusted (`22–85` in shuffles, `p = 0.16`\*) and `31–48/901` after `+BBB`, `+POTS+RBC+BBB`, `+PC1`, or `+POTS+PC1` vs `45.1` expected (`0` FDR). | First component correlates with plasma proteins; nominal hits in chance range before and after adjustment |
| External prior `YWHAG/NPTX2` | Taken from Oh et al. (2025) (externally motivated; no statistic printed in the paper) | `n = 18/31` (`41.9%` missing): Spearman `rho = 0.500 (p = 0.0347)`, KW `p = 0.1197`, unadj OLS `p = 0.0219`, `+POTS` `p = 0.0361`, `+POTS+RBC+BBB` `p = 0.0560`, `+POTS+PC1` `p = 0.0915`. | Borderline nominal trend; warrants independent cohort test |

## 2. Verbatim Table 2 Reproduction (Pre-Selected 6,063 Pool vs. Full 393,951 Matrix)

Per-severity subgroup counts are omitted because individual severity strata drop below 5. Every `n`, Spearman `rho`, and `p` below was also reproduced in a separate independent re-derivation\*. No Table 2 correlation rests on a single sample (leave-one-out `|rho|` ranges lie between `0.71` and `0.88`\*), though bootstrap intervals reach down to `0.30–0.51`\* and none of this accounts for the pre-selection.

| Rank | Protein ratio | Observed `n` (`%` miss) | Both in `DEPs_LIMMA` | Spearman `rho` (`p`) | KW `p` | Published `q` | Pre-sel KW BH `q` | Pre-sel KW Storey `q` | Full 393,951 KW BH `q` | Full 393,951 Sp BH `q` |
|---:|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | `PDIA4/ABHD14A` | 12 (61.3%) | No (`PDIA4`) | 0.836 (0.0007) | 0.0214 | 0.043 | 0.1913 | 0.0468 | 0.8665 | 0.7620 |
| 2 | `TNFRSF21/ABHD14A` | 13 (58.1%) | Yes | 0.815 (0.0007) | 0.0185 | 0.043 | 0.1913 | 0.0468 | 0.8665 | 0.7620 |
| 3 | `RTN4RL2/ABHD14A` | 13 (58.1%) | Yes | 0.815 (0.0007) | 0.0185 | 0.043 | 0.1913 | 0.0468 | 0.8665 | 0.7620 |
| 4 | `CHST15/GALNT16` | 11 (64.5%) | No (`CHST15`) | 0.814 (0.0023) | 0.0346 | 0.044 | 0.1983 | 0.0485 | 0.8665 | 0.7620 |
| 5 | `DSC1/ABHD14A` | 11 (64.5%) | Yes | 0.810 (0.0025) | 0.0368 | 0.044 | 0.1986 | 0.0486 | 0.8665 | 0.7620 |
| 6 | `IL1RAP/ABHD14A` | 11 (64.5%) | Yes | 0.810 (0.0025) | 0.0368 | 0.044 | 0.1986 | 0.0486 | 0.8665 | 0.7620 |
| 7 | `CHST15/CYTL1` | 13 (58.1%) | No (`CHST15`) | 0.800 (0.0010) | 0.0209 | 0.043 | 0.1913 | 0.0468 | 0.8665 | 0.7620 |
| 8 | `C4BPA/NXPH4` | 13 (58.1%) | Yes | 0.785 (0.0015) | 0.0245 | 0.044 | 0.1935 | 0.0473 | 0.8665 | 0.7620 |
| 9 | `CHST15/CD99` | 10 (67.7%) | No (`both`) | 0.783 (0.0074) | 0.0490 | 0.046 | 0.2030 | 0.0497 | 0.8665 | 0.7773 |
| 10 | `CFP/TYRO3` | 15 (51.6%) | Yes | 0.782 (0.0006) | 0.0126 | 0.043 | 0.1913 | 0.0468 | 0.8665 | 0.7620 |

Full-matrix summary without pre-selection across `393,951` tested pairs (`n >= 10` of `406,351` total): KW BH-FDR `0` hits (`min q = 0.8665`), KW Storey `0` hits (`pi0 = 0.811`, `min q = 0.7030`), Spearman BH-FDR `0` hits (`min q = 0.7620`), Spearman Storey `0` hits (`pi0 = 0.889`, `min q = 0.6778`). Inside the 6,063 pre-selected pool, Benjamini–Hochberg on the Kruskal–Wallis p-values passes `0` pairs (`min q = 0.1913`), while on the Spearman p-values it passes `44` pairs\* (`0` with `|rho| >= 0.75`, `min q = 0.0439`) and at least one in more than half of shuffled runs\*.

## 3. Permutation Simulation of the Reconstructed Workflow & Nested Cross-Validation

| Metric | Observed real data | Null Pipeline A (Sev-only, matches Table 2; `B = 200`) | Null Pipeline B (POTS-adj literal Methods; `B = 200`) |
|---|---:|---:|---:|
| Pre-selected nominal severity DEPs | 112 (sev-only) | median 85.0 [IQR 71.8–110.0] | median 86.5 [IQR 73.8–112.0] |
| Storey `pi0` on pre-selected KW `p`-values | 0.245 (R implied ~0.225) | median 0.237 | median 0.257 |
| Max `\|rho\|` (`n >= 10`) | 0.836 | median 0.861 | median 0.863 |
| Shuffles beating Table 2 #1 (`\|rho\| >= 0.836`) | — | **79.5% (159 / 200)** | **78.5% (157 / 200)** |
| Shuffles with `>= 1` false KW Storey hit (`\|rho\| >= 0.75`) | 20 pairs | **75.0%** (median 17.5 hits) | **47.0%** (median 0.0) |
| Shuffles with `>= 1` false Spearman Storey hit (`\|rho\| >= 0.75`) | 18 pairs | **75.0%** (median 11.0 hits) | **67.0%** (median 4.5) |
| Shuffles with `>= 1` false KW BH-FDR hit (`\|rho\| >= 0.75`) | 0 pairs | **0.0%** | **0.0%** |

In a separate independent 1,000-shuffle re-derivation\* with the selection step inside the shuffle, at least one ratio passed the paper's rule in `72–73%` of runs with the fold-change filter and `83%` without it, and `77%` reached the paper's largest correlation (versus `0–0.6%` without the selection step); with Spearman BH-FDR inside the pre-selected pool, at least one pair passed in more than half of shuffled runs\*. This shows that Table 2 is not distinguishable from shuffled labels, not that the ratios are unrelated to severity.

Nested 5-fold cross-validation (re-selecting DEPs and top ratios strictly inside training folds) shows no detectable out-of-sample support, with the point estimate depending on the scheme: our 20-repeat 5-fold CV yields top-10 ratio composite out-of-fold Spearman `rho` mean `+0.056`, median `+0.119`, IQR `[-0.102, +0.203]` (top-1 ratio alone mean `-0.029`, median `-0.063`); a separate rerun of our scheme gave `+0.029`\* (20-repeat blocks `-0.02` to `+0.11`\*); and an independent nested scheme gave median `-0.06` (`5–95%` range `-0.35` to `+0.29`\*). Power for a few true ratios was not tested, while ten planted ratios of true correlation `0.5` gave a median of `0.44`\* and were detected in `69%` of runs\*.

## 4. CSF Blood/Plasma Variation, PC1 Loadings & 901-Protein Adjusted Screens

PCA across the 458 complete proteins: `PC1 = 19.0%`, `PC2 = 12.2%`, `PC3 = 8.0%`. The first component (`19.0%` of variance) correlates with plasma proteins (composite plasma/BBB score vs PC1: `rho = -0.673, p = 3.40e-5`; composite RBC score vs PC1: `rho = +0.314, p = 0.085`; leakage itself was not tested). Selected markers (`n` masked as `>= 27/31` whenever `27 <= n < 31` so `< 5` missingness is never exposed):

| Marker | Observed `n` | Log2 IQR (linear fold) | Log2 P10–P90 (linear fold) | Spearman `rho` vs PC1 | PC1 `p` |
|---|---:|---:|---:|---:|---:|
| `HBA1` | 18/31 | 6.74 (107.2×) | 11.25 (2,429.9×) | +0.119 | 0.639 |
| `HBB` | 16/31 | 8.70 (416.5×) | 12.77 (6,964.3×) | -0.106 | 0.696 |
| `CA2` | 12/31 | 3.16 (8.9×) | 6.54 (93.0×) | +0.126 | 0.697 |
| `PRDX2` | 31/31 | 2.30 (4.9×) | 4.61 (24.4×) | +0.357 | 0.0488 |
| `FGA` | 31/31 | 2.09 (4.3×) | 4.74 (26.7×) | -0.440 | 0.0132 |
| `APOB` | 19/31 | 5.23 (37.7×) | 6.20 (73.4×) | -0.307 | 0.201 |
| `TF` | `>= 27/31` | 1.51 (2.9×) | 2.74 (6.7×) | -0.203 | 0.291 |
| `C3` | `>= 27/31` | 2.15 (4.4×) | 4.74 (26.8×) | -0.478 | 0.00875 |
| `C4BPA` | 19/31 | 2.14 (4.4×) | 4.03 (16.3×) | -0.568 | 0.0111 |
| `SERPINA1` | 25/31 | 1.52 (2.9×) | 2.59 (6.0×) | -0.383 | 0.0587 |
| `F2` | 31/31 | 0.87 (1.8×) | 1.69 (3.2×) | -0.839 | 3.83e-9 |
| `GC` | 31/31 | 0.71 (1.6×) | 1.22 (2.3×) | -0.806 | 4.32e-8 |
| `CFP` | 15/31 | 2.37 (5.2×) | 3.03 (8.2×) | -0.793 | 4.22e-4 |
| `ITIH1` | 31/31 | 1.56 (3.0×) | 2.50 (5.7×) | -0.747 | 1.40e-6 |
| `C9` | 31/31 | 0.91 (1.9×) | 1.91 (3.8×) | -0.710 | 7.67e-6 |
| `PLG` | 31/31 | 0.94 (1.9×) | 2.34 (5.1×) | -0.700 | 1.17e-5 |

901-protein ordinal severity and POTS linear screens (`45.1` nominal `p < 0.05` expected under independence; nominal severity hits are within the chance range before and after adjustment, with `64` unadjusted nominal hits vs `22` to `85` in shuffles, `p = 0.16`\*):

| Regression model | Nominal `p < 0.05` (`%`) | BH-FDR `< 0.05` | Smallest BH `q` |
|---|---:|---:|---:|
| Unadjusted (`sev` only) | 64 / 901 (7.10%) | 0 | 0.5437 |
| `+ POTS` | 73 / 901 (8.10%) | 0 | 0.1690 |
| `+ RBC` | 53 / 901 (5.88%) | 0 | 0.5216 |
| `+ BBB` | 46 / 901 (5.11%) | 0 | 0.7495 |
| `+ POTS + RBC + BBB` | 48 / 901 (5.33%) | 0 | 0.2114 |
| `+ PC1` | 42 / 901 (4.66%) | 0 | 0.9447 |
| `+ POTS + PC1` | 31 / 901 (3.44%) | 0 | 0.2529 |
| `POTS` effect (`POTS + sev`) | 38 / 901 (4.22%) | 0 | 0.8847 |

\*Figures marked with an asterisk come from a separate independent re-derivation of the deposited workbook not run by `reproduce.py`.
