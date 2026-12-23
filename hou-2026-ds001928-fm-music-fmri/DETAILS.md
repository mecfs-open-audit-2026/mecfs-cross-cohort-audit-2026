# Pan, Hou, Sun et al. (2026, *Sci Rep* & *Front Hum Neurosci*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` directly from `OpenNeuro:ds001928` (`participants.tsv` and BIDS run tree) and both PMC full-text XMLs (`PMC13168264`, `DOI 10.1038/s41598-026-45376-6`; `PMC13183803`, `DOI 10.3389/fnhum.2026.1622082`). Zero raw subject IDs, `< 5` missing-record counts, side-by-side zero-imputed-versus-complete means, or exact complete-record `t`/`p`/`q` figures that would reveal the complete-record sample size are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Papers' statement or disclosure | Independent verification (`ds001928` & XMLs) | Assessment |
|---|---|---|---|
| Behavioral pain ratings | `PI` `4.300 ± 3.011 -> 3.350 ± 3.249` (`t = -2.967, p = 0.008`); `PU` `4.500 ± 3.137 -> 3.700 ± 3.481` (`t = -1.775, p = 0.092`) | Replacing `n/a` entries with `0` matches all `12/12` values (`max |err| = 0.00049`); excluding blanks raises average pain scores (`PI p < 0.01`, `PU p > 0.05`) | Missing ratings zero-imputed; pre-post `PI` drop holds |
| `PMC13168264` Table 2 edge tests | Claims DPABINet `"permutation false discovery rate (FDR) corrected p < .05"` with `"gender and age"` covariates | `12/12` p-values are exact integer multiples of `1/5,000` (`0.0010–0.0054`), non-monotonic with `|t|` (`rho = -0.371`); `BH q = 1.000` across `10,011` edges (`54.06` expected under null); cohort is all female | Uncorrected permutation p-values; `0` adjusted network hits |
| Table 3 brain–behavior correlations | Both papers state uncorrected `p < 0.05` across extracted features (`5` rows total) | Evaluating at complete-case df moves `4/5` above `p = 0.05` (`p > 0.05`); `0/5` pass BH-FDR (`q > 0.05` over 5 rows; `q > 0.5` over 24/44 families; `q = 0.401–0.650` even at `n = 20`); `r = -0.474` has exact `p = 0.0347` at `n = 20` vs printed `0.042` | Unsupported after removing zero-imputation and adjusting for testing |
| Omitted control runs & HC arm | `PMC13183803` Limitation #6 states the study had `"no separate control group"` / non-musical condition | BIDS tree confirms all `40` female subjects (`20 FM`, `20 HC`) have `4` BOLD runs (pre/post music + pre/post pink noise); behavioral `DiD` stays nominally significant (`PI p < 0.01`, `PU p < 0.05`) with higher pre-music `PU` (`p < 0.05`) | Contradicts deposited BIDS archive; `PMC13183803` raw NIfTIs not re-run |

## 2. Exact Zero-Imputation Parity & Omitted Pink-Noise Control (`ds001928`)

| Scale & condition | Published (`PMC13168264` T1 / `PMC13183803` T2) | Zero-imputed (`n = 20`) | Complete pain records (qualitative shift) | Complete-case paired test (coarse `p`) |
|---|---|---|---|---|
| Music `PI` (`pim1 -> pim2`) | `4.300 (3.011) -> 3.350 (3.249)`, `t = -2.967, p = 0.008` | `4.300 (3.011) -> 3.350 (3.249)`, `t = -2.967, p = 0.0079` | Higher average pain without zero-imputation; drops pre-to-post | Paired `p < 0.01`, Wilcoxon `p < 0.05` |
| Music `PU` (`pum1 -> pum2`) | `4.500 (3.137) -> 3.700 (3.481)`, `t = -1.775, p = 0.092` | `4.500 (3.137) -> 3.700 (3.481)`, `t = -1.775, p = 0.0919` | Higher average pain without zero-imputation; non-significant drop | Paired `p > 0.05`, Wilcoxon `p > 0.05` |
| Pink Noise `PI` (`pic1 -> pic2`) | Omitted from both papers | — | Slight upward drift pre-to-post pink noise | `Music − Pink Noise` `DiD`: paired `p < 0.01`, Wilcoxon `p < 0.01` |
| Pink Noise `PU` (`puc1 -> puc2`) | Omitted from both papers | — | Slight upward drift pre-to-post pink noise | `Music − Pink Noise` `DiD`: paired `p < 0.05`, Wilcoxon `p < 0.05` |

- **Pre-run baseline & post-run comparison (complete pain records; exact means and `t`/`p` pairs omitted to avoid revealing the missing-record count):** Pre-music `PU` exceeded pre-pink-noise `PU` (paired `p < 0.05`; `PI` trended higher, `p > 0.05`), while post-run ratings did not differ between music and pink noise (`PI` and `PU` both `p > 0.4`).

## 3. `PMC13168264` Table 2 Edge Audit (`12` Edges out of `10,011` Dosenbach Pairs)

| Edge (`PMC13168264` Table 2) | Published `t` | Published `p` | `p × 5,000` (exact integer?) | `BH q` (`m = 10,011`) |
|---|---:|---:|---:|---:|
| L occipital – L angular gyrus | `+4.1321` | `0.0010` | `5` (Yes) | `1.0000` |
| L ventral frontal – R precuneus | `+3.8209` | `0.0016` | `8` (Yes) | `1.0000` |
| L post occipital – R temporal | `+3.1380` | `0.0018` | `9` (Yes) | `1.0000` |
| R occipital – L precuneus | `+3.2515` | `0.0020` | `10` (Yes) | `1.0000` |
| L occipital – L PCC | `+3.5877` | `0.0024` | `12` (Yes) | `1.0000` |
| R parietal – R mid insula | `-3.3123` | `0.0030` | `15` (Yes) | `1.0000` |
| R ventral frontal – R vmPFC | `+3.2234` | `0.0032` | `16` (Yes) | `1.0000` |
| R occipital – R temporal | `-3.5258` | `0.0032` | `16` (Yes) | `1.0000` |
| R post occipital – R inf temporal | `-3.3244` | `0.0040` | `20` (Yes) | `1.0000` |
| R fusiform – L mid insula | `+3.2523` | `0.0042` | `21` (Yes) | `1.0000` |
| R ventral frontal – L ant insula | `+3.3303` | `0.0044` | `22` (Yes) | `1.0000` |
| L mid insula – L PCC | `-3.2179` | `0.0054` | `27` (Yes) | `1.0000` |

- `12/12` edges are exact multiples of `1/5,000`; `Spearman(|t|, p) = -0.3713` (`p = 0.235`); expected null edges at `p <= 0.0054` = `54.06` vs `12` reported; smallest unclipped `p × 10,011 / rank = 4.004`.

## 4. Table 3 Brain–Behavior Correlations Across Both Papers & `MDE80`

| Paper | Scale & brain feature | Published `r` (`p`) | Exact `p` (`n = 20`) | Complete-case `p` | `BH q` (5 rows, complete-case) | `BH q` (family `24`/`44`, complete-case; at `n = 20`) |
|---|---|---:|---:|---:|---:|---:|
| `PMC13168264` | `PI` × R fusiform – L mid insula | `+0.449` (`0.047`) | `0.0470` | **`p > 0.05`** (NS) | `q > 0.05` | `q > 0.5` (`0.565`) |
| `PMC13168264` | `PU` × L mid insula – L PCC | `+0.528` (`0.017`) | `0.0167` | `p < 0.05` | `q > 0.05` | `q > 0.5` (`0.401`) |
| `PMC13183803` | `PU` × `fALFF` R cerebellum_crus2 | `-0.454` (`0.044`) | `0.0444` | **`p > 0.05`** (NS) | `q > 0.05` | `q > 0.5` (`0.650`) |
| `PMC13183803` | `PI` × `fALFF` L mid occipital | `+0.481` (`0.032`) | `0.0318` | **`p > 0.05`** (NS) | `q > 0.05` | `q > 0.5` (`0.650`) |
| `PMC13183803` | `PU` × `ReHo` L mid occipital | `-0.474` (`0.042`) | `0.0347` | **`p > 0.05`** (NS) | `q > 0.05` | `q > 0.5` (`0.650`) |

- **Exact `MDE80` (`80%` power, two-sided `alpha = 0.05`, `n = 20`):** Paired `t`-test `dz = 0.660` (`1.414` Bonferroni-10,011); Pearson correlation `|r| = 0.591` (`0.740` Bonferroni-24). Complete-case bounds are slightly wider.
