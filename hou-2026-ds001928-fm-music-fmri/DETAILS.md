# Pan, Hou, Sun et al. (2026, *Sci Rep* & *Front Hum Neurosci*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every unmarked figure below is recomputed live by `reproduce.py` directly from `OpenNeuro:ds001928` (`participants.tsv` and BIDS run tree) and both PMC full-text XMLs (`PMC13168264`, `DOI 10.1038/s41598-026-45376-6`; `PMC13183803`, `DOI 10.3389/fnhum.2026.1622082`). Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit. Zero raw subject IDs, `< 5` missing-record counts, side-by-side zero-imputed-versus-complete means, counts of correlations crossing `p = 0.05`, or exact complete-record `t`/`p`/`q` figures that would reveal the complete-record sample size are printed.

## 1. Disclosures & Scope vs. Independent Audit Findings

| Audit item | Papers' statement or disclosure | Independent verification (`ds001928` & XMLs) | Assessment |
|---|---|---|---|
| Behavioral pain ratings | `PI` `4.300 ± 3.011 -> 3.350 ± 3.249` (`t = -2.967, p = 0.008`); `PU` `4.500 ± 3.137 -> 3.700 ± 3.481` (`t = -1.775, p = 0.092`); missing ratings unmentioned | Printed values match all `12/12` decimals (`max \|err\| = 0.00049`) only if blanks count as zero (complete records `1/12`\*, mean imputation `0/12`\*); excluding blanks raises mean pain scores (`PI p < 0.01`, `PU p > 0.05`) | Printed means too low & SDs too high; behavioural conclusion does not change |
| `PMC13168264` Table 2 edge tests | *"The multiple comparison correction was used the permutation false discovery rate (FDR) corrected p <.05 in DPABINet"*; lists `"gender and age"` covariates; no permutation count stated | `12/12` lie on an inferred `1/5,000` grid (`0.0010–0.0054`; `10,000` doubled one-sided also fits\*) near uncorrected t-test p-values\* (non-monotonic with `\|t\|`, `rho = -0.371`); would pass BH only in a family of `<= 111` tests\* (`54.06` expected by chance out of `10,011`); cohort is all female | Printed p-values do not show the stated correction; edges not re-run |
| Table 3 brain–behavior correlations | First paper states *"without multiple-comparison corrections"*; second states *"with a threshold of p < 0.05"* (`5` rows total) | Not recomputed here; with `r` held fixed and fewer patients the p-values rise, some above `0.05`, but `r` would change too (in simulation, leaving out zero-filled patients usually made `r` slightly stronger\*; `r = 0.528` `< 0.05` in nearly all runs\*, others `34%–63%`\*); `r = -0.474` has exact `p = 0.0347` at `n = 20` vs printed `0.042` | Whether the correlations hold is undetermined |
| Unused control runs & HC arm | Pink noise unnamed in both texts (both say *"their presenting orders were balanced among the participants"*); first mentions original HC, second does not; second Limitation #6 says its own design had no separate control group; both note time/habituation/confounding limits | BIDS tree confirms all `40` female subjects (`20 FM`, `20 HC`) have `4` BOLD runs (pre/post music + pre/post pink noise); complete-case behavioral `DiD` stays nominally significant (`PI p < 0.01`, `PU p < 0.05`) with higher pre-music `PU` (`p < 0.05`) | Control runs and HC arm not used; raw NIfTIs (`PMC13168264` edges & `PMC13183803` TFCE maps) not re-run |

## 2. Exact Zero-Filling Parity & Unused Pink-Noise Control (`ds001928`)

| Scale & condition | Published (`PMC13168264` T1 / `PMC13183803` T2) | Blanks counted as zero (`n = 20`) | Complete pain records (qualitative shift) | Complete-case paired test (coarse `p`) |
|---|---|---|---|---|
| Music `PI` (`pim1 -> pim2`) | `4.300 (3.011) -> 3.350 (3.249)`, `t = -2.967, p = 0.008` | `4.300 (3.011) -> 3.350 (3.249)`, `t = -2.967, p = 0.0079` | Higher average pain without zero-filling; drops pre-to-post | Paired `p < 0.01`, Wilcoxon `p < 0.05` |
| Music `PU` (`pum1 -> pum2`) | `4.500 (3.137) -> 3.700 (3.481)`, `t = -1.775, p = 0.092` | `4.500 (3.137) -> 3.700 (3.481)`, `t = -1.775, p = 0.0919` | Higher average pain without zero-filling; non-significant drop | Paired `p > 0.05`, Wilcoxon `p > 0.05` |
| Pink Noise `PI` (`pic1 -> pic2`) | Not used in either paper | — | Slight upward drift pre-to-post pink noise | `Music − Pink Noise` `DiD`: paired `p < 0.01`, Wilcoxon `p < 0.01` |
| Pink Noise `PU` (`puc1 -> puc2`) | Not used in either paper | — | Slight upward drift pre-to-post pink noise | `Music − Pink Noise` `DiD`: paired `p < 0.05`, Wilcoxon `p < 0.05` |

- **Match check across methods:** All `12/12` printed decimals match only if blanks count as zero (`max |err| = 0.00049`; how the zeros came in is not shown); complete records match `1/12`\* and mean imputation matches `0/12`\*. The behavioural conclusion does not change (`PI` significant either way `p < 0.01`; `PU` null either way).
- **Pre-run baseline & post-run comparison (complete pain records; exact means and `t`/`p` pairs omitted to avoid revealing the missing-record count):** Pre-music `PU` exceeded pre-pink-noise `PU` (paired `p < 0.05`; `PI` trended higher, `p > 0.05`), while post-run ratings did not differ between music and pink noise (`PI` and `PU` both `p > 0.4`).

## 3. `PMC13168264` Table 2 Edge Audit (`12` Edges out of `10,011` Dosenbach Pairs)

| Edge (`PMC13168264` Table 2) | Published `t` | Published `p` | `p × 5,000` (exact integer?) | `BH q` if smallest of `10,011` |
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

- `12/12` edges lie on the inferred `1/5,000` grid (`10,000` permutations with doubled one-sided values also fits\*; note `"5,000"` appears only in the second paper for TFCE) and near uncorrected t-test p-values\*; `Spearman(|t|, p) = -0.3713` (`p = 0.235`). They are not Benjamini–Hochberg-adjusted values over all `10,011` edges\* (whether they are raw cannot be told from the paper); `BH q = 1.000` (`min p × 10,011 / rank = 4.004`) holds only if these 12 are the smallest of all `10,011` (ranks unknown), and they would pass BH only in a family of at most `111` tests\*. Expected null edges at `p <= 0.0054` = `54.06` vs `12` reported (selection unknown); the edges were not re-run.

## 4. Table 3 Brain–Behavior Correlations Across Both Papers & `MDE80`

| Paper | Scale & brain feature | Published `r` (`p`) | Exact `p` (`n = 20`) | Status without zero-filled patients |
|---|---|---:|---:|---|
| `PMC13168264` | `PI` × R fusiform – L mid insula | `+0.449` (`0.047`) | `0.0470` | Undetermined (not recomputed here) |
| `PMC13168264` | `PU` × L mid insula – L PCC | `+0.528` (`0.017`) | `0.0167` | Undetermined (not recomputed here) |
| `PMC13183803` | `PU` × `fALFF` R cerebellum_crus2 | `-0.454` (`0.044`) | `0.0444` | Undetermined (not recomputed here) |
| `PMC13183803` | `PI` × `fALFF` L mid occipital | `+0.481` (`0.032`) | `0.0318` | Undetermined (not recomputed here) |
| `PMC13183803` | `PU` × `ReHo` L mid occipital | `-0.474` (`0.042`) | `0.0347` | Undetermined (not recomputed here) |

- **Complete-case correlation note (no count of correlations crossing `p = 0.05` or fixed-`r` complete-record `p`/`q` printed):** With `r` held fixed and fewer patients the p-values rise, some above `0.05`, but `r` would change too; whether the correlations hold is undetermined. In independent simulations keeping the ratings and printed `r`, omitting the zero-filled patients usually made `r` slightly stronger\*, with the `r = 0.528` result staying below `0.05` in nearly all runs\* and the others in `34%` to `63%` of runs\*.
- **Exact `MDE80` (`80%` power, two-sided `alpha = 0.05`, `n = 20`):** Paired `t`-test `dz = 0.660` (**`1.652`** / `1.65` Bonferroni-10,011; an effect of `1.414` has about `54%` power in simulation\*); Pearson correlation `|r| = 0.591` (`0.740` Bonferroni-24). Complete-case bounds are slightly wider.

*Figures marked with an asterisk (\*) come from a separate independent re-derivation on the same public deposit; not printed by reproduce.py.*
