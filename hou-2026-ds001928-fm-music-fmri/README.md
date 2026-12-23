# Pan, Hou, Sun et al. (2026): Paired Fibromyalgia Music-Analgesia fMRI Audit (`ds001928`)

Papers:
- Pan, Hou, Yang, Deng, Chen, Zheng, Sun & Liu, *Scientific Reports* (Mar 24, 2026), [DOI 10.1038/s41598-026-45376-6](https://doi.org/10.1038/s41598-026-45376-6) (`PMC13168264`, PMID `41876765`).
- Hou, Liu, Hosseini, Zheng, Liu & Sun, *Frontiers in Human Neuroscience* (May 5, 2026), [DOI 10.3389/fnhum.2026.1622082](https://doi.org/10.3389/fnhum.2026.1622082) (`PMC13183803`, PMID `42164709`).

Public data: [`OpenNeuro:ds001928`](https://openneuro.org/datasets/ds001928) (`participants.tsv` and BIDS run tree: 40 female participants — 20 fibromyalgia, 20 healthy controls — all with 4 resting-state fMRI runs spanning pre/post music and pre/post pink-noise control) and both PMC full-text XMLs. Raw 4D fMRI NIfTI volumes were not reprocessed.  
Research use only; not clinical advice.

**Verdict:** Not supported (zero-imputed brain–behavior correlations and uncorrected 1/5,000 network edge p-values; omitted pink-noise and healthy-control runs from `OpenNeuro:ds001928`) — replacing blank in-scanner pain entries with zero reproduces all 12 behavioral statistics across both papers to `max |err| = 0.00049`, re-evaluating the 5 published brain–behavior correlations on complete pain records leaves 4 of 5 above p = 0.05 and 0 of 5 surviving false-discovery adjustment, and all 12 of 12 `PMC13168264` Table 2 edge p-values are uncorrected `1/5,000` permutation p-values (`BH q = 1.000` across 10,011 pairs); on complete records, the behavioral `Music − Pink Noise` pain reduction remains nominally significant, while `PMC13183803` voxelwise TFCE maps were not re-run.

## Summary

Two 2026 papers by the same group re-analyzed the public fibromyalgia music-listening fMRI dataset `OpenNeuro:ds001928`, reporting pre-to-post music changes in brain connectivity (`PMC13168264`), regional brain activity (`PMC13183803`), and five brain–pain correlations. Auditing `participants.tsv`, the BIDS run tree, and the published tables shows three compounding problems across the pair. First, both papers replaced blank (`n/a`) in-scanner pain ratings with zero before computing averages, paired tests, and correlations, which reproduces all 12 published pain figures to four decimal places while artificially inflating sample degrees of freedom. Second, all 12 reported brain-network p-values in `PMC13168264` Table 2 are exact multiples of `1/5,000` (uncorrected permutation p-values) rather than false-discovery-corrected values, leaving zero adjusted edges across the 10,011 tested brain-region pairs. Third, both papers discarded the dataset's deposited pink-noise control runs and 20 healthy controls — even as `PMC13183803` Limitation #6 states that no control condition existed.

## Main findings

In `ds001928/participants.tsv`, baseline pre-experiment pain among the 20 fibromyalgia patients averages 7.15 out of 10, confirming that blank (`n/a`) entries in the in-scanner pain columns are missing measurements rather than zero pain. Replacing those blank entries with 0 reproduces every published mean, standard deviation, t-value, and p-value across both papers' behavioral tables to `max |err| = 0.00049` (pain intensity `PI`: 4.300 ± 3.011 to 3.350 ± 3.249, t = -2.967, p = 0.0079 versus printed 0.008; pain unpleasantness `PU`: 4.500 ± 3.137 to 3.700 ± 3.481, t = -1.775, p = 0.0919 versus printed 0.092). Excluding missing entries raises average pain scores; on complete pain records, the pre-to-post music pain-intensity reduction remains statistically significant (`p < 0.01`, Wilcoxon `p < 0.05`) while pain unpleasantness remains above 0.05 (`p > 0.05`; complete-record means and paired `t`/`p` pairs are omitted so the missing-record count cannot be reconstructed).

| Audit check (`OpenNeuro:ds001928`, `PMC13168264` & `PMC13183803`) | Papers reported | Re-analysis on public files | Assessment |
|---|---|---|---|
| Behavioral pain ratings (`PI` & `PU`, both papers) | `PI 4.300 -> 3.350` (`p = 0.008`); `PU 4.500 -> 3.700` (`p = 0.092`) | Replacing `n/a` with `0` matches all `12/12` values (`max |err| = 0.00049`); excluding blanks raises mean pain scores (`PI p < 0.01`, `PU p > 0.05`) | Missing pain entries zero-imputed; pre-post `PI` drop holds |
| `PMC13168264` Table 2 (`12` edges, `10,011` pairs) | Claims `"FDR corrected p < .05"` (`p = 0.0010–0.0054`) | **`12/12`** exact integer multiples of `1/5,000` (non-monotonic with `|t|`, `rho = -0.371`); **`BH q = 1.000`** (`54.06` null edges expected vs `12` observed) | Uncorrected permutation p-values; `0` FDR hits |
| Table 3 brain–behavior correlations (`5` rows across both papers) | `5` nominal hits (`|r| = 0.449–0.528`, `p = 0.017–0.047`) | Complete-case df moves **`4 of 5` above `p = 0.05`** (`p > 0.05`); **`0/5` pass BH-FDR** (`q > 0.05` over 5 rows; `q > 0.5` over 24/44 pairs; `q = 0.401–0.650` even at `n = 20`) | Unsupported after removing zero-imputation & adjusting for testing |
| Omitted pink-noise & HC runs (`ds001928`) | `PMC13183803` Limitation #6 states no control condition existed | All `40` female participants (`20 FM`, `20 HC`) have `4` BOLD runs (music + pink noise); complete-case behavioral `DiD` `PI p < 0.01`, `PU p < 0.05` (higher pre-music `PU`, `p < 0.05`; post runs `p > 0.4`) | Active control runs omitted from both imaging analyses |

Replacing missing pain ratings with zero also inflates the sample size and degrees of freedom used in the Table 3 brain–behavior correlations. Even holding the published correlation magnitudes fixed, re-evaluating them at complete-record degrees of freedom pushes 4 of the 5 Table 3 correlations above nominal p = 0.05 (`p > 0.05`, leaving only one nominally below 0.05), and 0 of 5 pass Benjamini–Hochberg false-discovery adjustment across either the 5 reported rows (all `q > 0.05`) or each paper's tested feature family (`24` pairs in `PMC13168264` and `44` pairs in `PMC13183803`: all `q > 0.5`, and `0 of 5` even at published `n = 20`, `q = 0.401` to `0.650`). In addition, `PMC13183803` Table 3 prints `p = 0.042` for `r = -0.474`, whereas the exact two-tailed p-value at `n = 20` is `0.0347`.

In `PMC13168264` Table 2, every single edge p-value (`0.0010` to `0.0054`) is an exact integer multiple of `1/5,000` (5 to 27 hits out of 5,000 permutations) and does not decrease monotonically with `|t|` (Spearman rho = -0.371, p = 0.235). Applying false-discovery adjustment across the 10,011 unique pairs of the 142-node Dosenbach atlas clips all 12 of 12 edges to `q = 1.000` (smallest unclipped `p × 10,011 / rank = 4.004`); under a global null, 54.06 edges are expected at `p <= 0.0054` versus 12 reported. `PMC13168264` Methods also lists `"gender and age"` as paired covariates even though all 20 patients are female and static age cancels in a within-subject paired contrast.

## What holds up and limits

Behaviorally, on complete pain records, the omitted `Music − Pink Noise` difference-in-differences does remain nominally significant for both pain intensity (paired and Wilcoxon `p < 0.01`) and pain unpleasantness (paired and Wilcoxon `p < 0.05`), alongside the complete-case pre-to-post music intensity drop (`p < 0.01`). However, pre-music baseline unpleasantness was higher than pre-pink-noise baseline (`p < 0.05`; intensity also trended higher, `p > 0.05`) while post-run ratings did not differ between music and pink noise (`p > 0.4`), so regression to the mean may explain part of the behavioral difference. Importantly, `PMC13183803`'s voxelwise TFCE brain maps were not re-run from raw 4D fMRI NIfTIs, though those pre-to-post maps remain unadjusted for scanner time or habituation without the pink-noise control runs. At 80% power (`MDE80`, two-sided alpha = 0.05, `n = 20`), paired tests detect `dz >= 0.660` (`1.414` Bonferroni across 10,011 edges) and correlations detect `|r| >= 0.591` (`0.740` Bonferroni-24), with slightly wider bounds on complete pain records.

## Questions for the authors

1. Were blank (`n/a`) in-scanner pain entries in `ds001928/participants.tsv` replaced with zero before computing the behavioral tables and Table 3 brain–behavior correlations, and what are the exact complete-case correlations and adjusted p-values?
2. Were the `PMC13168264` Table 2 edge p-values (`0.0010`–`0.0054`) uncorrected `1/5,000` permutation p-values rather than false-discovery-corrected values across the 10,011 Dosenbach edges, and do any edges survive `FDR < 0.05`?
3. Why were `OpenNeuro:ds001928`'s deposited pink-noise control runs and 20 healthy controls omitted from both papers, and do the voxelwise `PMC13183803` maps survive a `Music − Pink Noise` interaction contrast?
4. Could the analysis scripts and extracted per-participant regional connectivity/fALFF/ReHo values be shared publicly or under controlled access to allow direct complete-case verification?

## Reproduce

Runs cold in about 32 seconds (~197 MiB peak RSS), fetching `OpenNeuro:ds001928` `participants.tsv`, BIDS run tree, and both PMC XMLs live. Zero raw subject IDs, `< 5` missing-record counts, side-by-side zero-imputed-versus-complete means, or exact complete-record `t`/`p`/`q` values that would reveal the complete-record sample size are printed. Full tables are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python hou-2026-ds001928-fm-music-fmri/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
