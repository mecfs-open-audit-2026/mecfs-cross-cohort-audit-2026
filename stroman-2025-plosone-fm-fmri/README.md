# Stroman, Staud & Pukall (2025): Fibromyalgia Brain fMRI and Resting Pupil Size Audit

Paper: Stroman, Staud & Pukall, *PLOS ONE* (Jan 24, 2025; Vol. 20(1), `e0316672`), [DOI 10.1371/journal.pone.0316672](https://doi.org/10.1371/journal.pone.0316672) (`PMC11759356`, PMID `39854440`).  
Public data & code: *PLOS ONE* [`S1 Appendix`](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0316672.s001&type=supplementary) and [`S2 Appendix`](https://journals.plos.org/plosone/article/file?id=10.1371/journal.pone.0316672.s002&type=supplementary) (12 ANCOVA tables, 1,488 F-tests), `PMC11759356` Table 3, and [`stromanp/pantheon-fMRI`](https://github.com/stromanp/pantheon-fMRI).  
Research use only; not clinical advice.

**Verdict:** Partial (connectivity ANCOVAs null after FDR, S2.9–S2.12 region labels sort-scrambled, unadjusted age and antidepressant/SNRI pupil confounding; initial-rise whole-brain group shift remains open) — all 1,320 brain-connectivity F-tests (`S2.1–S2.8`) yield 0 false-discovery-adjusted hits pooled (smallest q = 0.656) or inside any table (0 of 165 across all 8 tables, with 0.83% below p = 0.01); initial-rise ANCOVAs (`S2.9–S2.12`, 168 tests) also yield 0 pooled adjusted hits (smallest q = 0.067), though Group main effects show a correlated whole-brain shift (53.6% below p = 0.05; Interactions null) that remains open; all four tables `S2.9–S2.12` sorted numeric columns without moving Column A, scrambling 11 of 11 overlapping region names against Table 3; `S2.1–S2.8` mislabel standard errors as standard deviations; and brain fMRI (+10.9 yr age gap, p = 0.0069) and resting pupil size (+25% area, zero medication/SNRI disclosure) are unadjusted for age and mydriatic antidepressant/SNRI use.

## Summary

Stroman, Staud & Pukall compared pain-anticipation brain MRI scans in 20 women with fibromyalgia and 17 healthy controls alongside a separate eye-tracking comparison (26 patients vs 10 controls), reporting widespread connectivity changes, an early brain blood-oxygen "initial rise", and a 25% larger resting pupil area as markers of altered noradrenergic arousal. Parsing all 1,488 ANCOVA tests in `S2 Appendix` shows that the 1,320 connectivity tests match chance after false-discovery adjustment (0 of 1,320 adjusted hits), while the 168 initial-rise tests yield 0 pooled adjusted hits yet show a correlated whole-brain group shift whose supplementary region labels (`S2.9–S2.12`) were scrambled by a single-column sort error. In addition, brain-scan patients were 10.9 years older on average (unadjusted) and most took antidepressants including half on SNRIs, while the eye-tracking pupil comparison reported no medication breakdown or SNRI check despite SNRIs directly dilating pupils.

## Main findings

Across `S2.1–S2.8` (8 covariates × 55 connections × 3 effects = 1,320 F-tests), only 11 tests fall below p = 0.01 (0.83%, below the 1% null rate) and 0 pass false-discovery adjustment either pooled (smallest q = 0.656) or within any single table (0 of 165 across all 8 tables). Across all 1,488 `S2` tests combined, 0 pass adjustment (smallest q = 0.392). In `S2.9–S2.12` (168 initial-rise tests), pooled false-discovery adjustment also leaves 0 of 168 hits (smallest q = 0.067), yet the Group main effect is not a uniform null: 30 of 56 tests (53.6%) sit below p = 0.05 (15 of 56 under Group-only adjustment, smallest q = 0.022), reflecting a correlated whole-brain baseline shift, whereas Group × Covariate interactions sit at pure chance (3 of 56 below p = 0.05; 0 of 56 adjusted, smallest q = 0.515).

| Audit check (`S1`/`S2` DOCX, `PMC11759356` XML, `pantheon-fMRI`) | Observed result | Context |
|---|---|---|
| Connectivity ANCOVAs (`S2.1–S2.8`, 1,320 F-tests) | **0 / 1,320** BH-FDR (`min q = 0.656`); `0 / 165` in all 8 tables | 11/1,320 (0.83%) at `p < 0.01` (below 1% chance) |
| Initial-rise ANCOVAs (`S2.9–S2.12`, 168 F-tests) | **0 / 168** pooled BH-FDR (`min q = 0.067`); `0 / 1,488` all `S2` | Group main effect 30/56 `p < 0.05` (15/56 Group-only BH); Interaction null |
| `S2.9–S2.12` sort-scramble vs Main `Table 3` | **4 / 4** tables sorted descending with frozen Column A | **11 / 11** overlapping `S2.10–S2.11` rows carry wrong brain-region names |
| `S2.1–S2.8` SEM mislabeled as `s.d.` & missing `COMPASS-31` | Median `F_if_SD/F_rep = 18.80` vs `F_if_SEM/F_rep = 1.02` | Matches Main Table 1 SEMs; `COMPASS-31` absent from `S2.9–S2.12` |
| Age (+10.9 yr) & antidepressant/SNRI pupil confounding | Brain FM `48.8 ± 12.7` vs HC `37.9 ± 10.4` yr (`p = 0.0069`) | Half on SNRIs (`10 vs 10` `MDE80 = 1.32 SD`); zero pupil drug disclosure |
| `S1` correlation `p` & `pypreprocess.py` code | One-sided `p = 0.051` / `0.0018` (`two-sided p = 0.101` / `0.0039`) | `ndrop = 2` (vs Methods 3), translation-only motion, no drift in `cleandata` |

Three deterministic table defects appear in `S2 Appendix`. First, in all four tables `S2.9–S2.12`, Column A (`Region`) stays frozen in the identical 14-region order while numeric `F`/`p` columns are sorted strictly descending by `F_group`; exact p-triplet matching against Main `Table 3` confirms 11 of 11 overlapping `STAI-Y-1` and `STAI-Y-2` rows carry the wrong anatomical name in `S2.10–S2.11`. Second, `S2.1–S2.8` label group errors `"s.d."`, whereas Main Table 1 labels those identical figures standard errors (`median F_if_SD/F_rep = 18.80` vs `F_if_SEM/F_rep = 1.02`). Third, `COMPASS-31` is omitted from `S2.9–S2.12` despite appearing in Main `Table 3`.

Unadjusted age and medication differences also confound the remaining group shifts. Brain fMRI patients are 10.9 years older than controls (`Welch p = 0.0069, d = 0.93`, never included in ANCOVAs), and most took antidepressants including half (10 of 20) on SNRIs (where the 10-versus-10 SNRI BOLD check requires 1.32 SD for 80% power). In the separate eye-tracking cohort reporting a 25% larger resting pupil area, medication and SNRI rates are never disclosed or tested despite SNRIs directly causing mydriasis. Separately, `S1 Appendix` prints one-sided correlation p-values (`0.051` and `0.0018`; two-sided `0.101` and `0.0039`, unadjusted for autocorrelation or lag search), and `scripts/pypreprocess.py` hardcodes `ndrop = 2` (vs Methods' 3), translation-only motion regressors, and no drift term in `cleandata`.

## What holds up and limits

Fair credit goes to the authors for releasing `S1–S5` and `pantheon-fMRI` openly, keeping `S2.1–S2.8` free of sort-scrambling, providing an optional `fft_bandpass_filter` in `pysapm.py`, and testing a separate provoked vestibulodynia cohort processed identically (leaving open whether the whole-brain initial-rise shift reflects age, medication, or physiology rather than software). Raw Figshare archives (`27103864`, `27105808`) returned HTTP 403 and were not accessed, and small arm sizes (`MDE80` = 0.95–1.07 SD at p = 0.05; 1.48–1.68 at p = 9.6e-4) leave moderate effects open.

## Questions for the authors

1. Will the authors correct the sort-scrambled region names in `S2.9–S2.12`, add the missing `COMPASS-31` initial-rise table, and fix the `s.d.`-for-SEM header mislabeling in `S2.1–S2.8`?
2. Does the whole-brain BOLD initial-rise group shift persist when age (+10.9 years) and antidepressant/SNRI exposure are included as covariates?
3. What share of the 26 fibromyalgia patients in the eye-tracking pupil cohort took SNRIs or mydriatic antidepressants, and does the +25% resting pupil area hold in unmedicated patients (with de-identified tables shared publicly or under controlled access)?

## Reproduce

Runs cold in about 2 seconds (~233 MiB peak RSS), downloading `S1`/`S2` DOCX files from *PLOS ONE*, `PMC11759356` XML, and `pypreprocess.py` / `pysapm.py` from GitHub (zero raw IDs, individual min–max ranges, or `< 5` medication cells/complements printed). Full per-table counts, exact `S2.10–S2.11` mismatch mappings, and power bounds are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python stroman-2025-plosone-fm-fmri/reproduce.py
# Optional flag: --cache-dir /path/to/cache
```
