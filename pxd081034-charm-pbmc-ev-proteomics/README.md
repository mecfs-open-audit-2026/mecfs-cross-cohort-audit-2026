# Oda et al. (2026) — Longitudinal PBMC-EV Proteomics Audit (`PXD081034`)

Oda K, Belmonte A, Boulifard D, et al. *Cells* (Oct 29, 2026), 15(21):1969, PMID
43027326, [`PMC13761425`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13761425/), DOI
[`10.3390/cells15211969`](https://doi.org/10.3390/cells15211969). Public data: all 34
`.mzTab` files and Thermo `.raw` timestamps on EBI PRIDE
[`PXD081034`](https://www.ebi.ac.uk/pride/archive/projects/PXD081034), plus bovine
reference sequences (`UniProt UP000009136`).

**Verdict:** Main claim affected — skin, hair, and serum-list contaminants account for 97% of matched MS1 intensity, paired within-batch tests yield 0 of 37 adjusted hits, and no SARS-CoV-2 protein appears (as the paper reports); changes below about ten-fold cannot be excluded at N = 17.

## Summary

Oda et al. profiled proteins inside tiny extracellular vesicles released in the lab by
thawed immune cells from 17 US Marine recruits (8 with Long COVID, 9 recovered) before
infection and 6–8 months later. Auditing all 34 public mass-spectrometry files shows
that skin, hair, and serum-list contaminants make up 97% of the matched protein signal
(96.95% of summed MS1 intensity), 92.5% of identified spectra, and 38% (37.79%) of
protein entries. Comparing each person's change from baseline to follow-up within the
same instrument batch finds 0 of 37 testable proteins significant after adjusting for
multiple testing (sensitivity runs matching the paper's follow-up exclusion also leave
0 adjusted hits), and no SARS-CoV-2 protein appears in any run. Because the two cohorts
were run 11 days apart, baseline always preceded follow-up on the instrument, and power
is low, smaller true protein changes cannot be excluded.

## Main findings

The paper notes that skin and culture-serum contaminants were filtered out during
analysis, but it does not report how large they were. Across all 34 runs, skin and
hair keratins alone take a median of 93.27% of the matched human-database signal;
adding other epidermal and serum-list proteins brings the three lists to 96.95% of
summed MS1 signal, 92.50% of spectra, and 37.79% of protein entries. Only 3.05% of the
signal falls outside those lists, and 75% of those entries rely on a single peptide
(entries with two or more peptides carry 0.58%). Checking peptides against cow
sequences shows `AHSG` is entirely bovine-compatible, whereas albumin (`ALB`) is
largely human-only (17 of 23 distinct peptides are human-only, present in all 34 runs)
and should not be labeled as cow-serum carry-over.

Raw instrument timestamps confirm that all 18 recovered-group runs occurred on
15–17 May 2025 and all 16 Long COVID runs on 29–31 May 2025 (11.4 days apart). In all
17 recruits, baseline was injected right before follow-up, and spectra dropped from
baseline to follow-up in 88% of pairs, confounding time point with injection order.
Within-batch paired change comparisons across all 17 pairs yield 0 of 37 testable
proteins passing a 5% false-discovery rate (minimum q = 0.136 normalized; 0.372 raw),
and sensitivity runs matching the paper's follow-up exclusion likewise leave 0 adjusted
hits (minimum q = 0.288 normalized; 0.409 raw).

The manuscript's pathway networks used unthresholded per-person follow-up-to-baseline
ratios without across-subject testing. In the deposited files, skin-contaminant ratios
alone span 0.07- to 6.80-fold (central 95%), enclosing 89% of the paper's Table S3
ratios. Across follow-up runs containing complement and lipoprotein hits (`C3`, `C4A`,
`APOB`, `A2M`), 88%–100% of detected peptides are bovine-compatible, matching
culture-serum carry-over. Confirming the manuscript, canonical vesicle markers `CD63`
and `CD81` are absent in all 34 runs, and no SARS-CoV-2 protein appears in any run
(0 of 34).

| Check (`PXD081034`, all 34 runs) | Recomputed result | Context |
|---|---|---|
| Three contaminant lists combined | 96.95% MS1, 92.50% spectra, 37.79% entries | Keratins alone 93.27% MS1; outside lists 3.05% (0.58% >= 2 peptides) |
| Peptide species (`UP000009136`) | `ALB` 17/23 human-only (34/34 runs); `AHSG` 5/5 bovine | Follow-up `C3`/`C4A`/`APOB`/`A2M` peptides 88%–100% bovine-compatible |
| Batch timing & injection order | 15–17 May vs 29–31 May 2025 (11.4 days apart) | Baseline right before follow-up in 17/17; spectra fall in 88% of pairs |
| Within-batch paired `DiD` | 0 of 37 (all 17 pairs, min q = 0.136 / 0.372) | Sensitivity exclusion: 0 of 35 (min q = 0.288 / 0.409); 80% MDE ~10x |
| Skin-protein noise & viral check | Skin ratios 0.07–6.80-fold (encloses 89% of Table S3) | No SARS-CoV-2 protein in any run (0/34); `CD63`/`CD81` 0/34 |

## What holds up and limits

The authors transparently disclosed the sequential cohort batches, downstream
contaminant filtering, follow-up marker exclusions, absence of `CD63`/`CD81`,
comparison-group marker decline, exploratory hypothesis-generating framing, and
absence of SARS-CoV-2 proteins. Two limits remain: the paired test has 80% power only
for ~10-fold shifts (~20-fold for the median tested protein), and human-only `.mzTab`
searches cannot resolve cow-only peptides or contamination sources without blank
controls and a combined human-plus-bovine database search.

## Questions for the authors

1. Were procedural blanks (medium plus ExoQuick-TC without cells) run, and which exact
   proteins were removed under Section 2.7?
2. Given the fixed baseline-before-follow-up injection order and skin-protein ratio
   spread (0.07–6.80-fold), should the network profiles and marker declines be treated
   as exploratory?
3. Would re-searching the raw files against a combined human-plus-bovine database
   clarify whether follow-up `C3`, `C4A`, `APOB`, and `A2M` peptides reflect cow-serum
   carry-over?

## Reproduce

Run [`reproduce.py`](reproduce.py) (live PRIDE download, zero participant or run IDs
printed). Full breakdown tables and leave-one-out checks are in [DETAILS.md](DETAILS.md).

```bash
python pxd081034-charm-pbmc-ev-proteomics/reproduce.py
# Optional: --cache-dir /path/to/cache
```
