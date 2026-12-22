# Vahdani, Raj, Moreau et al. (`GSE352406`, Dec 2026) — Discovery miRNA Microarray Audit

Public deposit: NCBI GEO
[`GSE352406`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE352406)
(N = 20 female plasma arrays: 5 ME, 5 ME+POTS, 5 POTS, 5 controls; Agilent
`GPL25134`, 2,549 unfiltered human microRNAs). Companion qPCR validation:
[`Zenodo 23896435`](https://doi.org/10.5281/zenodo.23896435) (N = 137; audited
in [`icancme-2026-mirna/`](../icancme-2026-mirna/)). Research use only; not
medical advice.

## Summary

Before testing four blood microRNAs (`hsa-miR-181a-5p`, `hsa-miR-452-3p`,
`hsa-miR-5010-3p`, `hsa-miR-3940-3p`) by qPCR in a larger cohort, Vahdani, Raj,
Moreau et al. screened 2,549 microRNAs on a 20-sample microarray (5 women per
group). Group-wide tests yield 0 adjusted hits, though 8 microRNAs pass a 5%
false-discovery rate in pairwise POTS vs ME+POTS (all lower in POTS, min
q = 0.003). In the raw scanner files, 4 of 5 POTS arrays and 1 of 5 control arrays
have almost no signal in four abundant plasma microRNAs, and 2 POTS arrays also
have very low built-in positive control signal; scan date does not explain the
gap. After quantile normalization, abundant plasma microRNAs drop in POTS while
background-level probes such as `hsa-miR-452-3p` rise, even though
`hsa-miR-452-3p` shows no group difference without normalization (p = 0.28).

## Main findings

Across 2,549 microRNAs, 0 pass a 5% false-discovery rate in the 4-group ANOVA
(min q = 0.133) or the 3-group `EM-/TEM-` ANOVA excluding POTS (min q = 0.509;
`hsa-miR-181a-5p` ranks #1,053 at p = 0.364). In pairwise tests, 8 microRNAs pass
q < 0.05 in POTS vs ME+POTS (min q = 0.0033), all lower in POTS — matching the
weak signal on those arrays. Adjusting `hsa-miR-181a-5p` for plasma housekeeping
`hsa-miR-23a-3p` leaves every pairwise contrast non-significant (p = 0.173–0.398).

In the raw Agilent files (`--include-raw-fe`), 4 of 5 POTS arrays and 1 of 5
control arrays have almost no signal in four abundant plasma microRNAs
(`miR-23a-3p`, `miR-16-5p`, `miR-223-3p`, `miR-451a`). Normalized group-median
ratios (non-POTS / POTS) span 88–145x for `miR-23a-3p`, 470–1,005x for
`miR-16-5p`, 25–43x for `miR-223-3p`, and 11–19x for `miR-451a`. All 20 arrays
used one scanner and protocol across six scan dates; POTS arrays share all four
of their dates with other groups, and the signal drop persists after scan-date
adjustment (p < 0.0001). Two arrays — both POTS — have very low built-in positive
control signal (<10% of cohort median), pointing to a partial technical cause
while the rest is unexplained. Raw detection is also lower in ME (0.65%) and
ME+POTS (1.20%) than in controls (3.92%).

Quantile-normalized fold changes invert with abundance (r = -0.684 overall;
disjoint r = -0.653 for POTS - ME vs -0.032 for ME+POTS - ME): 48 of the top 50
abundant microRNAs drop in POTS (-1.464 log2FC), while 424 of the bottom 500 rise
(+0.428 log2FC). For `hsa-miR-452-3p` (rank #2,476; below background in 19 of 20
arrays), normalized differences — higher in ME (p = 0.025), ME+POTS (p = 0.004),
and POTS (#1 smallest p vs controls, p = 0.00017) — rest on ranks among
background-level signals; without normalization there is no group difference
(p = 0.280). Against `Zenodo 23896435` qPCR validation, 11 of 24 contrasts flip
sign overall (6 of 6 for `hsa-miR-3940-3p`; 8 of 12 within `EM-/TEM-`), whereas
the other three microRNAs agree in direction in all 9 contrasts involving POTS.

| Diagnostic Metric (`GSE352406`, 2,549 miRNAs) | Observed Result |
|---|---|
| Group-wide ANOVA / pairwise `POTS vs ME+POTS` | 0/2,549 / 8/2,549 pass (min q = 0.0033, all lower in POTS) |
| Raw abundant-miRNA dropout & controls | 4 of 5 POTS & 1 of 5 HC near zero; 2 POTS low built-in controls |
| Group-median signal ratios (non-POTS / POTS) | `miR-23a` 88–145x, `miR-16` 470–1,005x, `miR-223` 25–43x, `miR-451a` 11–19x |
| Abundance inversion & `hsa-miR-452-3p` | r = -0.684 (disjoint -0.653); `miR-452-3p` 0% BG in 19/20, raw p = 0.280 |
| Discovery vs qPCR sign concordance | 11/24 flips overall (6/6 `miR-3940-3p`); other 3 agree 9/9 in POTS |

## What holds up and limits

With 5 women per group, 80% power at the first BH step needs ~6.8 SD (6.75 SD).
The deposit states candidates were chosen "based on fold change, statistical
significance, and predicted regulation of genes involved in catecholamine
metabolism and calcium handling," and `miR-452-3p` had the smallest normalized
p-value in POTS vs controls. Because GEO omits collection site, tube type,
freeze-thaw count, and measured yield, the cause of low signal beyond the two
low-control POTS arrays remains open.

## Questions for the authors

1. Why did 4 of 5 POTS discovery arrays (including 2 with low built-in positive
   controls) and 1 of 5 controls lose signal across abundant plasma microRNAs?
2. Were background-detection filters applied before quantile normalization and
   candidate selection, given that `hsa-miR-452-3p` sits below background in 19
   of 20 arrays and shows no group difference without normalization (p = 0.28)?
3. Why did `hsa-miR-3940-3p` flip direction in all 6 comparisons between
   discovery and qPCR validation (and 3 of 4 markers flip in ME+POTS vs ME)?

## Reproduce

Runs live in ~4 s default (~95 s with `--include-raw-fe`), printing zero raw
IDs. Full raw intensities and scan-date checks are in [DETAILS.md](DETAILS.md).

```bash
python gse352406-icancme-discovery-mirna/reproduce.py --include-raw-fe
```
