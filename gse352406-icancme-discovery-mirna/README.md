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
`hsa-miR-5010-3p`, `hsa-miR-3940-3p`) by qPCR in a larger cohort, Vahdani,
Raj, Moreau et al. screened 2,549 microRNAs on a 20-sample microarray (5 women
per group). Auditing the normalized table and raw scanner files shows that all
5 POTS arrays had far lower overall plasma microRNA yield than the other 15
arrays, and forcing them onto the same intensity curve via quantile
normalization inverted the signals: abundant blood microRNAs dropped while
undetectable background probes rose. That artifact produced the apparent
elevation of `hsa-miR-452-3p` despite raw intensities below background in 19 of
20 arrays, and 11 of 24 fold changes flipped sign between discovery and qPCR
validation. Because GEO omits collection site, tube type, and RNA yield, the
pre-analytical source of the low-yield arrays remains open.

## Main findings

As expected at 5 samples per group, 0 of 2,549 microRNAs pass a 5%
false-discovery rate in either the 4-group test (min q = 0.1330) or the 3-group
`EM-/TEM-` test excluding POTS (min q = 0.5088, where `hsa-miR-181a-5p` ranks
#1,053 at p = 0.364). Adjusting `hsa-miR-181a-5p` for the standard plasma
housekeeping microRNA `hsa-miR-23a-3p` makes every pairwise comparison
non-significant (p = 0.173–0.398).

In the raw Agilent scanner files (`--include-raw-fe`), all 5 POTS arrays (which
carry a distinct sample-title format from the other 15 arrays) show a sharp
drop in abundant blood plasma microRNAs (`miR-23a-3p` median 1.02 vs 89–148;
`miR-16-5p` median 0.40 vs 187–400; probes well above background 0.44% vs 3.92%
in controls). Raw above-background detection is also several-fold lower in ME
(0.65%) and ME+POTS (1.20%) than in controls, with roughly 10-fold variation
inside groups.

Quantile-normalizing those 5 low-yield POTS arrays alongside the 15
higher-yield arrays creates an abundance-vs-fold-change inversion (r = -0.684
overall; disjoint-array r = -0.653 for POTS minus ME against control means, vs
-0.032 for ME+POTS minus ME). Forty-eight of the 50 most abundant blood
microRNAs drop in POTS (median -1.464 log2FC), while 424 of the 500 lowest
probes rise (+0.428 log2FC). That pushes up `hsa-miR-452-3p` (abundance rank
#2,476 of 2,549), even though its raw background-subtracted signal is negative
in all four groups and not above background in 19 of 20 arrays. Comparing
discovery against `Zenodo 23896435` qPCR validation shows 11 of 24 (45.8%)
sign reversals overall, 8 of 12 (66.7%) across the three `EM-/TEM-` contrasts,
and 6 of 6 (100%) for `hsa-miR-3940-3p`.

| Diagnostic Metric (`GSE352406`, 2,549 miRNAs) | Observed Result |
|---|---|
| 4-group / 3-group ANOVA BH-FDR q < 0.05 | 0/2,549 (min q = 0.133) / 0/2,549 (min q = 0.509) |
| Quantile-normalization abundance inversion | r = -0.684 overall; disjoint r = -0.653 vs -0.032 |
| Top 50 abundant / bottom 500 probes in POTS | 48/50 down (-1.464) / 424/500 up (+0.428 log2FC) |
| Raw well-above-background medians | HC 3.92%, ME+POTS 1.20%, ME 0.65%, POTS 0.44% |
| Raw pre-quantile `hsa-miR-452-3p` signal | Negative mean in 4/4 groups; 0% above BG in 19/20 |
| Discovery vs qPCR validation sign reversals | 11/24 (45.8%) overall; 6/6 for `miR-3940-3p` |

## What holds up and limits

A 20-sample screen with 5 women per group is naturally an exploratory filter
rather than a powered test, so zero false-discovery hits alone is expected.
Because GEO omits collection site, tube type, freeze-thaw count, and extraction
yield, this audit cannot identify the exact laboratory source of the low POTS
yield or 10-fold within-group spread. Testing circulating microRNAs reliably
would require balanced multi-site collection under a single protocol with
spike-in yield controls.

## Questions for the authors

1. Why did abundant plasma microRNAs (`miR-23a-3p`, `miR-16-5p`, `miR-223-3p`,
   `miR-451a`) drop 10- to 147-fold in the five POTS discovery arrays, and why
   did raw detection also drop in ME (0.65%) and ME+POTS (1.20%) vs controls?
2. Why was `hsa-miR-452-3p` nominated when its raw background-subtracted signal
   was negative in all four groups and below background in 19 of 20 arrays?
3. Why did `hsa-miR-3940-3p` flip direction in all 6 comparisons between
   discovery and qPCR validation (and 3 of 4 markers flip in ME+POTS vs ME)?

## Reproduce

Runs live in ~4 s default (~35 s with `--include-raw-fe` for all 20 raw files),
printing zero raw participant, accession, or title-suffix IDs. Full raw
intensities and ranks are in [DETAILS.md](DETAILS.md).

```bash
python gse352406-icancme-discovery-mirna/reproduce.py
# Optional: --include-raw-fe  (streams all 20 raw Agilent FE files, ~35 s)
# Optional: --cache-dir /path/to/cache
```
