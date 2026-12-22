# Multi-Cohort Human ME/CFS DNA Methylation Audit (450K / EPIC)

All 6 open human ME/CFS Illumina 450K/EPIC methylation series on GEO:
[`GSE59489`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE59489) (de
Vega 2014), [`GSE93266`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE93266)
(de Vega 2017), [`GSE102504`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE102504)
(de Vega 2018), [`GSE111183`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111183)
(Trivedi 2018), [`GSE156792`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156792)
(Herrera 2018), and
[`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255)
(Chalder/Moreau 2026; raw scans in
[`chalder-2026-ptprn2`](../chalder-2026-ptprn2/README.md)). Research use only;
not medical advice.

## Summary

Six public studies (333 arrays) reported thousands of DNA chemical-mark
(methylation) differences in blood or saliva from people with ME/CFS, and later
papers often pooled these deposits as independent cohorts. Genetic
fingerprinting shows substantial unflagged donor overlap across deposits,
leaving 275 unique case-control participants (200 blood, 75 saliva). In the two
largest blood studies that shipped tubes overnight at room temperature,
healthy-control samples kept far more leftover white blood cells (neutrophils)
than patient samples, accounting for all 53,242 unadjusted hits in 2017; across
all unique blood donors, zero DNA sites replicate after cell-mix and
multiple-testing control, and biological-age clocks show no accelerated aging.
Smaller aging shifts (under 5 years in saliva) and cell-subset or non-blood
effects remain open.

## Main findings

Polymorphic genetic probes show that all 24 people in `GSE59489` (2014) reappear
in `GSE93266` (2017), which also uploads one unflagged duplicate control array
(75 arrays for 74 people). The case-only 2018 deposit (`GSE102504`, 25
patients) shares 4 arrays with `GSE93266`, and 5 donor pairs in the purified
T-cell deposit (`GSE156792`) match `GSE93266` donors (unflagged in GEO). One
additional cross-series duplicate pair across `GSE93266` and `GSE111183` is
removed, leaving 275 unique case-control donors (173 ME/CFS, 102 controls;
sensitivity 278 retaining 3 boundary pairs).

In `GSE59489` and `GSE93266`, overnight ambient shipping left far more
neutrophils in controls than patients (53.1% vs 18.7%, p = 3.47e-4; 42.7% vs
21.0%, p = 1.73e-4), explaining over 92% of the leading variation axis. Among
the 50 non-2014 subjects in `GSE93266`, that gap is 31.8% vs 22.0% (p = 0.192),
showing one nested shift rather than two independent signals. All 13 headline
probes (10 from 2017, 3 pyrosequencing from 2014) track neutrophils (|r| =
0.904–0.989) and attenuate to p = 0.160–0.845 under regression cell control,
dropping `GSE93266` from 53,242 hits to 0. In `GSE111183` (25 samples), all 6
cell fractions are balanced; its drop from 89,569 hits to 0 (18,224 to 0
normalized) occurs when fitting 10 terms in 25 samples.

Pooling 439,592 autosomal sites across the 200 unique blood donors yields zero
fixed-effects, random-effects, or Bonferroni hits (all 275 donors: zero
random-effects or Bonferroni hits), and NR3C1/FKBP5 panels do not replicate.
Saliva PTPRN2 (cg19803194) sits near common variants despite SNP filtering,
sits on 11 of 14 single-group slides (p = 5.55e-7), and is null in blood
(delta beta = -0.0007, p = 0.835). All four age-adjusted clocks in saliva
(p = 0.316–0.987) and DunedinPACE across all 275 donors (+0.0025 yr/yr, p =
0.843) are null.

| Audit Check | Sample Set | Unadjusted | Adjusted / Pooled |
|---|---|---:|---:|
| Donor deduplication | 6 GEO series | 333 arrays | 275 unique (200 blood, 75 saliva) |
| Neutrophils (Ctrl vs Case) | `GSE59489` / `GSE93266` | 53.1 vs 18.7% / 42.7 vs 21.0% | Non-2014 subset: 31.8 vs 22.0% (p = 0.192) |
| Headline probes (2014+2017) | `GSE93266` (N = 74) | 13/13 \|r_Neu\| = 0.904–0.989 | 0/13 survive (p = 0.160–0.845) |
| Blood meta-EWAS | Blood-3 (N = 200) | 53,242 & 89,569 raw hits | 0 FE / 0 RE / 0 Bonferroni hits |
| Saliva PTPRN2 (cg19803194) | `GSE327255` vs Blood-3 | 11/14 single-group slides | Blood-3: -0.0007 (p = 0.835) |
| Aging clock (DunedinPACE) | All-4 unique (N = 275) | `GSE59489` raw: -0.145 yr/yr | Pooled adj: +0.0025 yr/yr (p = 0.843) |

## What holds up and limits

Authors already disclosed overnight shipping (de Vega 2014, 2017), null FKBP5
(de Vega 2017), case-only design (de Vega 2018), null global ELISA methylation
(Trivedi 2018), 27 males, 0 FDR hits, and 10 QC exclusions (Herrera 2018
preprint), and pilot limits (Chalder 2026). The 75 saliva samples have 80%
power only for clock shifts >= 5.2–7.9 years, and DunedinPACE was trained on
whole blood rather than saliva or Ficoll PBMCs. Subtle locus, cell-subset, or
brain/muscle effects remain open.

## Questions for the authors

1. In `GSE93266` (de Vega 2017), how were cell fractions removed before the
   Wilcoxon test when all 10 Table 2 probes match raw means and drop to null
   under regression cell control?
2. Could GEO records document aggregate cross-series overlaps (plus sex, age,
   and the 10 exclusions in `GSE156792`) to prevent silent double-counting?
3. In `GSE111183` (Trivedi 2018), do any sites survive covariate adjustment on
   the original normalized IDATs?
4. In `GSE327255` (Chalder 2026), why did cg19803194 survive SNP filtering
   despite rs4909073 (9 bp, MAF 6.0%), and does it replicate on mixed slides?

## Reproduce

Runs live in ~105–110 s cold (~90 s cached), printing zero raw sample IDs. Full
disclosure matrices, per-probe tables, and clocks are in [DETAILS.md](DETAILS.md).

```bash
python mecfs-methylation-ewas-6cohort-audit/reproduce.py
# Optional: reuse downloaded GEO & reference files across runs:
python mecfs-methylation-ewas-6cohort-audit/reproduce.py --cache-dir /path/to/cache
```
