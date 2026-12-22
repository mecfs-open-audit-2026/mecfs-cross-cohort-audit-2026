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

**Verdict:** Main claim affected — deduplicating 333 GEO arrays to 275 unique donors and adjusting for control neutrophil differences shrinks 2017 hits by >80% and leaves 0 blood hits across 200 unique participants; smaller or non-blood epigenetic effects remain open.

## Summary

Four of the six public ME/CFS DNA methylation studies (333 deposited arrays)
reported more than a thousand DNA chemical-mark differences in blood or saliva.
Aggregate deduplication across deposits leaves 275 unique case-control
participants (200 blood, 75 saliva), including all 24 people from the 2014 study
reappearing inside the 2017 deposit. In the 2014 and 2017 blood studies, control
samples had a higher estimated share of white blood cells called neutrophils, and
adjusting for cell mix shrinks the 2017 hits' effect sizes by more than 80%
(while random covariates leave effect sizes unchanged). Pooling all 200 unique
blood donors after adjustment leaves zero genome-wide hits (80% power down to
about 1.3–1.7 percentage points at the median probe), and biological-age clocks
show no accelerated aging; smaller shifts and non-blood tissues remain open.

## Main findings

Polymorphic genetic probes show unflagged overlap across GEO series — including
all 24 unique arrays of `GSE59489` (2014) reappearing in `GSE93266` (2017) —
alongside the case-only 2018 deposit (`GSE102504`, 25 cases, 0 controls), leaving
275 unique case-control arrays (173 ME/CFS, 102 controls; sensitivity 278).

In the 2014 and 2017 PBMC studies (`GSE59489` and `GSE93266`), control samples
had a higher estimated neutrophil share than patient samples (53.1% vs 18.7%,
p = 3.47e-4; 42.7% vs 21.0%, p = 1.73e-4), explaining over 92% of the leading
variation axis. Both papers used the same overnight shipping for cases and
controls, so why estimated cell mix differs (handling or illness) is unknown; in
the remaining 50 non-2014 participants of `GSE93266`, the gap is smaller and
inconclusive (31.8% vs 22.0%, p = 0.192 with 13 controls). Effect-size shrinkage
is stronger evidence than the drop from 53,242 hits to 0: cell-share adjustment
shrinks the hits' effects by 80%–94% (0.18x neutrophil-only; 0.06x six shares;
0.14x–0.23x in 16 neutrophil-matched pairs), whereas random covariates leave
effects at 1.00x. All 12,608 sites in the 2017 Table S1 and all 1,191 parsed
from the 2014 Table S2 differ in the direction neutrophils predict, and all 13
published Table 2 / pyrosequencing probes attenuate to at most about 0.03 in
methylation beta (<= 0.019 under Reinius).

In `GSE111183` (Miami, N = 25), no single cell fraction differs clearly alone
(p = 0.17–0.66), but the six fractions differ jointly (permutation p = 0.008;
0.001–0.008 across references). Because GEO deposits un-normalized betas, the
quantile-normalized unadjusted count (18,224 hits) is the proper comparison to
the published 17,296 sites (not raw 89,569). Our full blood model (`M1`) adjusts
for six cell shares plus `Zhang2019_EN` (array-estimated age from the same
arrays) and `AHRR` (`cg05575921`). In Miami, array-estimated age puts patients
9.1 years younger (35.5 vs 44.5 yr) despite matched Florida ages (46.3 vs 45.6),
moving inflation (`lambda`) from 2.350 (cell shares only) to 0.857 raw (1.969 to
0.979 normalized). With 10 terms in 25 samples (80% power ~5.0 SD vs 2.3 SD
unadjusted), N = 25 is too small to tell whether those hits survive adjustment.

Pooling 439,592 autosomal sites across 200 unique blood donors yields 93
fixed-effects hits unadjusted, 8 with cell shares only (lambda = 1.629), and 0
fixed-effects, 0 random-effects, and 0 Bonferroni hits under full `M1` (lambda =
1.002; 80% power at p < 1e-7 detects ~1.3–1.7 percentage points at the median
probe and 3.0–3.9 points at the 90th percentile, or 0.8–0.9 SD). `NR3C1` and
`FKBP5` do not replicate. Saliva `PTPRN2` (`cg19803194`) sits on 11 of 14
single-group slides (p = 5.55e-7), has one common variant 9 bp away (`rs4909073`,
6.0%; closer 1–2 bp variants are very rare at 0.02%–0.16%), and is null in blood
(-0.0007, p = 0.835). All four saliva clocks (p = 0.316–0.987) and `DunedinPACE`
across 275 donors (+0.0025 yr/yr, p = 0.843) show no accelerated aging.

| Audit Check | Scope | Unadjusted / Baseline | Adjusted / Pooled |
|---|---|---|---|
| Deduplication | 6 GEO series | 333 arrays | 275 unique (200 blood, 75 saliva) |
| 2014 & 2017 PBMC hits | `GSE59489` / `GSE93266` | Neutrophils 53.1 vs 18.7% / 42.7 vs 21.0% | Effects shrink >80% (0.18x / 0.06x; matched 0.14x–0.23x) |
| Miami PBMC (`N = 25`) | `GSE111183` (QN vs 17,296) | 18,224 QN hits (joint cell perm p = 0.008) | Cell-only lam 1.97 (0); +Zhang/AHRR 0.98 (5.0 SD MDE) |
| Pooled blood meta-EWAS | Blood-3 unique (N = 200) | Pooled M0: 93 FE / 2 RE | Cell-only: 8 FE (1.63); M1: 0 FE / 0 RE (MDE ~1.3–1.7 pp) |
| Saliva `PTPRN2` & clocks | `GSE327255` & All-4 (275) | 11/14 single-group slides; raw PACE -0.145 | Blood `PTPRN2` p = 0.835; PACE +0.0025 (p = 0.843) |

## What holds up and limits

Authors already disclosed overnight shipping (de Vega 2014, 2017), null `FKBP5`
(2017), case-only design (2018), age/ethnicity/BMI matching, null ELISA, and
two-promoter pyrosequencing in 33 patients and 31 controls from Florida and Spain
(Trivedi 2018), 27 males, 0 FDR hits (plus 133 permutation-p sites and 17 regions;
final abstract notes "significant associations"), and 10 exclusions (Herrera 2018
preprint; full journal text not read), and pilot limits (Chalder 2026). Saliva
clocks have 80% power only for >= 5.2–7.9 yr shifts, and `DunedinPACE` was
trained on whole blood.

## Questions for the authors

1. In `GSE93266` (de Vega 2017), Results state sites were found "after correcting
   for age, BMI, and differences in cell proportions," yet published differences
   match the uncorrected matrix (r = 0.998, slope 0.98; uncorrected Wilcoxon
   recovers 92%) — which matrix was tested?
2. Could GEO records note aggregate cross-series overlaps (plus sex, age, and the
   10 exclusions in `GSE156792`)?
3. In `GSE111183`, what results hold in a larger cohort adjusting for observed
   age and joint cell fractions on normalized IDATs?
4. In `GSE327255`, does `cg19803194` replicate on mixed slides given `rs4909073`
   (9 bp, MAF 6.0%)?

## Reproduce

Runs live in ~135 s cold (~95 s cached), printing zero raw IDs or small-cell pair
breakdowns. Full disclosures and tables are in [DETAILS.md](DETAILS.md).

```bash
python mecfs-methylation-ewas-6cohort-audit/reproduce.py
```
