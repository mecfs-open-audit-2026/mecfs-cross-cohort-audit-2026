# Chalder et al. (2026): Saliva PTPRN2 DNA Methylation

Paper: Chalder et al., *Journal of Translational Medicine* (2026), [DOI
10.1186/s12967-026-08162-6](https://doi.org/10.1186/s12967-026-08162-6)
(`PMC13251012`).
Public data:
[`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) on NCBI
GEO (54 ME/CFS patients, 21 sedentary controls; `GPL21145` manifest) and open-access
supplement Table S3.

**Verdict:** Main claim affected — the 22-point saliva PTPRN2 methylation drop is absent in the raw scanner files (-0.10 points, 95% CI -2.5 to +2.3) and created by a slide-wise correction that had diagnosis in its model, in a design where 11 of 14 slides hold one group; a standard re-run on the deposited arrays does not reproduce the size, so the exact cause remains open.

## Summary

Chalder et al. reported a large 22.0 percentage-point drop in saliva DNA methylation
at the gene PTPRN2 (`cg19803194`) in ME/CFS patients compared with sedentary
controls. When we read the raw Illumina microarray scanner files directly from NCBI
GEO, before any downstream data-processing software is run, that difference is
absent: patients average 74.97% methylation and controls average 75.07% (-0.10
percentage points, 95% CI -2.5 to +2.3). We checked that each released column
matches its annotated raw file (73 of 73 testable arrays) and that
sex-chromosome signals agree with the recorded sex (75 of 75). Comparing each
person's published value against their own raw scanner reading shows that data
preprocessing shifted patients downward relative to controls by 21.52
percentage points, on arrays where 11 of 14 laboratory slides held only one
group. For this probe type (Type I), the released log2-odds values are an exact
slide-by-slide shift and rescaling of the raw values, with diagnosis included in
the correction model, so the gap arises in the slide-correction step. Processing
changed the group difference by more than 10 points at only 7 of 710,267
released probes, and by more than 15 points only at this one. Re-running a
standard version of this step on the 75 deposited arrays did not reproduce the
gap, so the exact cause remains open.

## Main findings

We reproduced the paper's published cell-adjusted estimate (-2.468 on the log2-odds
scale in Table S4) from the released GEO matrix, then computed the exact same probe
(`cg19803194`, a Type I Green probe) directly from the 75 raw green-channel
`.idat.gz` scanner files. Across unadjusted, cell-adjusted, and full covariate
models, the 22-point gap appears only after processing.

| Comparison at `cg19803194` (ME/CFS minus controls) | Released GEO matrix | Raw scanner IDAT (`offset = 100`) | Within-sample shift (`released - raw`) |
|---|---|---|---|
| Unadjusted mean difference | -22.0 pp (63.6% vs 85.6%) | -0.10 pp [-2.5, +2.3] (74.97% vs 75.07%) | -21.89 pp [-28.11, -15.67] |
| Adjusted for Table S3 cell fractions | -21.85 pp [-27.76, -15.94] | -0.33 pp [-2.81, +2.16] | -21.52 pp [-27.61, -15.43] |
| Adjusted for cells, age, sex, BMI, and slide | -11.99 pp [-25.33, +1.35] | -2.36 pp [-9.42, +4.71] | -9.64 pp [-19.25, -0.02] |

Slide layout compounds the problem: only 3 of the 14 BeadChip slides mixed
patients and controls (11 of 14 held only one group). Within mixed slides, the
two groups were shifted differently, as happens when diagnosis is included in a
slide correction. For released Type I probes, released log2-odds values are an
exact slide-by-slide shift and rescaling of the raw values, with the two groups
on a mixed slide sharing the scale but receiving different shifts (the paper
describes an empirical-Bayes slide correction without naming a protected
covariate, and elsewhere mentions a "phenotype-free model" in a sentence about
BACON; the files establish the arithmetic form of the released values without
assuming software defaults or claiming the authors mis-described their method).
Processing changed the group difference by more than 10 points at only 7 of
710,267 released probes, and by more than 15 points only at `cg19803194` (98%
of released probes shift between -2.3 and +3.2 points). Re-running a standard
version of the slide correction on the 75 deposited arrays yields only -1.3 to
-2.5 points rather than -22, so the exact cause remains open. We also verified
sample identity across the array: each released column matches its annotated raw
file (73 of 73 testable arrays after centring within slide and group), and
sex-chromosome signals agree with the recorded sex (75 of 75).

## What holds up and limits

The authors deserve credit for depositing both the raw scanner `.idat.gz` archives
and the processed matrix openly, which makes this verification straightforward.
Re-running a standard slide correction on the 75 deposited arrays did not
reproduce the 22-point gap, so its exact cause remains open, and nothing here
implies intent. Within the 54 ME/CFS cases alone, raw and released methylation
values still correlate closely within slides (r = 0.977 after covariate and
slide adjustment), but across slides the order of patients changed substantially
(r = 0.56), so analyses that split patients by a fixed methylation cut-off
depend on the processing. Analyses that divide patients by the processed value
at this site inherit the same dependence (34 of 54 patients fall on the same
side of a same-sized split of the raw values). This check concerns `cg19803194`;
the other seven sites listed in Table 2 show smaller raw differences (6 to 14
points raw against 12 to 21 released) that are not array-wide significant. The
paper reports no second method or cohort for this site. This check does not show
that methylation there is identical in the two groups, and it does not test the
paper's microRNA or cell experiments.

## Questions for the authors

1. Which exact preprocessing pipeline, package versions, and design-matrix arguments
   converted `GSE327255_RAW.tar` into `GSE327255_MatrixProcessedGEO_beta.csv.gz`?
   In particular, because the 14 BeadChip slides have 37 positions with no
   deposited array, were arrays other than the 75 deposited ones included when
   the slide correction was run, and was it run once or in separate sets?
2. Because 11 of 14 slides held only one diagnostic group and the two groups
   were shifted differently within mixed slides, was diagnosis included in a
   slide-level batch adjustment applied across confounded slides?
3. Which reported differentially methylated sites survive standard raw-IDAT
   preprocessing (for example, `minfi` `preprocessNoob` without diagnosis-confounded
   batch adjustment) while accounting for slide?

## Reproduce

Runtime is about 1–3 minutes; `reproduce.py` streams the 1.3 GB raw GEO tar archive
directly without saving it to disk. Full sensitivity tables (including `offset = 0`
and leave-one-slide-out ranges) are in [DETAILS.md](DETAILS.md).

```bash
python chalder-2026-ptprn2/reproduce.py
# Or reuse local copies:
python chalder-2026-ptprn2/reproduce.py --data-dir /path/to/gse327255_dir --raw-tar /path/to/GSE327255_RAW.tar
```
