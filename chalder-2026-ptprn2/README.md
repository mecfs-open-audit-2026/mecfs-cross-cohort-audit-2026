# Chalder et al. (2026): Saliva PTPRN2 DNA Methylation

Paper: Chalder et al., *Journal of Translational Medicine* (2026), [DOI
10.1186/s12967-026-08162-6](https://doi.org/10.1186/s12967-026-08162-6)
(`PMC13251012`).
Public data:
[`GSE327255`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE327255) on NCBI
GEO (54 ME/CFS patients, 21 sedentary controls; `GPL21145` manifest) and open-access
supplement Table S3.

**Verdict:** Main claim affected — the 22-point saliva PTPRN2 methylation drop is absent in raw scanner files (-0.10 points) and arises during preprocessing across unmixed slides; within-patient symptom rankings were not tested.

## Summary

Chalder et al. reported a large 22.0 percentage-point drop in saliva DNA methylation
at the gene PTPRN2 (`cg19803194`) in ME/CFS patients compared with sedentary
controls. When we read the raw Illumina microarray scanner files directly from NCBI
GEO, before any downstream data-processing software is run, that difference is
absent: patients average 74.97% methylation and controls average 75.07% (-0.10
percentage points). Comparing each person's published value against their own raw
scanner reading shows that data preprocessing shifted patients downward relative to
controls by 21.52 percentage points, on arrays where 11 of 14 laboratory slides held
only one group. This check isolates the group gap to a processing step rather than
raw scanner signal, though it does not identify which code step caused the shift or
test whether within-patient rankings relate to symptoms.

## Main findings

We reproduced the paper's published cell-adjusted estimate (-2.468 on the log2-odds
scale in Table S4) from the released GEO matrix, then computed the exact same probe
(`cg19803194`, a Type I Green probe) directly from the 75 raw green-channel
`.idat.gz` scanner files. Across unadjusted, cell-adjusted, and full covariate
models, the 22-point gap appears only after processing.

| Comparison at `cg19803194` (ME/CFS minus controls) | Released GEO matrix | Raw scanner IDAT (`offset = 100`) | Within-sample shift (`released - raw`) |
|---|---|---|---|
| Unadjusted mean difference | -22.0 pp (63.6% vs 85.6%) | -0.10 pp (74.97% vs 75.07%) | -21.89 pp [-28.11, -15.67] |
| Adjusted for Table S3 cell fractions | -21.85 pp [-27.76, -15.94] | -0.33 pp [-2.81, +2.16] | -21.52 pp [-27.61, -15.43] |
| Adjusted for cells, age, sex, BMI, and slide | -11.99 pp [-25.33, +1.35] | -2.36 pp [-9.42, +4.71] | -9.64 pp [-19.25, -0.02] |

Slide layout compounds the problem: only 3 of the 14 BeadChip slides mixed patients
and controls. On the mixed slide with 2 patients and 4 controls, patients actually
read slightly higher than controls in the raw scanner files (+1.47 percentage
points), yet appear 25.0 percentage points lower in the released matrix. Four of the
eight patient-versus-control pairs on that single slide reverse order between the
raw files and the released table, which rules out any shared monotone rescaling of
the slide.

## What holds up and limits

The authors deserve credit for depositing both the raw scanner `.idat.gz` archives
and the processed matrix openly, which makes this verification straightforward. Our
script does not identify which specific normalization, batch-correction, or
filtering step produced the 21.52-point shift, and nothing here implies intent. In
addition, within the 54 ME/CFS cases alone, raw and released methylation values
still correlate closely (r = 0.977 after covariate and slide adjustment), so
continuous variation among patients remains open and cannot be evaluated without
linked clinical outcomes.

## Questions for the authors

1. Which exact preprocessing pipeline, package versions, and design-matrix arguments
   converted `GSE327255_RAW.tar` into `GSE327255_MatrixProcessedGEO_beta.csv.gz`,
   and which step introduced the 21.52 percentage-point group shift at `cg19803194`?
2. Because 11 of 14 slides held only one diagnostic group and 4 of 8 cross-group
   pairs reversed order on one mixed slide, was group-specific processing or a
   slide-level batch adjustment such as `ComBat` applied across confounded slides?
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
