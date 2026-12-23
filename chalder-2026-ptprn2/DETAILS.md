# Chalder et al. (2026) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). All `cg19803194` tables, sample-matching (all testable arrays), sex-chromosome agreement (`75/75`), and within-case correlation checks below are computed directly by `reproduce.py` from `GSE327255` (NCBI GEO) and open-access supplement Table S3 (`12967_2026_8162_MOESM1_ESM.docx`); Section 4 summarizes complementary full-array (710,267 released probes) verification results on the same deposit.

## 1. Released GEO Matrix vs. Direct Raw Scanner Files (IDAT)

`reproduce.py` downloads the public GEO series matrix, released beta matrix, `GPL21145` MethylationEPIC probe manifest, and Table S3 cell fractions, then streams the 150-file `GSE327255_RAW.tar` archive (about 1.3 GB) and parses the 75 green-channel `.idat.gz` files (`cg19803194` is a Type I Green probe) without saving the archive to disk. We checked that each released column matches its annotated raw file (all testable arrays after centring within slide and group) and that sex-chromosome signals agree with the recorded sex (75 of 75).

| ME/CFS minus controls at `cg19803194` | Released GEO matrix | Direct raw IDAT (`offset = 100`) |
|---|---|---|
| Unadjusted means | 63.6% vs 85.6% (-22.0 pp) | 74.97% vs 75.07% (-0.10 pp, 95% CI -2.5 to +2.3; +0.06 pp at `offset = 0`) |
| Cell-adjusted (Table S4 log2-odds match = -2.468) | -21.85 pp [-27.76, -15.94] (log2-odds -2.468) | -0.33 pp [-2.81, +2.16] (log2-odds -0.020) |
| Cells + age + sex + BMI + slide | -11.99 pp [-25.33, +1.35] (log2-odds -1.418) | -2.36 pp [-9.42, +4.71] (log2-odds -0.189) |

The match to the paper's Table S4 is on the log2-odds coefficient (-2.468); the percentage-point HC3 95% confidence intervals are computed by `reproduce.py`.

## 2. Within-Sample Paired Shift (`released_beta - raw_scanner_beta`)

| Model (percentage points, HC3 95% CI) | Paired shift (`offset = 100`) | Leave-one-slide-out range (14 slides) | Paired shift (`offset = 0`) |
|---|---:|---:|---:|
| Diagnosis only | -21.89 [-28.11, -15.67] | -26.69 to -16.87 | -22.06 [-28.49, -15.63] |
| Diagnosis + Table S3 cell fractions | -21.52 [-27.61, -15.43] | -26.60 to -16.86 | -21.66 [-27.91, -15.40] |
| + age, sex, BMI, and slide indicators | -9.64 [-19.25, -0.02] | -14.51 to -2.40 | -10.24 [-19.93, -0.56] |

## 3. Slide Confounding, Mixed-Slide Shifts, and Within-Case Correlation

Only 3 of the 14 BeadChip slides contain both ME/CFS and control samples (11 of 14 hold only one group), so the full slide-adjusted model (-9.64 pp, leave-one-slide-out range -14.51 to -2.40 pp) is sensitive to which slides are included. HC3 intervals assume independent participants conditional on the design and do not capture shared processing error.

Within mixed slides, the two groups were shifted differently, as happens when diagnosis is included in a slide correction.

Within ME/CFS cases alone, raw and released values remain closely correlated within slides (r = 0.977 after adjusting for cell fractions, demographics, illness duration, and slide), whereas across slides the order of patients changed substantially (r = 0.56), so analyses that split patients by a fixed methylation cut-off depend on the processing. Analyses that divide patients by the processed value at this site inherit the same dependence (34 of 54 patients fall on the same side of a same-sized split of the raw values).

## 4. Full-Array Context, Slide-Correction Form, and Scope Limits

Two independent full-array re-analyses of all 710,267 released probes in `GSE327255` establish the following additional context:

- **Arithmetic form of the slide correction:** For released Type I probes (113,111 in total), released log2-odds values equal raw log2-odds times a slide-level scale plus a slide- and group-specific shift, with the two groups on mixed slides sharing the scale but receiving different shifts (as happens when diagnosis is included in a slide correction). The paper describes an empirical-Bayes slide correction without naming a protected covariate, and elsewhere mentions a "phenotype-free model" in a sentence about BACON; the files establish the arithmetic form of the released values without assuming software defaults or asserting how the authors described their pipeline.
- **Standard re-run limit:** Re-running a standard empirical-Bayes slide correction with diagnosis protected on the 75 deposited arrays gives only -1.3 to -2.5 points at `cg19803194` rather than -22, so the exact cause of the shift's magnitude remains open.
- **Array-wide distribution (710,267 released probes):** Processing changed the group difference by more than 10 points at only 7 of 710,267 released probes, and by more than 15 points only at `cg19803194` (98% of released probes shift between -2.3 and +3.2 points).
- **Other Table 2 sites and validation scope:** This check concerns `cg19803194`; the other seven sites listed in Table 2 show smaller raw differences in the same direction (6 to 14 points raw against 12 to 21 released) that are not array-wide significant. The paper reports no second method or cohort for `cg19803194`. This check does not show that methylation there is identical in the two groups, and it does not test the paper's microRNA or cell experiments.
