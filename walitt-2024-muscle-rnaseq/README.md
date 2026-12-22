# Walitt et al. (2024) — Skeletal Muscle RNA-Seq (`GSE245661` / `PRJNA954397`) Audit

Paper: Walitt et al., *Nature Communications* (2024), DOI
[`10.1038/s41467-024-45107-3`](https://doi.org/10.1038/s41467-024-45107-3) (NIH
Deep Phenotyping of Post-Infectious ME/CFS). Deposits: NCBI GEO
[`GSE245661`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245661) and
ENA [`PRJNA954397`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA954397) (25
thigh-muscle biopsies: 13 post-infectious ME/CFS, 12 healthy volunteers).
Research use only; not medical advice.

**Verdict:** Secondary claim affected — the paper's muscle gene-expression null holds across every adjustment and exclusion model (0 genes at 10% FDR); 1 of 25 libraries has a sex mismatch and 3 carry 14%–53% foreign mitochondrial reads, serving as a QC note for downstream reuse (subtler shifts remain open at n = 13 vs 12).

## Summary

Walitt et al. profiled gene expression in thigh-muscle biopsies from 13 people
with post-infectious ME/CFS and 12 healthy volunteers. Checking the public
count matrix and raw sequencing streams using aggregate summaries only shows
three technical points: 1 of 25 libraries has a recorded GEO sex disagreeing
with its X- and Y-chromosome RNA; 3 of 25 libraries carry over 3% opposite-sex
RNA (and 3 carry 14%–53% foreign mitochondrial reads, with low-level
mitochondrial admixture balanced across groups); and genome-wide testing finds
0 genes passing a 10% false-discovery rate across every adjustment and
exclusion model. Because 13 versus 12 biopsies only have 80% power for
medium-to-large shifts (~1.6–1.9-fold), null counts do not rule out subtler
muscle differences.

## Main findings

Comparing `XIST` against five Y-chromosome markers (`RPS4Y1`, `DDX3Y`, `KDM5D`,
`USP9Y`, `UTY`) in the GRCh38.p13 count matrix shows 24 of 25 libraries match
recorded GEO sex (12/12 healthy volunteers, 12/13 ME/CFS), while 1 library's
recorded sex disagrees with its RNA (aggregate count only; no sample ID,
direction, or individual values are printed).

Cross-library RNA admixture appears in both GEO counts and ENA sequencing
streams. Three of 25 libraries exceed 3% opposite-sex RNA in GEO counts (range
3.8%–27.9%, cohort median 1.25%). Across full-depth mitochondrial summaries
(`--results-dir`), 3 libraries carry 14%–53% foreign mitochondrial reads, and
rare-homoplasmic admixture has median 2.84% (balanced across groups: 2.84% vs
2.75%, p = 0.707). A fast untargeted live ENA stream (`--ena-check`) likewise
flags 2 of 25 libraries with >= 5 intermediate mitochondrial sites (median
20.0%–30.1%).

Empirical-Bayes moderated linear models (`~ sex + group`, TMM `log2(CPM + 0.5)`)
across ~16,000 expressed genes yield 0 genes at FDR < 0.05 and 0 at FDR < 0.10
across all four checks: all 25 libraries (RNA sex or GEO sex), 24 excluding the
sex mismatch, and 22 excluding the top 3 opposite-sex mixed libraries.

| Audit Check (`GSE245661` / `PRJNA954397`, Aggregate Only) | Observed Result |
|---|---|
| Sex-marker concordance (`XIST` vs 5 Y genes) | 24/25 match (12/12 HV, 12/13 ME/CFS); 1 mismatch |
| Opposite-sex RNA signal in GEO counts | 3/25 > 3% (range 3.8%–27.9%; median 1.25%) |
| Mitochondrial admixture (`--results-dir`) | 3 libs 14%–53%; balanced 2.84% vs 2.75% (p = 0.707) |
| Genome-wide DE across 4 specs (n = 25, 24, 22) | 0 at FDR < 0.10 (min FDR 0.264–0.315) |

## What holds up and limits

Mitochondrial admixture is balanced across groups (p = 0.707), adding noise
rather than bias. Public files alone cannot show whether the sex mismatch arose
in the wet lab or metadata entry (identity inference was not pursued), and 13
vs 12 biopsies only give 80% power for ~1.6–1.9-fold shifts.

## Questions for the authors

1. Can GEO metadata for `GSE245661` be checked for the single library whose
   recorded sex disagrees with its X- and Y-chromosome RNA?
2. Were the 3 muscle libraries showing opposite-sex and mitochondrial admixture
   sequenced on shared lanes or plates?

## Reproduce

Default mode runs live in ~5 s from GEO, printing aggregate counts only (zero
sample, run, lineage, or per-site details). Full DE specs and admixture ranges
are in [DETAILS.md](DETAILS.md).

```bash
# Default live GEO check (~5 s; aggregate sex-marker concordance + opposite-sex counts + DE):
OMP_NUM_THREADS=1 python reproduce.py

# Include untargeted live ENA FASTQ chrM mixture census across all 25 muscle runs (aggregate counts only):
OMP_NUM_THREADS=1 python reproduce.py --ena-check

# Optional: summarize full 25-library per-run chrM mixture tables (aggregate counts only):
OMP_NUM_THREADS=1 python reproduce.py --results-dir /path/to/chrm_tables
```
