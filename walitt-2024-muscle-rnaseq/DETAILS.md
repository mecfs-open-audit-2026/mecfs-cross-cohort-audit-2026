# Walitt et al. (2024) Skeletal Muscle RNA-Seq — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) from public NCBI GEO
(`GSE245661_series_matrix.txt.gz`, `GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz`),
RefSeq rCRS (`NC_012920.1`), and ENA streams (or supplied per-run chrM tables)
with zero hardcoded results and zero participant, sample, sequencing-run,
mitochondrial lineage, or per-site allele details printed. Aggregate counts only. Research
use only; not medical advice.

## 1. Aggregate Sex-Marker Concordance and Admixture Census

- **Sex-marker concordance (`XIST` GeneID 7503 vs `RPS4Y1`, `DDX3Y`, `KDM5D`,
  `USP9Y`, `UTY`):** 24 of 25 libraries match recorded GEO sex (12 of 12
  healthy volunteers, 12 of 13 PI-ME/CFS); 1 further library's recorded sex
  disagrees with its RNA.
- **GEO opposite-sex RNA admixture:** 3 of 25 libraries exceed 3% opposite-sex
  RNA signal (range 3.8%–27.9%, versus cohort median 1.25%).
- **Full-depth mitochondrial summaries (`--results-dir`):** 3 libraries carry
  14%–53% foreign mitochondrial reads (20–23 intermediate 15%–85% chrM sites
  per library). Rare-homoplasmic chrM admixture across 24 estimable libraries
  has median 2.84% (range 0.98%–13.83%; 23 of 24 > 1%, 5 of 24 > 5%) and is
  balanced across diagnostic groups (median 2.84% vs 2.75%, Mann-Whitney
  p = 0.707).
- **Untargeted live ENA stream (`--ena-check`, 200,000 R1 reads/run against
  RefSeq rCRS `NC_012920.1`):** Flags 2 of 25 libraries with >= 5
  non-systematic 15%–50% chrM sites (7–10 sites, median minor-allele share
  20.0%–30.1%).

## 2. Genome-Wide Differential Expression Sensitivity Table (`~ sex + group`)

TMM-normalized `log2(CPM + 0.5)` empirical-Bayes moderated linear models with
Benjamini-Hochberg FDR control:

| Specification | Libraries (n) | Expressed Genes | Genes FDR < 0.05 | Genes FDR < 0.10 | Min FDR |
|---|---:|---:|---:|---:|---:|
| All libraries (RNA-sex adjusted) | 25 | 16,107 | 0 | 0 | 0.266 |
| All libraries (GEO-sex adjusted) | 25 | 16,107 | 0 | 0 | 0.315 |
| Excluding 1 sex-mismatched library | 24 | 16,024 | 0 | 0 | 0.264 |
| Excluding top 3 opposite-sex mixed libs | 22 | 16,069 | 0 | 0 | 0.296 |

Statistical power note: at n = 13 vs 12, genome-wide differential expression
has 80% power to detect medium-to-large effects (~1.6–1.9-fold for the median
expressed gene depending on the count pipeline and variance model), so 0 genes
at FDR < 0.10 does not rule out subtler transcriptional differences.
