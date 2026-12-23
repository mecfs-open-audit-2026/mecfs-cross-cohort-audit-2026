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
  `USP9Y`, `UTY`):** Almost all libraries match recorded GEO sex; sex-marker
  discordance with metadata is detected in a small subset (group split and counts
  below five omitted).
- **GEO opposite-sex RNA admixture:** A small subset of libraries exceeds 3%
  opposite-sex RNA signal (versus cohort median 1.25%).
- **Full-depth mitochondrial summaries (`--results-dir`):** A small subset of
  libraries carries over 10% foreign mitochondrial reads (20–23 intermediate
  15%–85% chrM sites per flagged library). Rare-homoplasmic chrM admixture across
  estimable libraries has median 2.84% (almost all > 1%, 21% > 5%) and is balanced
  across diagnostic groups (median 2.84% vs 2.75%, Mann-Whitney p = 0.707).
- **Untargeted live ENA stream (`--ena-check`, 200,000 R1 reads/run against
  RefSeq rCRS `NC_012920.1`):** Flags a small subset of libraries with >= 5
  non-systematic 15%–50% chrM sites.

## 2. Genome-Wide Differential Expression Sensitivity Table (`~ sex + group`)

TMM-normalized `log2(CPM + 0.5)` empirical-Bayes moderated linear models with
Benjamini-Hochberg FDR control:

| Specification | Expressed Genes | Genes FDR < 0.05 | Genes FDR < 0.10 | Min FDR |
|---|---:|---:|---:|---:|
| All 25 libraries (RNA-sex adjusted) | 16,107 | 0 | 0 | 0.266 |
| All 25 libraries (GEO-sex adjusted) | 16,107 | 0 | 0 | 0.315 |
| Excluding sex-discordant library | 16,024 | 0 | 0 | 0.264 |
| Excluding top opposite-sex mixed libraries | 16,069 | 0 | 0 | 0.296 |

Statistical power note: at n = 13 vs 12, genome-wide differential expression
has 80% power to detect medium-to-large effects (~1.6–1.9-fold for the median
expressed gene depending on the count pipeline and variance model), so 0 genes
at FDR < 0.10 does not rule out subtler transcriptional differences.
