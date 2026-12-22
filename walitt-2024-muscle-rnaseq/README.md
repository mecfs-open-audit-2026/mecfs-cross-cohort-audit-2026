# Walitt et al. (2024) Skeletal Muscle RNA-seq (`GSE245661` / `PRJNA954397`) Forensic Audit

> **Research use only — not clinical advice.** This audit evaluates technical, statistical, and reproducibility properties of published human datasets; it does not diagnose, treat, or provide medical guidance for any individual.

Standalone public forensic audit of the NIH Deep Phenotyping of Post-Infectious ME/CFS vastus lateralis skeletal muscle RNA-seq cohort (Walitt et al., *Nature Communications* 2024, DOI [`10.1038/s41467-024-45107-3`](https://doi.org/10.1038/s41467-024-45107-3); NCBI GEO [`GSE245661`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245661); BioProject / ENA [`PRJNA954397`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA954397), `25` libraries: `13` PI-ME/CFS and `12` healthy volunteers).

> **Honest Scope Note:** Neither finding establishes intent or pinpoints the wet-lab vs. metadata origin of the discrepancy. Why one library's recorded GEO sex disagrees with its RNA cannot be determined from public expression files alone (and was not pursued for identity inference). Cross-library mitochondrial RNA admixture is balanced across diagnostic groups (`median 2.84%` vs `2.75%`, Mann-Whitney `p = 0.707`), and at `n = 13 vs 12`, genome-wide differential expression only has 80% power to detect medium-to-large effects (`~1.6–1.9`-fold for the median expressed gene depending on the count pipeline and variance model), so `0` genes at `FDR < 0.10` does **not** rule out subtler transcriptional differences.

## Key Reproduced Findings (Aggregate Counts Only)

1. **Sex-marker concordance in public GEO counts (`24/25` match; `1/25` mismatch):**
   - Directly from the public NCBI GEO series matrix (`GSE245661_series_matrix.txt.gz`) and NCBI-generated GRCh38.p13 raw counts (`GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz`), **`24/25`** libraries match their recorded GEO sex (`12/12` healthy volunteers, `12/13` PI-ME/CFS) on `XIST` (GeneID `7503`) versus five Y-chromosome markers (`RPS4Y1`, `DDX3Y`, `KDM5D`, `USP9Y`, `UTY`).
   - **One further library's recorded sex disagrees with its RNA** (no run accession, sample identifier, direction, or individual expression values are printed).

2. **Cross-library RNA admixture directly visible in GEO counts & live ENA FASTQ chrM mixtures:**
   - Across all `25` libraries in the public GEO count matrix, **`3/25`** libraries exceed `3%` opposite-sex RNA signal (`range 3.8%–27.9%`, versus cohort median `1.25%`).
   - Across full-depth `PRJNA954397` skeletal-muscle chrM summaries (`--results-dir`), **three libraries carry `14–53%` foreign mitochondrial reads** (`20–23` intermediate `15%–85%` chrM sites per library); even a fast untargeted live ENA stream (`--ena-check`, `200,000` R1 reads/run against RefSeq rCRS `NC_012920.1`, zero run IDs, zero haplogroups, and zero per-site allele lists emitted) immediately flags `2/25` libraries at `>= 5` non-systematic `15%–50%` chrM sites (`7–10` sites, median minor-allele share `20.0%–30.1%`).
   - Across all `25` libraries (`--results-dir`), rare-homoplasmic chrM admixture has **`median 2.84%`** (range `0.98%–13.83%` across `24` estimable libraries; `23/24 > 1%`, `5/24 > 5%`), balanced across groups (`median 2.84%` vs `2.75%`, Mann-Whitney `p = 0.707`).

3. **Genome-wide case-vs-control DE (`0` genes at `FDR < 0.10`):**
   - TMM-normalized `log2(CPM + 0.5)` empirical-Bayes moderated linear models (`~ sex + group`, BH-FDR) across `~16k` expressed genes in the public GEO count matrix yield **`0` genes at `FDR < 0.05`** and **`0` genes at `FDR < 0.10`** across every specification:
     - All `25` libraries (RNA-sex adjusted): `16,107` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.266`).
     - All `25` libraries (GEO-sex adjusted): `16,107` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.315`).
     - Excluding the `1` sex-mismatched library (`n = 24`): `16,024` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.264`).
     - Excluding the top `3` opposite-sex mixed libraries (`n = 22`): `16,069` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.296`).

## Usage

```bash
# Default live GEO check (~5 s; aggregate sex-marker concordance + opposite-sex counts + DE):
OMP_NUM_THREADS=1 python reproduce.py

# Include untargeted live ENA FASTQ chrM mixture census across all 25 muscle runs (aggregate counts only):
OMP_NUM_THREADS=1 python reproduce.py --ena-check

# Optional: summarize full 25-library per-run chrM mixture tables (aggregate counts only):
OMP_NUM_THREADS=1 python reproduce.py --results-dir /path/to/chrm_tables
```

All outputs are computed live from public NCBI GEO, RefSeq, and ENA files (or supplied per-run chrM tables) with zero hardcoded fallback results and zero participant, GEO sample, sequencing-run, haplogroup, or per-site allele details printed.
