# Walitt et al. (2024) Skeletal Muscle RNA-seq (`GSE245661` / `PRJNA954397`) Forensic Audit

Standalone public forensic audit of the NIH Deep Phenotyping of Post-Infectious ME/CFS vastus lateralis skeletal muscle RNA-seq cohort (Walitt et al., *Nature Communications* 2024, DOI [`10.1038/s41467-024-45107-3`](https://doi.org/10.1038/s41467-024-45107-3); NCBI GEO [`GSE245661`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE245661); BioProject / ENA [`PRJNA954397`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA954397), `25` libraries: `13` PI-ME/CFS and `12` healthy volunteers).

> **Honest Scope Note:** Neither finding establishes intent or pinpoints the wet-lab vs metadata origin of the discrepancy. Why one participant's recorded GEO sex disagrees with the RNA cannot be determined from public expression files alone (and was not pursued for identity inference). Cross-library mitochondrial RNA admixture is balanced across diagnostic groups (`median 2.84%` vs `2.75%`, Mann-Whitney `p = 0.707`), and at `n = 13 vs 12`, genome-wide differential expression only has 80% power to detect medium-to-large effects (`~1.6–1.9`-fold for the median expressed gene depending on the count pipeline and variance model), so `0` genes at `FDR < 0.10` does **not** rule out subtler transcriptional differences.

## Key Reproduced Findings

1. **Sex-marker concordance in public GEO counts (`24/25` match; `1/13` patient mismatch):**
   - Directly from the public NCBI GEO series matrix (`GSE245661_series_matrix.txt.gz`) and NCBI-generated GRCh38.p13 raw counts (`GSE245661_raw_counts_GRCh38.p13_NCBI.tsv.gz`), **`24/25`** libraries match their recorded GEO sex (`12/12` controls, `12/13` patients) on `XIST` (GeneID `7503`) versus five Y-chromosome markers (`RPS4Y1`, `DDX3Y`, `KDM5D`, `USP9Y`, `UTY`).
   - **`1/13`** PI-ME/CFS libraries recorded in GEO as **Male** expresses unambiguous **Female** RNA: `XIST = 68.77 CPM` (`117.3%` of the cohort female median `58.62 CPM`) and 5-gene Y sum `= 0.92 CPM` (`0.61%` of the male median `150.76 CPM`; `RPS4Y1 = 0.44 CPM`).

2. **Opposite-sex RNA contamination directly visible in GEO counts & live ENA FASTQ chrM mixtures:**
   - Ranking all 25 libraries in the public GEO counts matrix by opposite-sex RNA fraction flags the exact three heavily mixed libraries at the top: **`27.95%`** male Y-gene signal in a female PI-ME/CFS library (`Y5 = 42.13 CPM` alongside `XIST = 52.00 CPM`), **`4.88%`** female `XIST` in a male control library (`2.86 CPM`), and **`3.83%`** male Y-gene signal in a second female PI-ME/CFS library (`5.78 CPM`).
   - **Live ENA FASTQ verification (`--ena-check`, ~12 s, zero disk storage):** Streaming `400,000` raw R1 reads per run directly over HTTP gzip from ENA `PRJNA954397` against exact 21-mer probes built from RefSeq rCRS (`NC_012920.1`) confirms substantial foreign mitochondrial alleles right in the deposited FASTQs:
     - **`SRR26419349`** (haplogroup J markers): median own-haplogroup alt fraction **`46.8%`** (implied foreign/reference share **`~53.2%`**, e.g. `chrM:11251 A>G` `39.3%` alt / `60.7%` ref; `chrM:15452 C>A` `41.1%` / `58.9%`).
     - **`SRR26419357`** (haplogroup C markers): median own-haplogroup alt fraction **`86.3%`** (implied foreign/reference share **`~13.7%`**, e.g. `chrM:7196 C>A` `86.9%` / `13.1%`; `chrM:4715 A>G` `83.3%` / `16.7%`).
     - **`SRR26419348`** (haplogroup K markers): median own-haplogroup alt fraction **`82.7%`** across transcripts (ranging from `89.9%` in `CO3` down to `66.0%` in `ND4`; full-depth transcript-level foreign share `11%–64%`).
     - **`SRR26419339`** (low-admixture comparison run from the same batch): median minor-allele share **`0.6%`** (`0.4%–2.6%`).
   - Across all `25` libraries (`--results-dir`), rare-homoplasmic chrM admixture has **`median 2.84%`** (range `0.98%–13.83%` across `24` estimable libraries; `23/24 > 1%`, `5/24 > 5%`; `3/25` libraries carry `20–23` intermediate `15%–85%` chrM sites: `SRR26419349`, `SRR26419357`, `SRR26419348`).

3. **Genome-wide case-vs-control DE (`0` genes at `FDR < 0.10`):**
   - TMM-normalized `log2(CPM + 0.5)` empirical-Bayes moderated linear models (`~ sex + group`, BH-FDR) across `~16k` expressed genes in the public GEO count matrix yield **`0` genes at `FDR < 0.05`** and **`0` genes at `FDR < 0.10`** across every specification:
     - All `25` libraries (RNA-sex adjusted): `16,107` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.266`).
     - All `25` libraries (GEO-sex adjusted): `16,107` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.315`).
     - Excluding the `1` sex-mismatched library (`n = 24`): `16,024` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.264`).
     - Excluding the top `3` opposite-sex mixed libraries (`n = 22`): `16,069` genes, **`0` at `FDR < 0.10`** (`min FDR = 0.296`).

## Usage

```bash
# Default live GEO check (~5 s; sex-marker audit + opposite-sex signal + DE):
python reproduce.py

# Include live ENA FASTQ chrM mixture verification (~15 s, zero disk storage):
python reproduce.py --ena-check

# Optional: summarize full 25-library per-run chrM mixture tables:
python reproduce.py --results-dir /path/to/chrm_tables
```

All outputs are computed live from public NCBI GEO, RefSeq, and ENA files (or supplied per-run chrM tables) with zero hardcoded fallback results and zero participant or GEO sample identifiers printed.
