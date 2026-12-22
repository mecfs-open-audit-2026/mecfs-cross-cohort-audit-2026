# Dibble et al. (2024) Public TCR Sequencing (`PRJNA940635`) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) from public ENA HTTPS FASTQ
streams or supplied fragment/molecule tables with zero hardcoded results and
zero participant, sample, or sequencing-run IDs printed. Aggregate counts only.
Research use only; not medical advice.

## 1. Live ENA FASTQ Stream Signature (~15 s, First 50,000 Paired Reads per Run)

Streaming the first 50,000 paired reads directly over HTTPS gzip from
`ftp.sra.ebi.ac.uk` across three sentinel runs from `PRJNA940635` identifies
chimeric molecules beginning with this study's 6-nt UMI + `ATAG`, followed at
0-based position 10 by full-length Ion Torrent A and P1 adapters, an 8-nt inner
barcode linker, and frequently a nested second 6-nt UMI + `ATAG`:
- **Affected run 1:** 89.0% Ion adapter share (62.0% both A + P1, 14.2% A only,
  12.8% P1 only, 11.0% none; 40.7% nested inner 6-nt UMI + `ATAG`).
- **Affected run 2:** 86.5% Ion adapter share (65.5% both A + P1, 11.0% A only,
  10.0% P1 only, 13.5% none; 40.9% nested inner 6-nt UMI + `ATAG`).
- **Shared top five 8-nt inner linkers in identical proportions across both
  affected runs:** `GGTGATAC` (33%), `ACCAGCTC` (13%), `GGTGCGAG` (11%),
  `ACCAGATA` (7%), and `TTCAGCTC` (4%).
- **Clean comparison run from the same BioProject:** 1.3% Ion adapter share
  (98.7% none) and 0.0% nested inner tag.

## 2. Full 302-Library Contamination and Recombination Census (`--data-dir`)

Across 133,022,636 receptor junction read pairs in all 302 passing CD8 and CD4
libraries (159 women):
- **Ion-format carry-over product:** 10.88% (14,477,289 read pairs);
  per-library median 2.20% (CD8 4.49%, CD4 1.34%; 10th–90th percentile
  0.26%–29.16%); 73 of 302 libraries > 10% (60 CD8, 13 CD4); 13 of 154 CD8
  libraries > 50% (0 of 148 CD4); maximum 94.34%.
- **Cross-library fragment recurrence and PCR recombination:** 19.04% of
  molecules sit on DNA fragments whose exact 20-nt ends also appear in another
  library. Post-pooling PCR recombination generates 12.41% excess fragments
  across all private molecules (12.99% among V-identified molecules; 1.1493
  fragments per molecule), with a median PCR duplication of 87.3 read pairs per
  private molecule.
- **Public-clonotype distortion and foreign ownership (`strict_d`):** 96.2% (51
  of 53) of >= 10-person TRB nucleotide sequences and 79.3% for TRA appear on
  Ion-format product fragments, compared with 2.5% of 1-person TRB sequences.
  By ordinary private-molecule ownership, 1.14% of product read pairs come from
  the library's own participant versus 14.31% owned by another participant,
  44.66% shared with no single owner, and 39.90% product-only (median 8 other
  donor participants per library; 90th percentile 57). In blind synthetic-label
  calibrations tied to foreign-DNA share, ~57% of naive read-level scans reach
  FWER p < 0.05.

## 3. Post-Scrub Group Balance, Clonality, and Shared-Clonotype Scans (`--data-dir --roster`)

- **Contamination balance across groups (`product_pair_share`):** ME/CFS vs not
  ME/CFS Mann-Whitney p = 0.4599 in CD8 (4-group Kruskal-Wallis p = 0.6330) and
  p = 0.7342 in CD4 (4-group KW p = 0.0795).
- **Post-scrub clonality and MAIT share (depth-sextile x age-band
  permutations):**
  - CD8 top TRB clone median: 6.26% vs 6.94% (MW p = 0.7072, perm p = 0.7626).
  - CD8 Simpson index: 0.86% vs 1.05% (p = 0.7236).
  - CD8 rarefied richness: 82.28 vs 82.11 (p = 0.8016).
  - CD8 MAIT share: 7.64% vs 6.04% (p = 0.2574).
  - CD4 metrics: all null (p = 0.11–0.58).
- **Primary shared-clonotype and convergence-group scans (TRB, >= 5 persons,
  2,000 stratified permutations):** Across all 5 non-empty primary scans (T1
  clonotypes and T2 1-mismatch convergence groups in CD8, CD4, and CD8+CD4),
  minimum family-wise p = 0.2789 (0.274 in the full multi-contrast pipeline;
  top feature `TRBV20|CSARDL.SSYNEQFF`, 6 of 76 vs 0 of 77).
