# Dibble et al. (2024) Public TCR Sequencing (`PRJNA940635`) — Technical Details

Supporting technical documentation for [README.md](README.md). All outputs are
computed live by [`reproduce.py`](reproduce.py) from public ENA HTTPS FASTQ
streams or supplied fragment/molecule tables with zero hardcoded results and
zero participant, sample, sequencing-run IDs, or raw read sequences printed.
Aggregate counts only. Research use only; not medical advice.

## 1. Live ENA FASTQ Stream Signature (~15 s, First 50,000 Paired Reads per Run)

Streaming the first 50,000 paired reads directly over HTTPS gzip from
`ftp.sra.ebi.ac.uk` across public runs from `PRJNA940635` (in nine files
checked, the first 100,000 reads differed from the whole file by at most 0.65
percentage points) identifies chimeric molecules beginning with this study's
6-nt UMI + `ATAG`, followed at 0-based position 10 in about 82% of adapter hits
by full-length Ion Torrent A and P1 adapters, a barcode linker mostly 7 to 9
bases long (index plus 4-letter library ID), and a nested second 6-nt UMI +
`ATAG` (in 94% of nested tags, the four letters before the tag are one of the
ten library IDs in Additional file 4, matching the library's own ID no more
often than chance: 8.7% vs 10.0%):
- **Affected run 1:** 89.0% Ion adapter share (62.0% both A + P1, 14.2% A only,
  12.8% P1 only, 11.0% none; ~71% nested inner tag allowing 4–15 nt linkers,
  40.7% under a fixed 8-nt window).
- **Affected run 2:** 86.5% Ion adapter share (65.5% both A + P1, 11.0% A only,
  10.0% P1 only, 13.5% none; ~72% nested inner tag allowing 4–15 nt linkers,
  40.9% under a fixed 8-nt window).
- **Shared top five 8-nt prefixes after adapter A across both affected runs:**
  `GGTGATAC` (33%), `ACCAGCTC` (13%), `GGTGCGAG` (11%), `ACCAGATA` (7%), and
  `TTCAGCTC` (4%).
- **Low-carry-over comparison run from the same BioProject:** 1.3% Ion adapter
  share (98.7% none) and ~71% nested inner tag once 4–15 nt linkers are allowed
  (0.0% only under the overly narrow fixed 8-nt window).
- **Interpretation:** Best explained by carry-over of finished Ion-format
  libraries built with the same barcode scheme; when it entered, and from whose
  samples, is unknown. The paper itself reports removing five cross-contaminated
  CD8 libraries, without mentioning Ion-format material.

## 2. Full 302-Library Contamination and Recombination Census (`--data-dir`)

Across 133,022,636 receptor junction read pairs in all 302 passing CD8 and CD4
libraries (159 women):
- **Ion-format carry-over product:** 10.88% (14,477,289 read pairs);
  per-library median 2.20% (CD8 4.49%, CD4 1.34%; 10th–90th percentile
  0.26%–29.16%); 73 of 302 libraries > 10% (60 CD8, 13 CD4); 13 of 154 CD8
  libraries > 50% (0 of 148 CD4; some above 90%).
- **Cross-library fragment recurrence and PCR recombination:** 19.04% of
  molecules sit on DNA fragments whose exact 20-nt ends also appear in another
  library. Post-pooling PCR recombination generates 12.41% excess fragments
  across all private molecules (12.99% among V-identified molecules; 1.1493
  fragments per molecule), with a median PCR duplication of 87.3 read pairs per
  private molecule.
- **Public-clonotype overlap and ownership decomposition (`strict_d`):** 51 of
  53 beta sequences seen in >= 10 people (96.2%, and 79.3% for alpha) also
  occur on Ion-format product fragments (compared with 2.5% of 1-person TRB
  sequences); in raw reads, roughly 50% of those sequences' read pairs carry
  the adapter. By private-molecule ownership, 1.14% of product read pairs match
  the library's own participant and 14.31% match another participant, while
  84.56% have no assigned owner (44.66% shared with no single owner and 39.90%
  product-only; median 8 other donor participants per library, 90th percentile
  57).
- **Synthetic false-positive calibration (re-user warning):** If diagnosis were
  tied to foreign-DNA share across 72 synthetic scans, 57% of naive read-level
  scans reach false FWER p < 0.05; with unrelated random labels the rate is
  2.8%. This warns secondary re-users rather than reflecting an error in the
  published paper (which ran no shared-clonotype scan).

## 3. Group Balance, Post-Scrub Diversity, and Shared-Clonotype Scans (`--data-dir --roster`)

- **Contamination balance across groups (`product_pair_share`):** No difference
  detected between ME/CFS and controls: CD8 ratio 1.26 (95% CI 0.71–2.31,
  Mann-Whitney p = 0.4599; 4-group Kruskal-Wallis p = 0.6330) and CD4 ratio
  0.93 (95% CI 0.55–1.55, MW p = 0.7342; 4-group KW p = 0.0795; severe ME vs
  healthy in CD4 ratio 0.46 [0.22–0.96], unadjusted p = 0.038). Across 302
  libraries, 80% power detects only ~2- to 2.5-fold differences, so smaller
  imbalances cannot be excluded.
- **Post-scrub clonality and MAIT share (depth-sextile x age-band
  permutations; we did not rerun the paper's four-group Rényi-entropy or P-SVM
  classifier):**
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
