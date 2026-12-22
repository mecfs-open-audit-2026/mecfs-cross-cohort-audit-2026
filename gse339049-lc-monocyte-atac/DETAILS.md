# Velthuijs, Röring, Groh, Mhlanga Lab (`GSE339049`) — Technical Details

Supporting technical documentation for [README.md](README.md). Research use
only; not medical advice. Nothing here shows that the depositors' biological
conclusion is wrong; no paper is linked to `GSE339049` or `GSE335593` yet
(`pmids = []` as of Dec 2026), and the depositors have not had a chance to
respond.

## 1. Public Deposits and Data Sources

- **Primary ATAC-seq series:**
  [`GSE339049`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE339049)
  (Velthuijs, Röring, Groh, Mhlanga Lab, Radboud University, Nijmegen,
  Netherlands; public 2026-07-22; `BioProject PRJNA1496874`; N = 48 fresh-blood
  monocyte ATAC-seq libraries: 18 Severe Long COVID, 13 Mild Long COVID, 17
  Nonsymptomatic recovered controls). Protocol text states: "Ficoll PBMC
  isolation followed by MACS pan-monocyte isolation kit on fresh blood."
- **Companion single-cell series:**
  [`GSE335593`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335593)
  (public 2026-10-01; N = 11 STAMP-CosMx PBMC libraries: 6 Severe vs 5
  Non-Severe [Mild and Nonsymptomatic]).
- **Auto-downloaded inputs (~26 s cold):** `GSE339049` sample metadata,
  `GSE339049_Counts.tsv.gz` (10.5 MB, 141,471 autosomal peaks by 48 samples; 0
  chrX and 0 chrY peaks), `GSE335593` sample metadata, UCSC `hg38`
  `cpgIslandExt.txt.gz`, and UCSC RepeatMasker snRNA (`U1/U2/U4/U5`, streamed on
  the fly). Zero raw accession IDs, sample IDs, or small-group BMI/recovery
  ranges are printed.

## 2. Sequential Numbering and Technical Similarity Checks

- **Group separation by running sample integer:** All 18 Severe libraries carry
  integers 43–63 (median 52.0), whereas all 30 Mild (6–39, median 21.0) and
  Nonsymptomatic (7–41, median 19.0) libraries sit below 42 (AUC = 1.000;
  Mann-Whitney p = 9.51e-9 normal approximation, exact p = 2.74e-13). Mild and
  Nonsymptomatic are interleaved (MWU p = 0.645). The two blocks (30 samples in
  1–42, 18 in 43–63) fit group-wise enrollment of roughly 20–21 per group.
- **Within-group adjacent-number similarity:** Adjacent-number libraries are
  more alike than random permutations inside every group separately: squared
  distance ratios are 0.876 in Severe (p = 0.0005), 0.829 in Mild (p = 0.0005),
  and 0.928 in Nonsymptomatic (p = 0.0025). Adjusting for library depth,
  CpG-island read share, and enrichment slope attenuates those ratios to
  0.960–0.967 (p = 0.034–0.169).
- **Search-corrected PC correlations (3 PCs x 3 groups):** 3 of 9 within-group
  PC correlations reach p < 0.05 versus 0.46 expected (perm p = 0.0165). The
  single largest correlation (rho = -0.714, unadjusted p = 0.0061) has
  search-corrected p = 0.0565 (~0.065 at 5,000 permutations).
- **Counter-evidence against a simple processing shift for Severe:** Mean
  library depth does not differ across groups (MWU p >= 0.207), and Severe
  libraries are no closer to late-numbered than early-numbered non-severe
  libraries (two-sided perm p = 0.311).
- **Deposited covariates and companion `GSE335593`:** `GSE339049` deposits only
  3 fields (`cell type`, `donor group`, `tissue`) and 0 clinical, demographic,
  batch, date, or QC variables. In companion `GSE335593` (6 Severe vs 5
  Non-Severe), sample IDs do not overlap (exact MWU p = 0.0043) and body-mass
  index does not overlap (exact MWU p = 0.0043, normal approx p = 0.0080; days
  recovered exact p = 0.0823).

## 3. Severity Gradient and Threshold-Effect Decomposition

Across 85,096 high-signal autosomal peaks (CPM >= 2 in >= 50% of samples),
pairwise `limma-eBayes` yields:
- Severe vs Nonsymptomatic: 4,029 BH-FDR < 0.05 peaks (3,811 library-size
  adjusted).
- Severe vs Mild: 10 BH-FDR < 0.05 peaks (all 10 lower in Severe).
- Mild vs Nonsymptomatic: 0 BH-FDR < 0.05 peaks (min q = 0.329).

Removing sampling noise gives typical root-mean-square (RMS) log2 differences of
0.138 (Severe vs NS), 0.063 (Severe vs Mild), and 0.053 (Mild vs NS). Projecting
Mild onto the NS (0) to Severe (1) axis places Mild at 0.47 ± 0.18. Testing a
pure severe-only batch model (Mild = NS, position 0) yields one-sided p = 0.0085
(0.0100 after quantile normalization, 0.0025 after adjusting for depth, CpG
share, and enrichment slope; ~0.016 across permutation seeds). Mild = Severe
(position 1) also fits poorly (p = 0.0100). A halved effect with n = 13 Mild
samples naturally lowers FDR counts from thousands to single digits (0–1 in a
reference draw, ~2–20 across shrinkage and noise models). A batch component on
top of a true severity gradient remains possible and cannot be separated from
counts alone.

## 4. U1/U2/U5 Small Nuclear RNA Overlap and Peak-Filter Sensitivity

- **snRNA concentration (post-hoc lead):** Among 85,096 tested peaks, 31 overlap
  U1/U2/U4/U5 RepeatMasker snRNA annotations. Eight of the 10 Severe-vs-Mild
  hits overlap U1, U2, or U5 snRNA sequences, including all 6 of 6 hits in
  `chr1:143–150 Mb` at U1 (while 0 of 151 non-snRNA peaks in that interval hit).
  The top 3 Severe-vs-Nonsymptomatic peaks also overlap these snRNA loci.
- **Outlier and step-function checks:** Dropping the 4 most extreme samples per
  group leaves the Severe-minus-Mild mean shift at -0.69 (from -0.84). Averaging
  the snRNA hits separates Severe from Non-Severe completely (AUC = 1.0000)
  while Mild matches Nonsymptomatic (MWU p = 0.770). Read-length, alignment, and
  run metadata are needed to distinguish technical handling from biology.
- **Fixed-count peak inclusion filter:** The stated filter (>= 0.3 CPM in > 15
  samples of a single group) cannot be met by Mild (n = 13) alone (137,553
  Severe, 129,485 NS, 0 Mild). However, only 170 of 85,096 high-signal tested
  peaks (142 Severe-only, 28 NS-only) entered through one group alone, and
  omitting Mild-only open peaks would under-count rather than inflate peaks
  lower in Severe than Mild.

## 5. Complete Live Verification Summary

| Audit Check (`GSE339049` N = 48 + `GSE335593` N = 11) | Observed Result |
|---|---|
| `GSE339049` sequential numbers (18 Severe vs 30 Mild+NS) | 43–63 vs 6–41 (AUC = 1.000, MWU p = 9.51e-9 / exact 2.74e-13; Mild vs NS p = 0.645) |
| Companion `GSE335593` (6 Severe vs 5 Non-Severe) | Non-overlapping IDs (exact p = 0.0043); non-overlapping BMI (exact p = 0.0043); days recovered exact p = 0.0823 |
| Deposited covariates, sex chromosomes, filter | 3 fields; 0 chrX/Y peaks; 170/85,096 high-signal peaks via one group alone |
| Within-group adjacent-number technical similarity | Raw 0.876 / 0.829 / 0.928 (p = 0.0005–0.0025); depth+CpG+slope adj 0.960–0.967 (p = 0.034–0.169); early vs late NS to Severe p = 0.311 |
| Search-corrected PC correlations (3 PCs x 3 groups) | Strongest rho = -0.714 (unadj p = 0.0061, search-corr p = 0.0565); 3/9 < 0.05 vs 0.46 expected (perm p = 0.0165) |
| Pairwise `limma-eBayes` (85,096 peaks) | Severe vs NS: 4,029 (3,811 lib-adj); Severe vs Mild: 10; Mild vs NS: 0 (min q = 0.329) |
| Noise-corrected RMS & Mild position (0=NS, 1=Severe) | RMS S-N = 0.138, S-M = 0.063, M-N = 0.053; Mild = 0.47 ± 0.18 (M=N 1-sided p = 0.0085; 0.0025–0.0100 norm/adj; M=S p = 0.0100) |
| U1/U2/U4/U5 snRNA overlap of Severe vs Mild hits | 8/10 hits at U1/U2/U5 (31/85,096 tested); 6/6 chr1 at U1, 0/151 non-snRNA; 3/3 top S-N; mean AUC = 1.000, M vs NS p = 0.770, trimmed S-M = -0.69 |
