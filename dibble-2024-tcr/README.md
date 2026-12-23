# Dibble et al. (2024) — Public TCR Sequencing (`PRJNA940635`) Carry-Over Audit

Paper: Dibble et al., *BMC Research Notes* (2024), DOI
[`10.1186/s13104-023-06616-4`](https://doi.org/10.1186/s13104-023-06616-4).
Public deposit: NCBI BioProject / ENA
[`PRJNA940635`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA940635) (UK
ME/CFS Biobank; 302 sorted CD8/CD4 libraries from 159 women, 1.48B read pairs).
Research use only; not medical advice.

**Verdict:** **Main result holds** (data-reuse caution) — no evidence that carry-over differs by diagnosis, and other diversity measures after cleaning also show no difference (the paper's own analysis was not rerun); 10.9% of public reads carry Ion Torrent adapter sequences, serving primarily as a caution for secondary shared-clonotype scans.

## Summary

Dibble et al. sequenced T-cell receptors in sorted CD8 and CD4 immune cells from
159 women in the UK ME/CFS Biobank and reported no difference in repertoire
diversity between patients and controls; the paper notes removing five
cross-contaminated CD8 libraries, but does not mention Ion Torrent material.
Inspecting the deposited raw reads reveals foreign Ion Torrent adapter
sequences in 10.88% of all 133 million receptor read pairs (and over 50% in 13
of 154 CD8 libraries). We found no evidence that this carry-over differs by
diagnosis, though differences below roughly two-fold cannot be excluded. Other
diversity measures, after cleaning, also show no difference (we did not rerun
the paper's four-group Rényi-entropy or P-SVM classifier). This is mainly a
warning for secondary re-users: naive read-level scans for shared T-cell
receptors could produce false positives if contamination correlated with labels,
whereas cleaned molecule-level scans show no shared-clonotype signal.

## Main findings

Streaming paired reads live from ENA across `PRJNA940635` detects chimeric
molecules starting with this study's 6-base tag plus `ATAG`, followed at
position 10 in about 82% of adapter hits by full-length Ion Torrent A and P1
adapters, a barcode linker mostly 7 to 9 bases long, and a nested inner tag (seen in roughly 70% of full adapter A reads across both
affected and clean runs once 4–15 base linkers are allowed; in 94% of nested
tags, the four letters before the tag are one of the ten library IDs in
Additional file 4, matching the library's own ID no more often than chance at
8.7% vs 10.0%). Two heavily affected runs carry 89.0% and
86.5% Ion adapter reads with the same top five 8-base prefixes (`GGTGATAC` 33%,
`ACCAGCTC` 13%, `GGTGCGAG` 11%, `ACCAGATA` 7%, `TTCAGCTC` 4%), versus 1.3% in a
low-carry-over run. This structure is best explained by carry-over of finished
Ion-format libraries built with the same barcode scheme; when it entered, and
from whose samples, is unknown.

Across all 133,022,636 receptor junction read pairs in the 302 libraries,
Ion-format carry-over makes up 10.88% (14,477,289 pairs; median 2.20%, CD8
4.49%, CD4 1.34%), with 73 libraries above 10% and 13 of 154 CD8 libraries
above 50% (some above 90%). In addition, 19.04% of molecules sit on fragments whose
exact 20-base ends recur in another library, and post-pooling PCR recombination
adds 12.41% excess fragments.

Carry-over intersects heavily with widely shared sequences: 51 of 53 beta
sequences seen in 10 or more people (96.2%, and 79.3% for alpha) also occur on
Ion-format carry-over fragments (versus 2.5% of 1-person beta sequences), though
in raw reads only about half of their read pairs carry the adapter. By private
molecule ownership, 14.31% of product pairs match another participant and 1.14%
match the library's own participant, while 84.6% have no assigned owner (44.66%
no single owner, 39.90% product-only), so the material as a whole cannot be
described as other participants'. No ME/CFS-vs-control difference in carry-over
was detected (CD8 ratio 1.26, 95% CI 0.71–2.31, p = 0.46; CD4 ratio 0.93, 95%
CI 0.55–1.55, p = 0.73; four-group CD8 p = 0.63, CD4 p = 0.080), and post-scrub
clonality, richness, MAIT share, and all five primary shared-clonotype scans
show no difference (min family-wise p = 0.279).

| Audit Metric (`PRJNA940635`, 302 Libraries, 159 Women) | Observed Result |
|---|---|
| Live ENA FASTQ check (2 affected vs 1 clean run) | 89.0% & 86.5% Ion adapter (same top 5 prefixes) vs 1.3%; ~70% nested tags (4–15 nt linker) |
| Total Ion carry-over across 133.0M pairs | 10.88% (14.48M pairs); 73/302 > 10%; 13/154 CD8 > 50% |
| Shared >= 10-person TRB also on carry-over | 51 of 53 beta sequences (96.2%) also occur on carry-over fragments |
| Carry-over ownership breakdown | 14.31% other participant, 1.14% own, 84.6% no assigned owner (44.66% shared, 39.90% product-only) |
| Carry-over by diagnosis (ME/CFS vs controls) | No difference detected: CD8 1.26x (0.71–2.31, p = 0.46, 4-grp 0.63); CD4 0.93x (0.55–1.55, p = 0.73, 4-grp 0.080) |
| Post-scrub CD8 diversity & shared-clonotype scans | Top clone 6.26% vs 6.94% (p = 0.76); richness p = 0.80; 5 primary scans min FWER p = 0.279 |

## What holds up and limits

The authors transparently reported removing five cross-contaminated CD8
libraries. We found no evidence that Ion-format carry-over differs between
ME/CFS and controls, though all 302 libraries have 80% power only for roughly
2- to 2.5-fold differences (in CD4 four-group comparisons, severe ME vs healthy
was ratio 0.46 [0.22–0.96], unadjusted p = 0.038). We did not rerun the paper's
original Rényi-entropy or P-SVM classifier. In synthetic benchmarks, if
diagnosis were tied to carry-over share, 57% of naive read-level scans would be
falsely positive; with unrelated random labels the rate is 2.8% (~3%). This is
a caution for secondary re-users rather than a critique of the paper, which ran
no shared-clonotype scan. Default mode streams randomly sampled public runs over
HTTPS; the full 302-library census requires local pre-extracted tables and the
cohort roster.

## Questions for the authors

1. Could a technical note be added to `PRJNA940635` advising re-users to filter
   Ion-format adapter carry-over before searching for shared clonotypes?
2. Were Ion Torrent libraries handled in the same pre-capture workspace prior
   to adapter ligation for this panel?

## Reproduce

Default mode streams public ENA FASTQ reads live for three randomly sampled
runs in ~15 s with zero local downloads and zero participant, run-accession, or
raw read-sequence output. Full breakdowns are in [DETAILS.md](DETAILS.md).

```bash
# Default fast live ENA stream check (~15 s, random public runs, zero downloads):
OMP_NUM_THREADS=1 python dibble-2024-tcr/reproduce.py

# Optional: inspect specific public PRJNA940635 runs or read depth:
OMP_NUM_THREADS=1 python dibble-2024-tcr/reproduce.py --runs <RUN_ID_1> <RUN_ID_2> --max-pairs 100000

# Full 302-library audit from pre-extracted fragment/molecule tables:
OMP_NUM_THREADS=1 python dibble-2024-tcr/reproduce.py --data-dir /path/to/extracted_tcr --roster /path/to/roster.tsv
```
