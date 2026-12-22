# Dibble et al. (2024) — Public TCR Sequencing (`PRJNA940635`) Carry-Over Audit

Paper: Dibble et al., *BMC Research Notes* (2024), DOI
[`10.1186/s13104-023-06616-4`](https://doi.org/10.1186/s13104-023-06616-4).
Public deposit: NCBI BioProject / ENA
[`PRJNA940635`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA940635) (UK
ME/CFS Biobank; 302 sorted CD8/CD4 libraries from 159 women, 1.48B read pairs).
Research use only; not medical advice.

## Summary

Dibble et al. sequenced T-cell receptors (surface proteins immune cells use to
recognize targets) in two types of sorted immune T-cells (CD8 and CD4) from 159
women in the UK ME/CFS Biobank and found no difference in immune-repertoire
diversity between patients and controls. Inspecting public raw sequencing reads
reveals carry-over contamination from finished Ion Torrent sequencing libraries
making up 10.88% of all 133 million receptor read pairs (and over 50% in 13 of
154 CD8 libraries). Because this carry-over is balanced across patient and
control groups (p = 0.46 in CD8, p = 0.73 in CD4), Dibble et al.'s published
diversity null is not biased and stays null after scrubbing. However, naive
secondary scans of raw deposited reads for shared ("public") ME/CFS T-cell
receptors suffer high false positives; once cleaned at the molecule level, no
shared-clonotype or convergence scan approaches significance.

## Main findings

Streaming the first 50,000 paired reads live from ENA across three public runs
from `PRJNA940635` (zero local downloads, anonymized labels) detects chimeric
foreign library molecules starting with this study's 6-base tag plus `ATAG`,
followed immediately at position 10 by full-length Ion Torrent A and P1
adapters, an 8-base inner barcode linker, and often a second nested tag. Two
affected runs carry 89.0% and 86.5% Ion adapter reads with the exact same top
five inner linkers in identical proportions (`GGTGATAC` 33%, `ACCAGCTC` 13%,
`GGTGCGAG` 11%, `ACCAGATA` 7%, `TTCAGCTC` 4%), versus 1.3% in a clean run from
the same BioProject — diagnostic of carry-over from finished Ion-format library
pools re-ligated with this study's adapters.

Across all 133,022,636 receptor junction read pairs in the 302 libraries,
Ion-format carry-over makes up 10.88% (14,477,289 pairs; median 2.20%, CD8
4.49%, CD4 1.34%), with 73 libraries above 10% and 13 of 154 CD8 libraries
above 50% (max 94.34%). In addition, 19.04% of molecules sit on DNA fragments
whose exact 20-base ends recur in another library, and post-pooling PCR
recombination adds 12.41% excess fragments.

Carry-over heavily distorts public-clonotype searches: 96.2% (51 of 53) of beta
receptor sequences seen in 10 or more people (and 79.3% for alpha) appear on
foreign Ion-format fragments, versus 2.5% of 1-person beta sequences. By
private molecule ownership, 14.31% of product pairs belong to another
participant versus 1.14% from the library's own participant (median 8 other
donors per library). Carry-over does not differ by diagnosis (CD8 p = 0.46,
CD4 p = 0.73); after scrubbing, clonality, richness, and MAIT share stay null
(CD8 top clone 6.26% vs 6.94%, p = 0.76), and all five primary shared-clonotype
scans are null (min family-wise p = 0.279).

| Audit Metric (`PRJNA940635`, 302 Libraries, 159 Women) | Observed Result |
|---|---|
| Live ENA FASTQ check (2 affected vs 1 clean run) | 89.0% & 86.5% Ion adapter (same top 5 linkers) vs 1.3% |
| Total Ion carry-over across 133.0M pairs | 10.88% (14.48M pairs); 73/302 > 10%; 13/154 CD8 > 50% |
| Shared >= 10-person TRB on foreign product | 96.2% (51/53) vs 2.5% for 1-person TRB |
| Group balance of carry-over (ME/CFS vs controls) | Balanced: CD8 p = 0.46 (4-grp 0.63); CD4 p = 0.73 |
| Post-scrub CD8 diversity (ME/CFS vs controls) | Top clone 6.26% vs 6.94% (p = 0.76); richness p = 0.80 |
| Post-scrub shared-clonotype / convergence scans | Null across 5 primary scans (min FWER p = 0.279) |

## What holds up and limits

Dibble et al.'s published diversity null holds up cleanly after scrubbing
because contamination is group-balanced. The warning is for secondary re-users:
in synthetic-label calibrations tied to foreign-DNA share, ~57% of naive
read-level scans reach false FWER p < 0.05. Default mode streams three sentinel
runs over HTTPS; reproducing the full 302-library census requires local
pre-extracted fragment tables and the cohort roster.

## Questions for the authors

1. Could a technical note be added to `PRJNA940635` advising re-users to filter
   Ion-format adapter carry-over before searching for shared clonotypes?
2. Were Ion Torrent libraries handled in the same pre-capture workspace prior
   to adapter ligation for this panel?

## Reproduce

Default mode streams public ENA FASTQ headers live in ~15 s with zero local
downloads and zero participant or sequencing-run IDs printed. Full adapter
breakdowns and post-scrub diversity tables are in [DETAILS.md](DETAILS.md).

```bash
# Default fast live ENA stream check (~15 s, zero downloads, anonymized run labels):
OMP_NUM_THREADS=1 python reproduce.py

# Optional: inspect custom public PRJNA940635 runs or read depth:
OMP_NUM_THREADS=1 python reproduce.py --runs <RUN_ID_1> <RUN_ID_2> --max-pairs 100000

# Full 302-library audit from pre-extracted fragment/molecule tables:
OMP_NUM_THREADS=1 python reproduce.py --data-dir /path/to/extracted_tcr --roster /path/to/roster.tsv
```
