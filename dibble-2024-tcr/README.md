# Dibble et al. (2024) Public TCR Sequencing (`PRJNA940635`) Forensic Audit

> **Research use only — not clinical advice.** This audit evaluates technical, statistical, and reproducibility properties of published sequencing datasets; it does not diagnose, treat, or provide medical guidance for any individual.

Standalone public forensic audit of the UK ME/CFS Biobank T-cell receptor hybrid-capture dataset (Dibble et al., *BMC Research Notes* 2024, "Comparison of T-cell receptor diversity of people with myalgic encephalomyelitis versus controls", DOI [`10.1186/s13104-023-06616-4`](https://doi.org/10.1186/s13104-023-06616-4); NCBI BioProject / ENA [`PRJNA940635`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA940635), `302` passing sorted CD8/CD4 gDNA libraries from `159` women, `1.48B` total read pairs).

> **Honest Scope Note:** Carry-over contamination in `PRJNA940635` is **balanced across diagnostic groups** (`ME/CFS vs not ME/CFS` Mann-Whitney `p = 0.46` in CD8, `p = 0.73` in CD4; 4-group Kruskal-Wallis `p = 0.63` in CD8, `p = 0.080` in CD4). Accordingly, **Dibble et al.'s published repertoire-diversity null is NOT biased by this artifact** (it is only noisier; molecule-level scrubbed clonality and richness remain null, e.g. CD8 top TRB clone median `6.26%` vs `6.94%`, `p = 0.76`). However, **any naive downstream search for shared/public ME/CFS clonotypes on the raw deposited reads produces severe false positives** (`96.2%` of `≥10`-person beta sequences occur on foreign Ion-format product fragments; in blind synthetic-label calibrations tied to foreign-DNA share, `~57%` of naive read-level scans reach `FWER p < 0.05`). After fragment- and molecule-level scrubbing, no primary shared-clonotype or convergence-group scan approaches significance (`min FWER p = 0.27`–`0.28`).

## Key Findings

1. **Direct live ENA FASTQ signature (zero downloads, ~15 s):** Streaming the first `50,000` paired reads directly over HTTPS gzip from ENA `ftp.sra.ebi.ac.uk` across three sentinel public runs from `PRJNA940635` reveals chimeric foreign library-pool molecules beginning with this study's `6-nt UMI + ATAG` immediately followed at 0-based position `10` by full-length **Ion Torrent sequencing adapters (A and P1)**, an 8-nt inner barcode linker, and frequently a **second nested `6-nt UMI + ATAG`** before receptor sequence:
   - **Two heavily affected runs (`87–89%` Ion adapter share):** `89.0%` (`62.0%` both A + P1, `14.2%` A only, `12.8%` P1 only, `11.0%` none; `40.7%` nested inner `6-nt UMI + ATAG`) and `86.5%` (`65.5%` both, `11.0%` A only, `10.0%` P1 only, `13.5%` none; `40.9%` nested inner `6-nt UMI + ATAG`), carrying the **exact same top five 8-nt linkers in identical proportions** (`GGTGATAC` 33%, `ACCAGCTC` 13%, `GGTGCGAG` 11%, `ACCAGATA` 7%, `TTCAGCTC` 4%) — diagnostic of shared carry-over from finished Ion-format library pools re-ligated with this study's adapters.
   - **One clean comparison run from the same BioProject (`1.3%`):** `1.3%` Ion adapter (`98.7%` none), `0.0%` nested inner tag.

2. **Full 302-library contamination & artifact census (`--data-dir`):** Across `133,022,636` receptor junction read pairs in all `302` passing libraries:
   - **Ion-format carry-over product:** **`10.88%`** (`14,477,289`) of all receptor junction read pairs; per-library median **`2.20%`** (CD8 `4.49%`, CD4 `1.34%`; 10th–90th pct `0.26%–29.16%`), **`73/302`** libraries `>10%` (`60` CD8, `13` CD4), **`13/154`** CD8 libraries `>50%` (`0/148` CD4), maximum **`94.34%`**.
   - **Whole-fragment cross-library recurrence & PCR recombination:** **`19.04%`** of molecules sit on DNA fragments whose exact 20-nt ends also appear in another library; post-pooling PCR recombination generates **`12.41%`** excess fragments across all private molecules (**`12.99%`** among V-identified molecules; `1.1493` fragments/molecule); median PCR duplication is **`87.3`** read pairs per private molecule.
   - **Public-clonotype distortion & foreign origin:** **`96.2%`** (`51/53`) of `≥10`-person TRB nucleotide sequences (and `79.3%` for TRA) also appear on Ion-format product fragments, versus only `2.5%` of 1-person TRB sequences. Classifying product read pairs by ordinary private-molecule ownership (`strict_d`) shows **`1.14%`** come from the library's own participant vs **`14.31%`** owned by another participant (`44.66%` shared with no single owner, `39.90%` product-only; median `8` other donor participants per library, 90th pct `57`).

3. **Post-scrub group balance, clonality, and shared-clonotype null (`--data-dir --roster`):**
   - **Balanced contamination:** `product_pair_share` does not differ between ME/CFS and controls (CD8 `MW p = 0.4599`, 4-group `KW p = 0.6330`; CD4 `MW p = 0.7342`, `KW p = 0.0795`).
   - **Null post-scrub clonality & MAIT share (depth-sextile × age-band permutations):** CD8 top TRB clone **`6.26%` vs `6.94%`** (`MW p = 0.7072`, `perm p = 0.7626`), Simpson **`0.86%` vs `1.05%`** (`p = 0.7236`), rarefied richness **`82.28` vs `82.11`** (`p = 0.8016`), MAIT share **`7.64%` vs `6.04%`** (`p = 0.2574`); CD4 metrics are likewise null (`p = 0.11`–`0.58`).
   - **Null primary shared-clonotype / convergence-group scan (TRB, `≥5` persons, `2,000` stratified permutations):** Across all 5 non-empty primary scans (T1 clonotypes and T2 1-mismatch convergence groups in CD8, CD4, and CD8+CD4), minimum family-wise `p` is **`0.2789`** (`0.274` in the full multi-contrast pipeline; best feature `TRBV20|CSARDL.SSYNEQFF`, `6/76` vs `0/77`).

## Usage

```bash
# Default fast live ENA stream check (~15 s, zero downloads, zero fastq-dump; anonymized run labels):
OMP_NUM_THREADS=1 python reproduce.py

# Optional: inspect custom public PRJNA940635 runs or read depth:
OMP_NUM_THREADS=1 python reproduce.py --runs <SRR_ID_1> <SRR_ID_2> --max-pairs 100000

# Full 302-library audit from pre-extracted fragment/molecule tables:
OMP_NUM_THREADS=1 python reproduce.py --data-dir /path/to/extracted_tcr --roster /path/to/roster.tsv
```

All outputs are computed live from public ENA FASTQ streams or supplied fragment/molecule tables with zero hardcoded fallback results and zero participant or sequencing-run identifiers printed.
