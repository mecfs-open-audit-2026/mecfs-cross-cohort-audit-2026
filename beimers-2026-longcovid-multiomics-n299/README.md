# Beimers et al. (2026): Long COVID Multi-Omics and Sequencing-Batch Audit

Paper: Beimers, Balnis, Coon, Jaitovich et al., *Scientific Reports* (Oct 21, 2026),
[DOI 10.1038/s41598-026-77064-w](https://doi.org/10.1038/s41598-026-77064-w).
Public data and code: MassIVE
[`MSV000098368`](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000098368)
(`Long_Covid_Study_DB.sqlite`), NCBI GEO
[`GSE295721`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295721) /
[`PRJNA1256254`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1256254) (300 RNA
runs), and
[`wbeimers/2024_JaitovichLongCOVID_R_Analysis`](https://github.com/wbeimers/2024_JaitovichLongCOVID_R_Analysis).
Research use only; not clinical advice.

**Verdict:** **Confounded** (leukocyte RNA-seq and classifier) — every primary patient RNA sample ran in one sequencing batch and controls in another, and its stored weights sort held-out follow-ups by batch (area under the receiver operating characteristic curve, AUROC, 0.97); mass-spectrometry proteomics and lipidomics plates were properly randomized and are not explained by the RNA batch.

## Summary

Beimers et al. profiled blood proteins, lipids, and white-blood-cell RNA in a Long
COVID cohort (155 primary PASC patients vs 44 controls), reporting 911 altered
proteins, 40 altered lipids, 1,718 altered transcripts, and a 9-feature classifier.
Reading raw Illumina headers from all 300 public RNA files shows that every primary
patient blood sample was processed and sequenced in one lab batch (Run 125) and
every comparison sample in a different batch (Run 129, p = 1.14e-44). The published
classifier gets 93.0% of its separation from four RNA features and sorts follow-up
patients by which sequencing batch they landed in (discrimination score 0.970 on 35 truly held-out
follow-ups). By contrast, plasma proteomics and lipidomics plates were properly
randomized across groups, and moderate single-site proteomics signals (`FCN3`,
`C4B`, `NOTCH3`, `NRP1`) are not explained by the RNA batch — though both waves
share the same 44 comparison people (12% of all proteins pass the same two-wave
filter, so this is not an independent replication) and multi-site validation is
still needed.

## Main findings

Every primary Long COVID RNA sample (150 of 150 in `analysis_group_7`) sits on
processing batch Run 125 (`227Y3NLT4`, from an `LH`-prefixed sequencer while GEO
lists NovaSeq 6000) and all 44 controls sit on Run 129 (`22C2T3LT4`). Follow-up
draws from the same patients confirm the batch effect directly: cross-batch
follow-ups (n = 31) undo 68% of the 1,718-gene Long COVID gap, whereas same-batch
follow-ups (n = 15) do not (-29%, p = 0.0002). This jump persists across both tube
lots and after SF-36 adjustment, while 0 of 6,972 plasma proteins change across the
same split (vs 5,257 transcripts). Inside Run 129 alone, the five named genes
(`HBE1`, `RNR1`, `POTEE`, `POTEI`, `POTEJ`) show no difference, though roughly a
fifth (0.21) of the broader transcript shift remains.

| Audit check | Finding from public files | Context |
|---|---|---|
| Leukocyte RNA-seq batch | 150/150 PASC Run 125 vs 44/44 ctrl Run 129 (p = 1.14e-44) | Cross-batch follow-ups undo 0.68 vs -0.29 (p = 0.0002) |
| Classifier (`formula_id = 52`) | Sorts 35 held-out `PASC_fu` by batch at AUROC 0.970 (0.947 all 45) | 93.0% of gap from 4 RNAs; published recipe 0.586 w/o RNA |
| `#1 HBE1` & `#2 RNR1` | `HBE1` omitted (2 vs 8–10 reads); `RNR1` is `MT-RNR1` (Gene 4549) | Text describes nuclear 45S `RNR1` (Gene 6052), not chrM |
| Plasma lipids (40 hits) | 0/1,729 at 5% within-lipid false-discovery rate (FDR; min q = 0.072); 4 at 10%, 29 at 20% | Removing RNA still leaves 40 pooled; lipid FDR ~14%–23% |
| DIA proteomics (10 plates) | Plates balanced (P = 1.000); re-tuned nested-CV AUROC 0.889 | `FCN3`/`C4B`/`NOTCH3`/`NRP1` pass both waves vs same 44 controls (12% of all proteins pass; not an independent replication; disjoint 36%–68%) |

Two further details appear in the R code and tables. First, the authors corrected
p-values jointly across all 24,868 features; removing RNA still leaves 40 lipids
when pooled with proteins, so pooled false-discovery rate (FDR) is valid for the combined list, though
within lipidomics alone none passes 5% (min q = 0.072; 4 at 10%, 29 at 20%,
lipid-specific FDR ~14%–23%), and the unsaturation prose contrasts with Figure 2H
(-0.068 vs +0.115, p = 1.25e-8). Second, while Methods mention `edgeR`/`limma-voom`
and GEO mentions `DESeq2`, the code runs `lm()` on raw `log2(Counts)`, and RNA
totals vary across paper (221), SQLite (269), and GEO (300).

## What holds up and limits

In fairness to the authors, the paper frames the classifier as exploratory, notes
twice that external validation is needed, discloses the 0.76 base rate and
post-infection timing gap, and properly randomized both mass-spectrometry assays (P
= 1.000 proteomics, P = 0.997 lipidomics). They also excluded 32 post-June-2023
tube-lot outliers (`Figure S1`), keeping platelet and hemolysis scores balanced.
Without RNA, re-tuned nested cross-validation reaches AUROC 0.889 (about 0.85 to
0.96) on proteomics alone, 0.830 (about 0.57 to 0.89) in calendar overlap, and
0.854 on proteins, lipids, and demographics, confirming a single-site proteomics
signal outside the RNA batch that still requires multi-center validation.

## Questions for the authors

1. Because all 150 primary PASC RNA samples sit on Run 125 and all 44 controls on
   Run 129, and `formula_id = 52` separates 35 held-out follow-ups by batch (AUROC
   0.970), could the authors share RNA processing-batch metadata under controlled
   access and benchmark a non-RNA model?
2. Can the Discussion clarify that counted `RNR1` (`NCBI Gene 4549`) is
   mitochondrial 12S rRNA (`MT-RNR1`) rather than nuclear 45S `RNR1` (`NCBI Gene
   6052`), and document `#1 HBE1`'s trace reads?
3. Could the lipidomics text note the pooled cross-assay FDR (0 at 5%, 4 at 10%, 29
   at 20% within lipids) and align the unsaturation text with Figure 2H?
4. Can the Methods (`edgeR/voom` vs `lm()`), GEO (`NovaSeq 6000`/`DESeq2`), Figure 4
   cohort splits, and RNA sample counts (221 vs 269 vs 300) be reconciled?

## Reproduce

Runtime is about 5–12 minutes cold (streams the 1.65 GB MassIVE SQLite file and 300
SRA headers via `vdb-dump`, or pass `--db-path` / `--flowcell-tsv`). Full per-gene
tables, nested-CV models, proteomics wave checks, and the full disclosure table are
in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py
# Optional flags: --db-path /path/to/Long_Covid_Study_DB.sqlite  --cache-dir /path/to/cache
```
