# Fineschi, Klar, Bergquist, Dahl et al. (2025): Uppsala 28-Month PBMC RNA-Seq Audit

Paper: Fineschi, Klar, Lopez Egido, Schuster, Bergquist, Kaden & Dahl, *Frontiers in Immunology* (May 2025),
[DOI 10.3389/fimmu.2025.1589589](https://doi.org/10.3389/fimmu.2025.1589589)
(`PMC12162955`, PMID `40519915`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2025),
[DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492)
(`salmon.merged.gene_counts.tsv`, `SamplesPC.txt`; 60 post-COVID patients vs 50 controls at median 28 months; TruSeq Stranded mRNA poly-A libraries).
Research use only; not clinical advice.

**Verdict:** Main claim affected — the RNA-seq signal behind the reported `JAK/STAT` and shortness-of-breath gene lists is driven primarily by non-polyadenylated small-RNA and 5.8S ribosomal-RNA leakage in a poly-A library alongside sequential blood-tube carryover across two separate recruitment sites; a modest drop in nuclear mitochondrial respiration genes holds across every adjustment, with a +2.2 kg/m² body-mass-index gap remaining open.

## Summary

Fineschi et al. sequenced white blood cells from 60 Swedish post-COVID patients recruited at the Uppsala outpatient clinic and 50 matched controls recruited at the Östhammar primary care center, reporting 463 altered genes, a 6-gene `JAK/STAT` inflammatory pathway highlighted as a therapeutic target, and 13 genes linked to shortness of breath. Re-analyzing the public raw counts reveals that although the sequencing kit selects only poly-A-tailed messenger RNA, 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs and five copies of 5.8S ribosomal RNA, and every single upregulated gene in published Table 2 belongs either to that non-poly-A leakage or to red-cell and neutrophil carryover from blood-separation tubes. Both technical signals drift steeply across sequential sample numbers, pulling all 13 reported shortness-of-breath genes downward with sample order. Adjusting for pure 5.8S ribosomal RNA or non-poly-A leakage alone cuts total gene hits by 72% to 82% and removes all 6 `JAK/STAT` genes from 5% false-discovery significance, whereas a modest drop in nuclear mitochondrial energy genes persists across every check.

## Main findings

The Methods disclose that patients and controls were drawn at two separate sites (the Uppsala post-COVID clinic vs the Östhammar primary care center) and prepared with Illumina's TruSeq Stranded mRNA kit, which captures poly-A-tailed transcripts. Yet on the Ensembl gene matrix (16,998 expressed genes, 380 unadjusted `edgeR` hits), 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs (`SNORD13`, `SNORA48`, `SNORA54`, `SNORA8`, `SNORA73A/B`, `RMRP`, `SCARNA7`, `SNORD89`, `RNY1`, `RNY3`, `RNU4-2`, `SNORD15B`, `RN7SK`) plus five paralogs of 5.8S ribosomal RNA (`RNA5-8S5`, each 3.4- to 3.6-fold higher in patients, FDR = 5.3e-6 to 2.4e-5). Every single one of the 11 upregulated genes listed in published Table 2 is either non-polyadenylated (7 small RNAs plus replication-dependent histone `HIST1H1E`) or red-cell/neutrophil carryover (`HBA2`, `LTF`, `TCN1`, `ANXA3`) from Vacutainer CPT blood-separation tubes.

These technical signatures drift systematically along sample numbering inside each group alone. Within controls, 5.8S ribosomal RNA falls steeply with sample number (rank correlation -0.614, p = 2.2e-6; 60-gene non-poly-A composite -0.558, p = 2.5e-5), and gene correlations with 5.8S RNA inside healthy controls alone predict the whole-transcriptome patient-versus-control shift (rank correlation +0.492). Inside patients, red-cell globin (-0.622, p = 1.1e-7) and neutrophil granule genes (-0.574, p = 1.6e-6) drop sharply across sample numbers while reported shortness of breath (`Dyspnoea`) also tracks earlier patient sample numbers (-0.291, p = 0.024). As a result, all 13 of 13 published shortness-of-breath genes plunge with sample order (rank correlations -0.460 to -0.681, p = 2.2e-4 to 2.1e-9), and adjusting for sample order alone removes the association for all three hemoglobin genes (`HBA2` p = 0.187, `HBA1` p = 0.100, `HBB` p = 0.083). Meanwhile, immediate-early bench-handling stress genes (`FOS`, `JUN`, `EGR1`, `DUSP1`) sit +0.60 SD higher in controls (p = 0.0015).

| Model (60 patients vs 50 controls, 16,951 unique symbols) | `edgeR` QL FDR < 0.05 | `limma-voom` FDR < 0.05 | `JAK/STAT` genes at 5% FDR | 6-gene `JAK6` composite (SD, p) | 94-gene nuclear OXPHOS (SD, p) |
|---|---:|---:|---|---:|---:|
| Unadjusted (`~ Condition`) | 369 *(ID: 380)* | 190 *(ID: 192)* | 2 / 0 (`STAT1`, `CLC`) | +0.841 (4.7e-6) | -0.763 (3.8e-5) |
| Pure 5.8S rRNA only (`+ Sex + Wave`) | 105 (-72%) | 105 (-45%) | 0 / 0 (min FDR 0.151) | +0.574 (0.0034) | -0.790 (1.5e-4) |
| Pure Non-PolyA only (`+ Sex + Wave`) | 90 (-76%) | 34 (-82%) | 0 / 0 (min FDR 0.088) | +0.679 (0.0011) | -0.825 (1.1e-4) |
| Blood-cell composition only (`+ Sex + Wave`) | 242 | 177 | 1 / 1 (`JAK3` only) | +0.679 (3.9e-4) | -0.604 (3.3e-4) |
| Full adjustment (`NonPolyA + IEG + CellComp`) | 3 *(pub filter: 2)* | 1 *(pub filter: 0)* | 0 / 0 (min FDR 0.557) | +0.318 (0.139) | -0.548 (0.0053) |

Adjusting solely for purely technical 5.8S rRNA or non-poly-A leakage — adding zero biological covariates — removes 72% to 82% of all genome-wide hits and drops all 6 of 6 `JAK/STAT` genes (`JAK3`, `STAT1`, `STAT3`, `CLC`, `FER`, `IL31RA`) below 5% false-discovery significance in both `edgeR` and `limma-voom`, eliminating the pathway enrichment highlighted in the paper's title and abstract. To state the ablation transparently, an uncorrected 6-gene `JAK6` composite average still shows a nominal positive shift (+0.57 to +0.68 SD, p = 0.0011 to 0.0034) under pure 5.8S/non-poly-A adjustment alone — driven by modest shifts in `STAT1`/`STAT3`/`JAK3` plus eosinophil/granulocyte markers `CLC` and `IL31RA` — until blood-cell carryover (which removes `CLC` and `IL31RA`) and immediate-early stress are also adjusted (+0.318 SD, p = 0.139; genome-wide hits fall to 0–3 across OLS, `limma-voom`, and `edgeR`).

## What holds up and limits

In fairness to the authors, they openly deposited the full Salmon count table under CC-BY 4.0, disclosed the two separate recruitment sites in Methods, noted the higher patient body mass index (26.6 vs 24.4 kg/m², p = 0.023), acknowledged the absence of blood-cell flow cytometry as a limitation, and honestly reported both negative viral PBMC sequencing and a null interferon score (p = 0.24; reproduced here at p = 0.45). Notably, a modest depletion of 94 nuclear-encoded mitochondrial oxidative-phosphorylation genes holds across every single ablation model (-0.548 SD, p = 0.0053 under full adjustment; -0.607 SD, p = 0.0023 excluding the 6 of 50 controls with symptom scores of 20 or higher; and consistent across both early and late sample halves at -0.940 and -0.632 SD). Because per-sample body mass index is not included in `SamplesPC.txt`, whether that modest nuclear energy-gene difference reflects post-COVID biology or the +2.2 kg/m² BMI gap remains open. Granular `Condition × Wave × Sex` breakdowns contain cells under 5 and are intentionally omitted.

## Questions for the authors

1. Because Illumina TruSeq Stranded mRNA selects poly-A transcripts, could differences in sample processing or RNA extraction between the Uppsala clinic and Östhammar primary care center explain why 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs and five 5.8S rRNA paralogs?
2. After accounting for 5.8S rRNA/non-poly-A capture efficiency and blood-tube red-cell/neutrophil carryover, do any `JAK/STAT` or shortness-of-breath genes remain significant at 5% false-discovery rate?
3. Does the surviving nuclear mitochondrial respiration depletion (-0.55 SD) persist after adjusting for per-sample body mass index (+2.2 kg/m² higher in patients)?

## Reproduce

Runs in ~5–6 minutes with optional R `edgeR`/`limma-voom` verification (`~539 MiB` peak RSS), or in ~3 seconds in pure-Python mode (`--no-r`). Because SciLifeLab/Figshare sometimes returns HTTP 403 to cloud-server IPs, download `salmon.merged.gene_counts.tsv` and `SamplesPC.txt` from [DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492) if needed and pass `--data-dir`. Full ablation tables and all 13 dyspnea genes are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download the files from the DOI and run:
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py --data-dir /path/to/folder
```
