# Fineschi, Klar, Bergquist, Dahl et al. (2025): Uppsala 28-Month PBMC RNA-Seq Audit

Paper: Fineschi, Klar, Lopez Egido, Schuster, Bergquist, Kaden & Dahl, *Frontiers in Immunology* (May 2025),
[DOI 10.3389/fimmu.2025.1589589](https://doi.org/10.3389/fimmu.2025.1589589)
(`PMC12162955`, PMID `40519915`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2025),
[DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492)
(`salmon.merged.gene_counts.tsv`, `SamplesPC.txt`; 60 post-COVID patients vs 50 controls at median 28 months; TruSeq Stranded mRNA poly-A libraries).
Research use only; not clinical advice.

**Verdict:** Partial — the `JAK/STAT` gene result is not robust to adjusting for a non-polyadenylated-RNA score that differs between groups and varies with sample number (a handling difference is one explanation), and all 13 shortness-of-breath genes also fall with sample number; meanwhile, the paper's reported downregulation of mitochondrial oxidative-phosphorylation genes holds across every model checked here.

## Summary

The paper reports white blood cell RNA sequencing from 60 Swedish post-COVID patients and 50 controls recruited through different routes (patients at the Uppsala post-COVID clinic; controls at the Östhammar primary healthcare center and among relatives of patients; the paper does not say where blood was drawn or processed). It reports 463 altered genes, downregulated mitochondrial energy (oxidative phosphorylation) genes, a 6-gene `JAK/STAT` pathway that the abstract says "suggests a potential therapeutic target", and 13 genes linked to shortness of breath. This re-analysis says nothing about any treatment. In the public count table — generated with a kit that selects poly-A messenger RNA — 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs and five copies of 5.8S ribosomal RNA, which differ between groups and fall with sample number; a sample-handling or RNA-capture difference is one explanation. In our `edgeR` and `limma-voom` models, adjusting for a pure 5.8S or non-polyadenylated-RNA score reduces total gene hits by 45% to 82% (whereas linear-regression `OLS` hit counts in `DETAILS.md` do not drop), and while only 2 of the 6 `JAK/STAT` genes pass 5% false-discovery rate before adjustment in our `edgeR` model (0 of 6 in `limma-voom`), none pass afterward (the paper's `DESeq2` analysis was not rerun). All 13 shortness-of-breath genes also fall with sample number, and adjusting for sample number weakens those associations, whereas a modest drop in 94 nuclear oxidative-phosphorylation genes persists across every model tested.

## Main findings

The Methods state that patients and controls were recruited through different routes (patients through the Uppsala post-COVID clinic; controls at the Östhammar primary healthcare center and among relatives of patients; where blood was drawn or processed is not stated) and prepared with Illumina's TruSeq Stranded mRNA kit, which captures poly-A-tailed messenger RNA. Yet on the Ensembl gene matrix (16,998 expressed genes, 380 unadjusted `edgeR` hits), 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs (`SNORD13`, `SNORA48`, `SNORA54`, `SNORA8`, `SNORA73A/B`, `RMRP`, `SCARNA7`, `SNORD89`, `RNY1`, `RNY3`, `RNU4-2`, `SNORD15B`, `RN7SK`) plus five copies of 5.8S ribosomal RNA (`RNA5-8S5`, each 3.4- to 3.6-fold higher in patients, FDR = 5.3e-6 to 2.4e-5). All 11 upregulated genes listed in published Table 2 are either non-polyadenylated transcripts — 6 small RNAs (`RNU4-2`, `SNORA73B`, `SNORD89`, `SCARNA7`, `RPPH1`, `RN7SK`) plus the replication-dependent histone `HIST1H1E` (7 in total) — or red-cell and neutrophil markers (`HBA2`, `LTF`, `TCN1`, `ANXA3`, 4 in total).

What the sample numbers in `SamplesPC.txt` encode is not stated in the paper or deposit, but these gene groups vary strongly with sample number inside each group alone. Within controls, 5.8S ribosomal RNA falls with sample number (rank correlation -0.614, p = 2.2e-6; 60-gene non-polyadenylated-RNA score -0.558, p = 2.5e-5), and gene correlations with 5.8S RNA inside healthy controls alone track the transcriptome-wide patient-versus-control shift (rank correlation +0.492). Inside patients, red-cell globin (-0.622, p = 1.1e-7) and neutrophil granule genes (-0.574, p = 1.6e-6) fall with sample number, and reported shortness of breath (`Dyspnoea`) also correlates with earlier patient sample numbers (-0.291, p = 0.024). All 13 reported shortness-of-breath genes also fall with sample number (rank correlations -0.460 to -0.681, p = 2.2e-4 to 2.1e-9); adjusting for sample number weakens the associations (for the three hemoglobin genes, p shifts to `HBA2` 0.187, `HBA1` 0.100, and `HBB` 0.083). Meanwhile, immediate-early stress genes (`FOS`, `JUN`, `EGR1`, `DUSP1`) sit +0.60 SD higher in controls (p = 0.0015).

| Model (60 patients vs 50 controls, 16,951 unique symbols) | `edgeR` QL FDR < 0.05 | `limma-voom` FDR < 0.05 | `JAK/STAT` genes at 5% FDR (`edgeR` / `voom`) | 6-gene `JAK/STAT` score (SD, p) | 94-gene nuclear OXPHOS (SD, p) |
|---|---:|---:|---|---:|---:|
| Unadjusted (`~ Condition`) | 369 *(ID: 380)* | 190 *(ID: 192)* | 2 / 0 (`STAT1`, `CLC`) | +0.841 (4.7e-6) | -0.763 (3.8e-5) |
| Pure 5.8S rRNA only (`+ Sex + Wave`) | 105 (-72%) | 105 (-45%) | 0 / 0 (min FDR 0.151) | +0.574 (0.0034) | -0.790 (1.5e-4) |
| Pure Non-PolyA only (`+ Sex + Wave`) | 90 (-76%) | 34 (-82%) | 0 / 0 (min FDR 0.088) | +0.679 (0.0011) | -0.825 (1.1e-4) |
| Blood-cell composition only (`+ Sex + Wave`) | 242 | 177 | 1 / 1 (`JAK3` only) | +0.679 (3.9e-4) | -0.604 (3.3e-4) |
| Full adjustment (`NonPolyA + IEG + CellComp`) | 3 *(pub filter: 2)* | 1 *(pub filter: 0)* | 0 / 0 (min FDR 0.557) | +0.318 (0.139) | -0.548 (0.0053) |

In our `edgeR` model, only 2 of the 6 `JAK/STAT` genes (`STAT1` and `CLC`; 0 of 6 in `limma-voom`) pass 5% false-discovery rate before adjustment, and none of the 6 (`JAK3`, `STAT1`, `STAT3`, `CLC`, `FER`, `IL31RA`) pass after adjusting for pure 5.8S rRNA or non-polyadenylated-RNA carry-through (the paper's original `DESeq2` analysis, where those values were borderline, was not rerun). Total gene hits drop by 72%–76% in `edgeR` and 45%–82% in `limma-voom` under pure 5.8S or non-polyadenylated-RNA adjustment, though in `DETAILS.md`'s linear-regression (`OLS`) sensitivity check total hit counts do not drop (`217 -> 216` and `239`) and the 6-gene `JAK/STAT` average score remains positive at +0.57 to +0.68 SD (p = 0.0011 to 0.0034) until blood-cell composition (which removes eosinophil/granulocyte markers `CLC` and `IL31RA`) and immediate-early stress markers are also included (+0.318 SD, p = 0.139; genome-wide hits drop to 0–3 across `OLS`, `limma-voom`, and `edgeR`).

## What holds up and limits

The authors openly deposited the full Salmon count table under CC-BY 4.0, described the patient and control recruitment routes in Methods, reported the higher patient body mass index (26.6 vs 24.4 kg/m², p = 0.023), noted the absence of blood-cell flow cytometry as a limitation, noted in Discussion that the reason why small nucleolar RNAs remain elevated "remains unclear", and reported both negative viral PBMC sequencing and a null interferon score (p = 0.24; reproduced here at p = 0.45). Crucially, the paper's own abstract already reports downregulated genes enriched for mitochondrial ATP synthesis and oxidative phosphorylation, and a modest drop across 94 nuclear-encoded mitochondrial oxidative-phosphorylation genes holds across every covariate model checked here (-0.548 SD, p = 0.0053 under full adjustment; -0.607 SD, p = 0.0023 excluding the 6 of 50 controls with symptom scores of 20 or higher; consistent across both early and late sample halves at -0.940 and -0.632 SD). The deposit metadata file (`SamplesPC.txt`) holds no BMI column; the paper points to a per-participant Supplementary Table 1, not checked here, so whether the surviving oxidative-phosphorylation difference persists after adjusting for BMI (+2.2 kg/m² higher in patients) remains open. Granular `Condition × Wave × Sex` breakdowns contain cells under 5 and are not tabulated. This re-analysis says nothing about any treatment.

## Questions for the authors

1. Because Illumina TruSeq Stranded mRNA selects poly-A transcripts, were patient and control blood samples drawn, separated, or extracted under different protocols or schedules that could explain why 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs and 5.8S rRNA paralogs?
2. After accounting for 5.8S rRNA or non-polyadenylated-RNA carry-through and sample-number trends, do any `JAK/STAT` or shortness-of-breath genes remain significant at 5% false-discovery rate in the authors' `DESeq2` pipeline?
3. Does the surviving nuclear mitochondrial oxidative-phosphorylation depletion (-0.55 SD) persist after adjusting for per-sample body mass index (+2.2 kg/m² higher in patients)?

## Reproduce

Runs in ~5–6 minutes with optional R `edgeR`/`limma-voom` verification (`~539 MiB` peak RSS), or in ~3 seconds in pure-Python mode (`--no-r`). Because SciLifeLab/Figshare sometimes returns HTTP 403 to cloud-server IPs, download `salmon.merged.gene_counts.tsv` and `SamplesPC.txt` from [DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492) if needed and pass `--data-dir`. Full stepwise covariate-adjustment tables and all 13 dyspnea genes are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download the files from the DOI and run:
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py --data-dir /path/to/folder
```
