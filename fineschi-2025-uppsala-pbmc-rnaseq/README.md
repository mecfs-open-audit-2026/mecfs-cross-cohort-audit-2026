# Fineschi, Klar, Bergquist, Dahl et al. (2025): Uppsala 28-Month PBMC RNA-Seq Audit

Paper: Fineschi, Klar, Lopez Egido, Schuster, Bergquist, Kaden & Dahl, *Frontiers in Immunology* (May 2025),
[DOI 10.3389/fimmu.2025.1589589](https://doi.org/10.3389/fimmu.2025.1589589)
(`PMC12162955`, PMID `40519915`).
Public data: SciLifeLab Data Repository (Klar, Fineschi & Dahl, 2025),
[DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492)
(`salmon.merged.gene_counts.tsv`, `SamplesPC.txt`; 60 post-COVID patients vs 50 controls at median 28 months; TruSeq Stranded mRNA poly-A libraries).
Research use only; not clinical advice.

**Verdict:** **Partial** — small non-poly-A RNAs, which vary about a hundred-fold between libraries (this fits a technical origin; site, handling, or biology cannot be told apart from these files), lead the gene list and account for about 16–28% of the average difference.

The `JAK/STAT` genes are borderline before adjustment and are not specifically explained by it, lower nuclear respiration genes hold across every model, and group and recruitment route cannot be separated.

## Summary

The paper reports white blood cell RNA sequencing from 60 Swedish post-COVID patients and 50 controls recruited through different routes (patients at the Uppsala post-COVID clinic; controls at the Östhammar primary healthcare center and among relatives of patients; where blood was drawn or processed is not stated). It reports 463 altered genes, downregulated mitochondrial energy (oxidative phosphorylation) genes, a 6-gene `JAK/STAT` pathway that the abstract says "suggests a potential therapeutic target", and 13 genes linked to shortness of breath. This re-analysis says nothing about any treatment. In the public count table — generated with a kit that selects poly-A messenger RNA — 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs and 5.8S ribosomal RNA with our gene filter (under the paper's filter, 9 of its 463 genes belong to this class, 7 of them in the top 20, and no 5.8S gene passes the paper's filter). In a separate check on the paper's 463-gene list, adjusting for 5.8S rRNA shrinks the reported differences by about 28% (and other small RNAs by about 16%) while 459 of 463 keep direction; hit counts also fall in `edgeR` and `limma-voom`, though a scrambled score with the same group gap drops hit counts similarly, and our own linear (`OLS`) models show no loss of hits (217 before; 216 and 239 after). All six `JAK/STAT` genes are borderline before adjustment and stay raised at about 77% of their size afterward; all 13 breathlessness genes fall with sample number as one shared signal and none stays at 5% false-discovery rate after adjusting for it (8 of 13 keep nominal p < 0.05 on our test; what the number encodes is not known); and lower nuclear respiration genes hold across every model tested.

## Main findings

The Methods state that patients and controls were recruited through different routes (Uppsala post-COVID clinic vs Östhammar primary healthcare center and relatives of patients; blood-draw and processing locations are not stated) and prepared with Illumina's TruSeq Stranded mRNA kit, which captures poly-A-tailed messenger RNA. With our `edgeR` gene filter (16,998 Ensembl IDs, 380 unadjusted hits), 19 of the top 20 unadjusted hits are non-polyadenylated small RNAs (`SNORD13`, `SNORA48`, `SNORA54`, `SNORA8`, `SNORA73A/B`, `RMRP`, `SCARNA7`, `SNORD89`, `RNY1`, `RNY3`, `RNU4-2`, `SNORD15B`, `RN7SK`) plus five copies of 5.8S ribosomal RNA (`RNA5-8S5`, each 3.4- to 3.6-fold higher in patients, FDR = 5.3e-6 to 2.4e-5); under the paper's filter (separate check), 9 of its 463 genes belong to this class, 7 of them in the top 20, and no 5.8S gene passes the paper's filter. All 11 upregulated genes listed in published Table 2 are 6 small RNAs (`RNU4-2`, `SNORA73B`, `SNORD89`, `SCARNA7`, `RPPH1`, `RN7SK`) plus 1 replication-dependent histone (`HIST1H1E`) plus 4 red-cell or neutrophil genes (`HBA2`, `LTF`, `TCN1`, `ANXA3`); technical carry-through is one interpretation.

Adjusting for 5.8S rRNA shrinks the paper's differences by about 28% (and other small RNAs by about 16%) while 459 of 463 keep direction (separate check on the published 463-gene list). The number of significant hits also falls in `edgeR` and `limma-voom`, but a scrambled score with the same group gap has a similar effect on hit counts (removing as many hits in about a third of draws, and pushing all six `JAK/STAT` genes above 5% false-discovery rate in about half), and our own linear (`OLS`) models show no loss of hits (217 before; 216 after 5.8S rRNA and 239 after other non-poly-A RNAs). In our models, 2 of 6 (`edgeR`: `STAT1` and `CLC`) or none (`limma-voom`) of the `JAK/STAT` genes pass 5% false-discovery rate even unadjusted (the paper's own `DESeq2` adjusted p-values are borderline, 0.028–0.048, and `DESeq2` was not rerun); none passes after adjustment, though all six stay raised, at about 77% of their size (median 77% in `OLS`), and the 6-gene `JAK/STAT` composite remains positive in those two adjustments (+0.57 to +0.68 SD, p = 0.0011 to 0.0034) and attenuates when blood-cell composition and immediate-early markers (+0.60 SD higher in controls, p = 0.0015) are also included (+0.318 SD, p = 0.139).

| Model (60 patients vs 50 controls, 16,951 unique symbols) | `edgeR` QL FDR < 0.05 | `limma-voom` FDR < 0.05 | `OLS` FDR < 0.05 | `JAK/STAT` at 5% FDR (`edgeR` / `voom`) | 6-gene `JAK/STAT` score (SD, p) | 94-gene nuclear OXPHOS (SD, p) |
|---|---:|---:|---:|---|---:|---:|
| Unadjusted (`~ Condition`) | 369 *(ID: 380)* | 190 *(ID: 192)* | 156 | 2 / 0 (`STAT1`, `CLC`) | +0.841 (4.7e-6) | -0.763 (3.8e-5) |
| `Sex + Wave` (+ `log_lib` in OLS) | 406 | 256 | 217 | 2 / 0 | +0.838 (7.6e-6) | -0.800 (1.8e-5) |
| Pure 5.8S rRNA (`+ Sex + Wave`) | 105 | 105 | 216 | 0 / 0 (min FDR 0.151) | +0.574 (0.0034) | -0.790 (1.5e-4) |
| Pure Non-PolyA (`+ Sex + Wave`) | 90 | 34 | 239 | 0 / 0 (min FDR 0.088) | +0.679 (0.0011) | -0.825 (1.1e-4) |
| Blood-cell composition (`+ Sex + Wave`) | 242 | 177 | 103 | 1 / 1 (`JAK3` only) | +0.679 (3.9e-4) | -0.604 (3.3e-4) |
| Full adjustment (`NonPolyA + IEG + CellComp`) | 3 *(pub filter: 2)* | 1 *(pub filter: 0)* | 0 | 0 / 0 (min FDR 0.557) | +0.318 (0.139) | -0.548 (0.0053) |

Many genes follow the running number in the sample codes (`SamplesPC.txt`), which may reflect collection or processing order — strong in controls (5.8S rRNA rank correlation -0.614, p = 2.2e-6; non-poly-A score -0.558, p = 2.5e-5), weak in patients for small RNAs, and strong in patients for red-cell globin (-0.622, p = 1.1e-7) and neutrophil granule genes (-0.574, p = 1.6e-6). The deposit holds no site, date, or tube information, and adjusting for the running number does not weaken the overall patient–control list (in `OLS`, hits rise rather than fall). Within patients, however, reported shortness of breath (`Dyspnoea`) tracks lower sample numbers (-0.291, p = 0.024) and all 13 breathlessness genes fall with sample number (rank correlations -0.460 to -0.681, p = 2.2e-4 to 2.1e-9); they behave as one shared signal and none stays at 5% false-discovery rate after adjusting for sample number (8 of 13 keep nominal p < 0.05 on our test; for the three hemoglobin genes, p shifts to `HBA2` 0.187, `HBA1` 0.100, and `HBB` 0.083; what the number encodes is not known).

## What holds up and limits

The authors openly deposited the full Salmon count table under CC-BY 4.0, described the patient and control recruitment routes in Methods, reported the higher patient body mass index (26.6 vs 24.4 kg/m², p = 0.023), noted the absence of blood-cell flow cytometry as a limitation, noted in Discussion that the reason why small nucleolar RNAs remain elevated "remains unclear", and reported both negative viral PBMC sequencing and a null interferon score (p = 0.24; reproduced here at p = 0.45). Crucially, the paper's abstract reports downregulated genes enriched for mitochondrial ATP synthesis and oxidative phosphorylation, and lower nuclear respiration genes (94 nuclear-encoded oxidative-phosphorylation genes) hold across every model checked here (-0.548 SD, p = 0.0053 under full adjustment; -0.607 SD, p = 0.0023 excluding the 6 of 50 controls with symptom scores of 20 or higher; consistent across both early and late sample halves at -0.940 and -0.632 SD). BMI is not in `SamplesPC.txt`; the paper's Supplementary Table 1 holds per-participant clinical values (not analysed here), so a BMI-adjusted model was not run. Group and recruitment route cannot be separated. Granular `Condition × Wave × Sex` breakdowns contain cells under 5 and are not tabulated. This re-analysis says nothing about any treatment.

## Questions for the authors

1. Because Illumina TruSeq Stranded mRNA selects poly-A transcripts, were patient and control blood samples drawn, separated, or extracted under different protocols or schedules that could explain why non-polyadenylated small RNAs lead the gene list (7 of the paper's top 20; 19 of the top 20 under our filter)?
2. After accounting for small non-poly-A RNA levels and sample-number trends, do any of the borderline `JAK/STAT` genes or the 13 shortness-of-breath genes remain significant at 5% false-discovery rate in the authors' `DESeq2` pipeline?
3. Does the lower nuclear mitochondrial oxidative-phosphorylation signal (-0.55 SD) persist after adjusting for per-sample body mass index (+2.2 kg/m² higher in patients)?

## Reproduce

Runs in ~5–6 minutes with optional R `edgeR`/`limma-voom` verification (`~539 MiB` peak memory), or in ~3 seconds in pure-Python mode (`--no-r`). Because SciLifeLab/Figshare sometimes returns HTTP 403 to cloud-server IPs, download `salmon.merged.gene_counts.tsv` and `SamplesPC.txt` from [DOI 10.17044/scilifelab.28832492](https://doi.org/10.17044/scilifelab.28832492) if needed and pass `--data-dir`. Full stepwise covariate-adjustment tables and all 13 dyspnea genes are in [DETAILS.md](DETAILS.md).

```bash
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py
# If Figshare returns HTTP 403 on cloud IPs, download the files from the DOI and run:
OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py --data-dir /path/to/folder
```
