# Fineschi, Klar, Bergquist, Dahl et al. (2025, Uppsala PBMC RNA-Seq) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Every figure below is recomputed by `reproduce.py` directly from `salmon.merged.gene_counts.tsv` (MD5 `3750224fda8e2d9c15085046691054e8`) and `SamplesPC.txt` (MD5 `d9e2c54105686e68d6d0ac59c51534ef`) in SciLifeLab Data Repository `10.17044/scilifelab.28832492` (`PMC12162955`). `SamplesPC.txt` holds no BMI column (the paper points to a per-participant Supplementary Table 1, not checked here). Zero raw sample IDs and zero `< 5` `Condition × Wave × Sex` cells are tabulated.

## 1. Author Disclosures vs. Independent Audit Findings

| Audit item | What the paper (`PMC12162955`) reports | Independent verification on `scilifelab.28832492` | Assessment |
|---|---|---|---|
| Cohort balance & recruitment routes | Disclosed in Methods: 60 patients (Uppsala post-COVID clinic) vs 50 controls (Östhammar primary healthcare center and relatives of patients; blood-draw/processing location not stated); TruSeq Stranded mRNA poly-A kit (`cat# 20020595`); Table 1 reports higher BMI (26.6 vs 24.4, p = 0.023), lack of flow cytometry, negative ARTIC PBMC viral sequencing, and null IFN score (p = 0.24) | Cohort-wide genetic sex matches Table 1 exactly (PAT 47F/13M vs CTL 39F/11M, Fisher p = 1.000); Wave × Condition balanced (chi2 p = 0.740; wave counts differ by one from Table 1); median depth balanced (31.60M vs 30.78M, MWU p = 0.318); 6-gene interferon composite null (p = 0.449); 6 of 50 controls have symptom score >= 20. | Fair credit + context |
| Non-polyA & 5.8S rRNA carry-through | Listed in Table 2 (`RNU4-2`, `SNORA73B`, `SNORD89`, `SCARNA7`, `RPPH1`, `RN7SK`, `HIST1H1E`); the paper calls the reason for snoRNA overexpression unclear. | 19 of top 20 unadjusted `edgeR` hits (380 total on 16,998 Ensembl IDs) are non-polyA small RNAs plus 5 `RNA5-8S5` paralogs (log2FC +1.75 to +1.84, FDR 5.3e-6 to 2.4e-5). All 11/11 Table 2 UP genes are non-polyA (7: 6 small RNAs plus `HIST1H1E`) or red-cell/neutrophil genes (4: `HBA2`, `LTF`, `TCN1`, `ANXA3`). Inside controls, 5.8S rRNA varies with sample number (rho = -0.614, p = 2.15e-6) and tracks transcriptome-wide PAT-vs-CTL logFC at rho = +0.492. A handling or RNA-capture difference is one explanation. | Primary audit finding |
| Sample-number trend & 13 Dyspnoea genes | Interpreted `HBA2` as oxygen transport and `LTF`/`TCN1`/`ANXA3` as inflammation; highlighted 13 dyspnea genes | What sample numbers encode is not known. Inside patients, Globin (rho = -0.622, p = 1.12e-7) and Neutrophil (rho = -0.574, p = 1.60e-6) fall with sample number, and Dyspnoea tracks earlier sample numbers (rho = -0.291, p = 0.024). All 13/13 published dyspnea genes also fall with sample number (rho = -0.460 to -0.681, p = 2.2e-4 to 2.1e-9); adjusting for sample number weakens the associations. | Primary audit finding |
| `JAK/STAT` sensitivity across models | Highlighted 6-gene `JAK/STAT` enrichment (`JAK3`, `STAT1`, `STAT3`, `CLC`, `FER`, `IL31RA`, printed `IL31A` in text) and wrote it "suggests a potential therapeutic target" | In our unadjusted `edgeR` model, 2 of 6 pass 5% FDR (`STAT1`, `CLC`; 0 of 6 in `limma-voom`), and 0 of 6 pass after pure 5.8S rRNA or NonPolyA adjustment (min FDR 0.088–0.151); the paper's `DESeq2` pipeline was not rerun. Total hits fall 72%–76% in `edgeR` and 45%–82% in `limma-voom`, while `OLS` hit counts stay at 217 → 216 and 239 and the 6-gene `JAK/STAT` composite remains +0.57 to +0.68 SD until `CellComp` and `IEG` (+0.60 SD higher in controls) are included (+0.318 SD, p = 0.139). This re-analysis says nothing about any treatment. | Not robust to non-polyA adjustment |
| Nuclear OXPHOS survival | Abstract reports downregulated genes enriched for mitochondrial ATP synthesis and oxidative phosphorylation | 94-gene nuclear OXPHOS composite survives every model (`M3_Full` -0.548 SD, p = 0.0053; excluding 6 high-symptom controls -0.607 SD, p = 0.0023; Early -0.940 SD, Late -0.632 SD). BMI adjustment (+2.2 kg/m² gap) is not testable from `SamplesPC.txt` (Supplementary Table 1 not checked here). | Holds across every model |

## 2. Top 20 Unadjusted `edgeR` Hits (Ensembl-ID Matrix, `16,998` Genes, `380` Total FDR < 0.05)

Nineteen of the top 20 unadjusted hits are non-polyadenylated small RNAs or 5.8S rRNA paralogs (only #20 `CTA-941F9.10` is outside this class):

| Rank | Gene symbol | Biotype class | `log2FC` | `edgeR` PValue | `edgeR` FDR |
|---:|---|---|---:|---:|---:|
| 1 | `SNORD13` | Non-polyA snoRNA | +2.107 | 1.75e-15 | 2.97e-11 |
| 2 | `SNORA48` | Non-polyA snoRNA | +2.848 | 1.86e-14 | 1.58e-10 |
| 3 | `SNORA54` | Non-polyA snoRNA | +2.096 | 4.41e-13 | 2.50e-9 |
| 4 | `SNORA8` | Non-polyA snoRNA | +2.547 | 3.63e-12 | 1.54e-8 |
| 5 | `SNORA73A` | Non-polyA snoRNA | +2.159 | 6.39e-12 | 2.17e-8 |
| 6 | `RMRP` | Non-polyA RNA | +1.821 | 3.31e-11 | 9.38e-8 |
| 7 | `SCARNA7` | Non-polyA scaRNA *(Table 2)* | +1.069 | 4.15e-11 | 9.83e-8 |
| 8 | `SNORD89` | Non-polyA snoRNA *(Table 2)* | +1.531 | 4.63e-11 | 9.83e-8 |
| 9 | `RNY3` | Non-polyA Y-RNA | +2.798 | 1.07e-10 | 2.03e-7 |
| 10 | `RNY1` | Non-polyA Y-RNA | +1.733 | 1.62e-10 | 2.75e-7 |
| 11 | `SNORA73B` | Non-polyA snoRNA *(Table 2)* | +1.568 | 4.29e-10 | 6.63e-7 |
| 12 | `RNU4-2` | Non-polyA snRNA *(Table 2)* | +1.862 | 7.86e-10 | 1.11e-6 |
| 13 | `SNORD15B` | Non-polyA snoRNA | +1.551 | 1.57e-9 | 2.05e-6 |
| 14 | `RN7SK` | Non-polyA snRNA *(Table 2)* | +0.992 | 2.56e-9 | 3.10e-6 |
| 15–19 | `RNA5-8S5` (5 Ensembl paralogs) | **5.8S ribosomal RNA** | +1.747 to +1.838 | 4.66e-9 to 2.85e-8 | 5.28e-6 to 2.43e-5 |
| 20 | `CTA-941F9.10` | Uncharacterized transcript | +0.609 | 2.86e-8 | 2.43e-5 |

## 3. Complete Stepwise Covariate-Adjustment Matrix (`edgeR` QL, `limma-voom`, OLS, 6-Gene `JAK/STAT`, and Nuclear OXPHOS)

| Model (`16,951` unique symbols unless noted) | `edgeR` FDR < 0.05 (`lam`) | `voom` FDR < 0.05 (`lam`) | OLS FDR < 0.05 | 6-gene `JAK/STAT` beta SD (p) | `OXPHOS_nuc` beta SD (p) |
|---|---:|---:|---:|---:|---:|
| `M0_Unadj` (`~ Condition`) | 369 (2.45) | 190 (2.25) | 156 | +0.841 (4.7e-6) | -0.763 (3.8e-5) |
| `M1_SexWave` (+ `log_lib` in OLS) | 406 (2.53) | 256 (2.33) | 217 | +0.838 (7.6e-6) | -0.800 (1.8e-5) |
| `M2_RNA58S_Only` (pure 5.8S rRNA) | 105 (1.66) | 105 (1.63) | 216 | +0.574 (0.0034) | -0.790 (1.5e-4) |
| `M2_NonPolyA_Only` (pure non-polyA) | 90 (2.03) | 34 (1.85) | 239 | +0.679 (0.0011) | -0.825 (1.1e-4) |
| `M2_IEG_Only` | 64 (1.59) | 20 (1.45) | 27 | +0.750 (1.1e-4) | -0.690 (3.2e-4) |
| `M2_CellComp_Only` | 242 (2.11) | 177 (2.05) | 103 | +0.679 (3.9e-4) | -0.604 (3.3e-4) |
| `M2_NonPolyA_GlobinNeut` (OLS) | — | — | 196 | +0.497 (0.0153) | -0.908 (4.2e-5) |
| `M2_NonPolyA_IEG` | 52 (1.93) | 13 (1.78) | 192 | +0.626 (0.0030) | -0.743 (5.0e-4) |
| `M2_NonPolyA_CellComp_NoIEG` (OLS) | — | — | 2 | +0.436 (0.0413) | -0.651 (8.7e-4) |
| `M3_Full` (`NonPolyA + IEG + CellComp`) | 3 (1.19) | 1 (1.18) | 0 | +0.318 (0.139) | -0.548 (0.0053) |
| `M3_Full` (published `<= 5 zeros` filter, 17,772) | 2 (1.20) | 0 (1.18) | — | — | — |
| `M3_Full` excl. 6 controls with Score >= 20 | — | — | — | +0.313 (0.163) | -0.607 (0.0023) |

**Per-gene `JAK/STAT` `edgeR` QL FDR across models:** `M0_Unadj` (`CLC` 0.046, `STAT1` 0.037, `JAK3` 0.052, `FER` 0.052, `STAT3` 0.060, `IL31RA` 0.083) → `M2_RNA58S_Only` (0/6: 0.151–0.603) → `M2_NonPolyA_Only` (0/6: 0.088–0.316) → `M3_Full` (0/6: 0.557–0.972). Note: the paper's `DESeq2` pipeline was not rerun.

## 4. All 13 Published Dyspnoea Genes vs. Patient Sample Number (`n = 60` Patients)

| Gene | Unadjusted Dyspnoea p | Sample-number-adjusted Dyspnoea p | Spearman rho vs. sample number | Sample-number p |
|---|---:|---:|---:|---:|
| `HBA2` | 0.0091 | 0.1867 | -0.681 | 2.08e-9 |
| `HBB` | 0.0038 | 0.0826 | -0.655 | 1.36e-8 |
| `HBA1` | 0.0051 | 0.0996 | -0.638 | 4.16e-8 |
| `LTF` | 0.0001 | 0.0026 | -0.584 | 9.54e-7 |
| `CAMP` | 0.0010 | 0.0210 | -0.576 | 1.47e-6 |
| `SELENBP1` | 0.0103 | 0.0854 | -0.562 | 2.97e-6 |
| `ALAS2` | 0.0200 | 0.1877 | -0.558 | 3.55e-6 |
| `DEFA3` | 0.0018 | 0.0257 | -0.529 | 1.37e-5 |
| `SLC4A1` | 0.0032 | 0.0432 | -0.514 | 2.72e-5 |
| `HBD` | 0.0041 | 0.0391 | -0.501 | 4.61e-5 |
| `CA1` | 0.0037 | 0.0383 | -0.476 | 1.22e-4 |
| `ANXA3` | 0.0010 | 0.0119 | -0.469 | 1.57e-4 |
| `PHOSPHO1` | 0.0028 | 0.0351 | -0.460 | 2.20e-4 |
