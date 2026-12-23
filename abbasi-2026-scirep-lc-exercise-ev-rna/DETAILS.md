# Abbasi et al. (2026, *Scientific Reports*) — Detailed Verification Tables

Companion technical notes for [README.md](README.md). Research use only; not clinical advice. Every figure below is recomputed live by `reproduce.py` from Springer Nature `41598_2025_23760_MOESM1_ESM.xlsx` (`91,372 × 56` raw EV RNA counts + `Stats`) and `41598_2025_23760_MOESM2_ESM.xlsx` (IPA canonical pathways) (`PMC12835237`). Zero raw participant or sample IDs and zero individual library-size min–max ranges are printed.

## 1. Fair-Credit Disclosures & Scope vs. Independent Audit Findings

| Audit item | What the paper (`PMC12835237`) discloses or claims | Independent verification on `MOESM1` / `MOESM2` | Assessment |
|---|---|---|---|
| Control group & serum platelet depletion | Fair credit: Limitations disclose single-arm design (no control group), omission of serum platelet depletion, NTA-only EV characterization, and exploratory nominal-p IPA | Confirmed verbatim in Discussion/Limitations; complete `91,372 × 56` raw counts released openly | Transparent limitations; raw matrix permits exact interaction & covariate checks |
| Training-specific acute EV response (`0` at `V2` vs `53` at `V24`) | Abstract & Discussion claim EV RNA responded to acute exercise *"only after training"* | `50/53` (94.3%, `p = 2.76e-12`) already moved in the same direction at `V2`; direct paired `Training × Exercise` interaction yields **0/6,904** FDR `< 0.05` in R `edgeR-QL`, R `limma-voom`, and Python paired models | Difference-in-significance fallacy; pooled acute exercise reproduces 44–69 hits |
| `DESeq2` independent filtering denominator | Uses `DESeq2` default per-contrast independent filtering (`Stats` sheet) | `V24T1 vs V24T0` tested `m = 1,015` genes vs `m = 6,904` in all 3 other contrasts (6.80×); uniform `6,904` cuts `V24` 53 -> 22, while shared `1,015` lifts `V2` 0 -> 3 | Amplified the apparent `V2` vs `V24` contrast |
| Neuroprotective `NRGN` & `SNCA` interpretation | Discussion links `NRGN` to brain synaptic plasticity and `SNCA` to Parkinson's neuroprotection | `48/50` (96.0%) downregulated DEGs are RBC (26), platelet/B2M (15), or mtRNA (7); `NRGN` vs platelets `r = +0.841` (`p = 4.7e-16`), `SNCA` vs RBC `r = +0.697` (`p = 2.4e-9`); adjusting for `Δ(Platelet + RBC)` leaves **0/53** BH `< 0.05` | Serum platelet/RBC contamination rather than brain-specific neuroprotection |
| Resting 100 pathways (`V24T0 vs V2T0`) | Abstract highlights *"significant regulation of 100 pathways at post-training compared to pre training"* | `0/6,904` resting DEGs pass FDR `< 0.05` (`min q = 0.811`); only `7` of 100 listed IPA pathways reach `|z| >= 2` | Built on chance-level nominal `p < 0.05` counts (`398` vs `345` expected) |
| Table 1 reporting errors | Table 1 & Results clinical baseline table | Pro-BNP duplicates High Sensitivity Troponin (`6.8 ± 2.2`), post-VO2 prints SD `0.07` vs `0.69` pre-training, and Exercise Intolerance prints `6/46%` (`6/14 = 42.9%`) | Three verified Table 1 transcription/arithmetic discrepancies |

## 2. `DESeq2` Independent-Filtering Denominator Asymmetry (`Stats` Sheet, 6,904 Genes)

| Contrast | Description | Non-NA `pAdj` (`m`) | Nominal `p < 0.05` | Published `FDR < 0.05` (`min`) | Uniform `m = 6,904` BH `< 0.05` | Shared `V24` `m = 1,015` BH `< 0.05` |
|---|---|---:|---:|---:|---:|---:|
| `V24T1_V24T0` | Post-training Peak vs Rest | **1,015** | 718 | **53** (`0.00014`) | **22** | 53 |
| `V2T1_V2T0` | Pre-training Peak vs Rest | **6,904** | 268 | **0** (`0.16688`) | 0 | **3** |
| `V24T1_V2T1` | Peak Post vs Pre | 6,904 | 189 | 0 (`0.99914`) | 0 | 0 |
| `V24T0_V2T0` | Rest Post vs Pre | 6,904 | 398 | **0** (`0.81079`) | 0 | 0 |

## 3. Exact Paired `Training × Exercise` Interaction vs. Pooled Acute Exercise (`~ 0 + cond + patient`)

Streamed `91,372 × 56` counts across 14 paired participants × 4 timepoints (`median library size = 338,982`, IQR `208,904–508,335`, P10–P90 `169,984–750,722`). Exact paired `n = 14` (`df = 13`) 80% power bounds (`MDE80`): **0.810 dz** (`alpha = 0.05`), **1.406 dz** (`Bonf-53`), **1.898 dz** (`Bonf-1,015`), and **2.264 dz** (`Bonf-6,904`).

| Contrast | R `edgeR-QL` All 6,904 (`min FDR`) | R `edgeR-QL` Within-53 BH (`min`) | R `limma-voom` All 6,904 (`min FDR`) | R `limma-voom` Within-53 BH (`min`) | Python Paired `log2` All 6,904 (`min q`) | Python Paired `log2` Within-53 BH (`min`) |
|---|---|---|---|---|---|---|
| **`Interaction`** `(V24T1-V24T0)-(V2T1-V2T0)` | **0** (`0.9982`) | **0 / 53** (`0.3099`) | **0** (`0.1602`) | **0 / 53** (`0.2462`) | **0** (`0.0640`) | 1 / 53 (`FCN1`, `0.0195`) |
| **`Pooled_acute`** (mean of `V2` & `V24`) | **44** (`0.0002`) | **50 / 53** (`< 1e-4`) | **69** (`0.0001`) | **51 / 53** (`< 1e-4`) | **6** (`0.0024`) | **50 / 53** (`0.0003`) |
| `V24_acute` (`V24T1 vs V24T0`) | 8 (`0.0021`) | 53 / 53 | 19 (`0.0018`) | 53 / 53 | 25 (`0.0075`) | 53 / 53 |
| `V2_acute` (`V2T1 vs V2T0`) | 0 (`0.6190`) | 5 / 53 (`0.0095`) | 0 (`0.0749`) | 1 / 53 (`0.0308`) | 0 (`0.8656`) | 10 / 53 (`0.0236`) |
| `Rest_V24_V2` (`V24T0 vs V2T0`) | 0 (`0.9998`) | 0 / 53 (`0.2546`) | 0 (`0.3149`) | 0 / 53 (`0.3556`) | 0 (`0.6895`) | 1 / 53 (`FCN1`, `0.0127`) |
| `Peak_V24_V2` (`V24T1 vs V2T1`) | 0 (`0.9990`) | 0 / 53 (`0.7278`) | 0 (`0.9983`) | 0 / 53 (`0.6338`) | — | — |

Sensitivity check using full `91,372`-gene library sizes in R `edgeR-QL` gives identical interaction nulls: **0 / 6,904** (`min FDR = 0.9990`) and **0 / 53** within-53 BH (`min BH = 0.3109`).

## 4. Lineage Score Kinetics, Marker Correlations & Covariate Adjustment

Across the 50 downregulated DEGs, 48 (96.0%) map to canonical RBC/reticulocyte (26), platelet/megakaryocyte + `B2M` (15), or mitochondrial (7) transcripts. Independent canonical z-score panels present in the 6,904-gene table comprise 9 RBC markers, 8 platelet markers, and 13 mitochondrial markers:

- `NRGN` vs canonical platelet score (`N = 56`): Pearson `r = +0.8414` (`p = 4.70e-16`), Spearman `rho = +0.7998` (`p = 1.44e-13`).
- `SNCA` vs canonical RBC score (`N = 56`): Pearson `r = +0.6971` (`p = 2.39e-09`), Spearman `rho = +0.6856` (`p = 5.52e-09`).
- `MYL9` vs canonical platelet score excluding `MYL9` (`N = 56`): Pearson `r = +0.6991` (`p = 2.06e-09`), Spearman `rho = +0.6766` (`p = 1.04e-08`).

| Composite score (`N = 14` paired) | Pre-training `V2` delta (`p`) | Post-training `V24` delta (`p`) | `Interaction` (`V24 - V2`, `p`) | `Pooled acute` (`p`) |
|---|---:|---:|---:|---:|
| `Platelet_score` | -0.525 (`0.0004`) | -0.657 (`< 0.0001`) | -0.132 (`0.4608`) | -0.591 (`1.13e-06`) |
| `RBC_score` | -0.425 (`0.0798`) | -0.487 (`0.0025`) | -0.062 (`0.8217`) | -0.456 (`2.69e-03`) |
| `mtRNA_score` | -0.377 (`0.0791`) | -0.740 (`0.0001`) | -0.363 (`0.1690`) | -0.558 (`3.62e-04`) |

Regressing per-participant `V24T1 - V24T0` deltas on `Δ(Platelet_score) + Δ(RBC_score)` explains median **30.1%** (`IQR 18.2%–47.9%`) of variance across the 53 DEGs and leaves **0 / 6,904** genome-wide (`min q = 0.4387`) and **0 / 53** within-53 BH (`min q = 0.2517`; 8 / 53 nominal `p < 0.05`).

## 5. `MOESM2` IPA Pathway Threshold Verification

| IPA sheet (`MOESM2_ESM.xlsx`) | Total pathways | `p < 0.05` (`-log10 p > 1.301`) | `p < 0.05 & \|z\| > 0` | `p < 0.05 & \|z\| >= 2` |
|---|---:|---:|---:|---:|
| `V2T1_V2T0` (Pre acute) | 704 | 119 | 45 | 9 |
| `V24T1_V24T0` (Post acute) | 596 | 140 | 52 | 32 |
| `V24T0_V2T0` (Rest Post vs Pre) | 811 | 192 | **100** | **7** |
| `V24T1_V2T1` (Peak Post vs Pre) | 585 | 122 | 45 | 9 |
