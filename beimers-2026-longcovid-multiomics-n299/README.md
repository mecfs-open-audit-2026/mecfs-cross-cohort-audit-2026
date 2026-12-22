# Independent Multi-Omics & Sequencing-Batch Audit of Beimers *et al.* (*Scientific Reports*, Oct 2026; `N = 299` Long COVID / PASC)

> **Research use only — not clinical advice.**

- **Target Paper:** Beimers WF, Balnis J, Abou Elhassan SI, Anderson BJ, Overmyer KA, Drake LA, Tiwari A, Patel VJ, Bossardi Ramos R, Feustel PJ, Singer HA, Coon JJ, Jaitovich A. *"Multi-omic analysis of post-acute sequelae of COVID-19 (PASC)."* *Scientific Reports* (Article in Press, accepted 16 Oct 2026, published online 21 Oct 2026; DOI [`10.1038/s41598-026-77064-w`](https://doi.org/10.1038/s41598-026-77064-w)).
- **Public Upstream Data & Code Verified Live:**
  - MassIVE [`MSV000098368`](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000098368) (`Long_Covid_Study_DB.sqlite`, `1.65 GB`, auto-fetched via MassIVE FTPS or supplied via `--db-path`)
  - NCBI GEO [`GSE295721`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295721) & SRA BioProject [`PRJNA1256254`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1256254) (`300` leukocyte RNA-seq runs + raw count matrix)
  - Authors' public analysis code: [`wbeimers/2024_JaitovichLongCOVID_R_Analysis`](https://github.com/wbeimers/2024_JaitovichLongCOVID_R_Analysis) (`master`)
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (standalone live verification, `OMP_NUM_THREADS=1`, `~2.5–5 min` cold run incl. `1.65 GB` MassIVE download & `300`-run SRA header parsing, peak RSS `0.96 GiB`, `rc = 0`, `0 B` stderr, zero raw participant/GSM/SRR IDs emitted).

---

## Plain-English Summary: What Breaks vs. What Holds Up

Beimers *et al.* profile plasma proteomics (Seer Proteograph DIA LC-MS/MS, `6,972` protein groups), plasma lipidomics (LipiDex2, `1,729` lipids), and peripheral-blood leukocyte RNA-seq (`16,167` transcripts) across `400` deposited plasma samples in SQLite `patient_metadata` (`299` baseline participants: `199` unique primary-analysis participants in `analysis_group_7` [`155` PASC vs `44` `noPASC`] + `100` Acute COVID, plus `49` longitudinal `PASC_fu` follow-up and `32` post-cutoff tube-lot samples; `300` leukocyte RNA-seq libraries on GEO). They report `911` altered proteins, `40` altered lipids, `1,718` altered transcripts, an actin-cytoskeleton `POTEE`/`POTEI`/`POTEJ` RNA-seq signature, and a 9-feature L1 logistic classifier achieving `0.97 ± 0.027` PR-AUC.

A balanced forensic audit of the authors' deposited SQLite database, raw SRA Illumina read headers (`300/300` runs), GEO count matrix, and GitHub analysis scripts cleanly separates **genuine, well-randomized biology** from **undisclosed technical and statistical artifacts**:

### What Holds Up (Credit to Exemplary MS Design)
- **Batch-randomized plasma proteomics & lipidomics:** Both DIA proteomics (`10` plates: $\chi^2 = 0.31, P = 1.0000$) and LipiDex2 lipidomics (`NoBatch1`, `9` plates: $\chi^2 = 1.14, P = 0.9972$) were rigorously randomized across diagnostic groups.
- **Pre-analytical tube-lot QC (`Figure S1`):** The authors rightly identified a June-2023 collection-tube lot shift (`PG_change_collection_cutoff = 1`, `n = 32` PASC samples jumping `+0.66 vs -0.05 SD` in platelet and `+1.22 vs -0.17 SD` in hemolysis indices) and excluded those samples from `analysis_group_7`, where platelet (`P = 0.595`) and hemolysis (`P = 0.116`) indices are balanced.
- **Replicating DIA plasma proteomics signals (with shared-control caveat):** Four core proteins — **`FCN3`** (`M2 +1.409 log2, P = 0.0007, q = 0.0070`), **`C4B`** (`+0.606, P = 0.0009, q = 0.0070`), **`NOTCH3`** (`+0.268, P = 0.0012, q = 0.0070`), and **`NRP1`** (`+0.307, P = 0.0013, q = 0.0070`) — survive `M2` (`Age + Sex + BMI + Platelet + Hemolysis + 10-plate Batch`), `M3` (`+ global median + Collection_date`), and reach `P < 0.05` in **both** PASC enrollment subsets (`PASC_Cohort = 'first'`, `n = 103`, and `'second'`, `n = 52`) compared against the **same `44` `noPASC` controls** (*note: shared control group rather than independent control arms, with `PASC_second P = 0.0403–0.0459` for 3 of the 4 proteins [`NRP1`, `FCN3`, `NOTCH3`] and `0.0034` for `C4B`*) while staying flat null in recovered post-COVID controls (`Acute_fu vs Healthy`, `P = 0.268–0.986`), with `C4B` and `NOTCH3` reversing direction relative to Acute COVID (`-0.464`, `-0.773`). Additional robust hits include **`HSPG2`** (`+0.250, q = 0.0225`), **`TF`** (`-0.255, q = 0.0070`), **`HP`** (`-0.337, q = 0.0225`, reversing Acute `+0.828`), **`C3`** (`+0.275, q = 0.0484`), and a sex-divergent ferritin interaction (`FTL Sex × Dx P = 0.0130`). Under strict nested 5-fold CV, randomized DIA proteomics alone reaches **`AUROC = 0.889`** (`0.830` inside the balanced `49.2%` calendar-overlap window; external multi-center validation remains essential to rule out single-site plasma-processing effects).

### What Breaks (Six Undisclosed Technical & Statistical Findings)
1. **100.0% Illumina NovaSeq X Plus flowcell confounding invalidates the leukocyte RNA-seq DEGs and `POTEE`/`POTEI`/`POTEJ` enrichment (`Fisher P = 1.143e-44`):** Unlike the mass-spectrometry tables, SQLite `rawfiles_all` contains **`0` rows for RNA-seq**. Parsing raw Illumina read headers from all `300/300` public `PRJNA1256254` SRA runs (instrument `LH00401`, NovaSeq X Plus) proves complete separation in `analysis_group_7`: **`150/150` PASC** (`176/176` across all GEO PASC: `96` Lane 3 + `80` Lane 4) were sequenced on **Run `125` (`LH00401:125:227Y3NLT4`)**, whereas **`44/44` noPASC** (`27` Healthy + `17` Acute_fu; `45/45` on GEO) were sequenced on **Run `129` (`LH00401:129:22C2T3LT4`, Lane 1)**. A built-in natural experiment inside longitudinal **`PASC_fu`** (`n = 49` in SQLite: `16` on Run `125` Lane 4 vs `33` on Run `129` Lane 1) and **`n = 46` paired same-patient follow-ups** (all baseline T1 on Run `125`) proves this shift is a sequencing-batch artifact rather than recovery or tube lot:
   - Same-flowcell pairs (`125 → 125`, `n = 15`) remain flat (`HBE1 Δ = -0.12, P = 0.734`; `RNR1 +0.09, P = 0.824`; `MIR1244-2 +0.11, P = 0.566`), whereas cross-flowcell pairs (`125 → 129`, `n = 31`) collapse dramatically (`HBE1 -2.25, P = 4.34e-08`; `RNR1 +2.32, P = 2.30e-07`; `POTEE -1.31, P = 2.43e-08`; `POTEI -1.16, P = 2.36e-10`; `POTEJ -1.34, P = 1.26e-10`; `MIR1244-2 -1.47, P = 1.05e-13`; `RPL39 -1.41, P = 4.81e-13`; `RPS18P9 -1.02, P = 4.24e-08`).
   - The shift persists inside **both** identical collection-tube lots (`PG_cutoff = 0` [`n = 6 vs 5`]: `HBE1 P = 5.30e-03`, `MIR1244-2 P = 2.63e-03`; `PG_cutoff = 1` [`n = 10 vs 28`]: `HBE1 P = 4.75e-06`, `MIR1244-2 P = 1.35e-13`) and after adjusting for `SF-36 QoL + Age + Sex + BMI + PG_cutoff` (`QoL P = 0.312–0.578`, while `Run 125` remains `P = 1.46e-03` to `3.72e-24`). In the exact same `PASC_fu` splits, batch-randomized DIA proteomics (`FCN3`, `C4B`, `NOTCH3`) show no flowcell effect (`P = 0.073–0.593`).
   - Within **Run `129` alone** (`PASC_fu n = 37` vs `Ctrl n = 45` on `GSE295721` counts), **`HBE1`** (`d = -0.000, P = 0.999`), **`RNR1`** (`P = 0.412`), **`POTEE`** (`P = 0.798`), **`POTEI`** (`P = 0.509`), and **`POTEJ`** (`P = 0.412`) all collapse completely to null. Genome-wide across `16,146` expressed genes, **`88.9%`** of the `2,090` `FDR < 0.05` `PASC(125) vs Ctrl(129)` hits match direction in `PASC_fu(125 vs 129)` (`r = +0.755`), while genome-wide `t`-correlation with same-flowcell `PASC_fu(129) vs Ctrl(129)` drops to `r = +0.115`.
2. **The `0.97 PR-AUC` classifier behaves primarily as an RNA-seq flowcell detector:**
   - Evaluating the authors' **exact published SQLite `formula_id = 52` weights** (10 features, zero refitting) on held-out `PASC_fu` (`n = 45`) separates Run `125` (`n = 14`, mean `+0.364`) from Run `129` (`n = 31`, mean `-0.239`, approaching `noPASC = -0.361`) at **`Flowcell AUROC = 0.9470` (`t = +7.00, P = 6.13e-08`)**.
   - Refitting the exact **9-feature Fig 4C panel** on `analysis_group_7` classifies **`13/14 (92.9%)`** of Run-`125` `PASC_fu` as PASC vs only **`11/31 (35.5%)`** of Run-`129` `PASC_fu` (**`Flowcell AUROC = 0.9309, Fisher P = 3.56e-04`**; inside the pre-cutoff tube lot `PG_cutoff = 0` alone: `5/5` vs `2/5`, `AUROC = 0.9200`). This bias comes entirely from the **4 RNA features** (`HBE1, RNR1, USP32P1, XIST`: `AUROC = 0.9309, Fisher P = 7.54e-05`), whereas the **5 non-RNA features** (`ADAMTS2, FCN3, Lipid_40012, BMI, Age`) show **no flowcell bias (`AUROC = 0.5945, Fisher P = 0.321`)**.
   - A full-transcriptome L1 RNA-seq classifier trained on `PASC(125) vs Ctrl(129)` classifies `12/12 (100.0%)` Run-`125` `PASC_fu` as PASC vs `0/37 (0.0%)` Run-`129` `PASC_fu` and `0/26 (0.0%)` Run-`129` `PASC Trajectory` (**`Flowcell AUROC = 1.0000`**).
3. **Top classifier feature `#1 HBE1` is omitted from text, and `#2 RNR1` is misidentified as nuclear 45S rRNA:**
   - **`#1 HBE1`** (`biomolecule_id = 21322`, `standardized_name = '3046'`, NCBI Entrez `3046`, embryonic epsilon-globin, largest coefficient in Fig 4C) has **zero mentions** in the main text and sits at trace background read counts (`median 2.0` raw reads in `Healthy`, `Acute_fu`, and `PASC_fu` on Run `129` vs `8.0–10.0` on Run `125`).
   - **`#2 RNR1`** (`biomolecule_id = 37456`, `standardized_name = '4549'`, NCBI Entrez `4549` = **`MT-RNR1`**, mitochondrial `chrM` 12S `s-rRNA`) is explicitly misidentified in Discussion (p. 17) as nuclear `RNA45SN1` (`Entrez 6052`, *"RNA, ribosomal 45 S cluster 1 ... encoding the 45 S ribosomal RNA (rRNA) precursor"*). Its median raw counts follow sequencing run (`28.5–30.5` on Run `125` vs `100.0–176.0` on Run `129`).
4. **All `40` reported PASC lipids are an artifact of pooled 24,868-feature cross-ome BH-FDR (`40 → 0 / 1,729` within lipidomics):**
   - `SIA/04_SIA_pvalues_STAT_Models.R` (L1941–1947) concatenated all `24,868` features across proteomics (`6,972`), lipidomics (`1,729`), and RNA-seq (`16,167`) before running a single pooled `p.adjust(p_value, method = "BH")`. Because `1,718` flowcell-confounded RNA hits and `911` proteins inflated the overall rejection count to `2,669`, the pooled `q < 0.05` threshold relaxed to `p ≤ 0.00537`, dragging `40` lipids across `q < 0.05`.
   - Applying BH-FDR properly **within lipidomics** (`1,729` lipids) on the authors' **exact own `p_value` column** collapses **`40 → 0 / 1,729`** (`min within-ome q = 0.0719`), and batch/QC-adjusted `M2` (`NoBatch1`, `n = 140`) confirms **`0 / 1,729` (`min q = 0.1907`)** — in sharp contrast to **`696 / 1,729 (40.3%)`** significant lipids in Acute COVID vs Healthy (`n = 87`). Moreover, the Results prose (*"highly unsaturated lipids were enriched in PASC"*, p. 11) contradicts Fig 2H (`Unsaturation_Level_Very High` negative NES) and our phospholipid unsaturation gradient test (`≥4 DB` median `β = +0.2058` vs `≤1 DB` `+0.1922`, `MWU P = 0.462`).
5. **Unreported per-ome CV metrics & prevalence-inflated PR-AUC baseline:** Although the authors fairly disclosed the `0.76` prevalence and demographics baseline (`0.78 ± 0.072`), they did not report AUROC, `Collection_date`-only PR-AUC (`0.822`, despite `AUROC = 0.446`), or per-ome nested CV (`RNA-seq = 0.994 AUROC`, `DIA Proteomics = 0.889`, `Lipidomics = 0.701`, `Demographics = 0.491`).
6. **Code-vs-Methods discrepancies in `wbeimers/2024_JaitovichLongCOVID_R_Analysis`:**
   - *RNA-seq normalization & modeling:* Methods (p. 6) state `edgeR` TMM `log2-CPM` and `limma-voom`, whereas `WFB/X06_rnaseq_measurements.R` (L51, L209–211) computed raw `log2(Counts)` with `-Inf → 0` (confirmed directly in SQLite `rnaseq_measurements`: `max |normalized_counts - log2(Counts; 0->0)| = 0.00e+00` across `2,740` checked rows), and `SIA/04` (L47–49, L59, L1930–1931) applied ordinary Gaussian `lm()` + `lmtest::lrtest`.
   - *ML regularization & scaling:* Methods (p. 8) state `C` was selected *"at each training fold"*, whereas `BJA-5.3` (`Cell 11`, `Cell 14`, `Cell 20`) tuned `C` once on the full matrix prior to CV (`Cell 13`) and ran L1 LASSO on **unstandardized** features (`StandardScaler` imported in `Cell 1`, never invoked anywhere in the notebook).
   - *Cohort definition (`analysis_group_1` vs `analysis_group_7`):* `File S3`, SQLite `formula_id = 52` (`10` features incl. `RGPD3`), and Fig 4B/E/F plot labels reference `analysis_group_1` (`210` rows across `199` patients, including `11` repeat `PASC_fu` rows from the same individuals), whereas `BJA-5.3` (`Cell 10`) switched to `analysis_group_7` (`136` unique complete-case `NoBatch1` patients, `9` features, `0.765` prevalence).

---

## Verbatim Disclosure Audit: What Authors Already Disclosed vs. What Is Newly Verified

| Audit Item | Author Verbatim Disclosure in Paper / Code | Independent Verification Finding | Triage |
|---|---|---|---|
| **MS plate randomization** | Methods p. 4: *"randomized into 10 batches of 40, with approximately equal numbers of each study group"* | Verified exemplary: DIA `10` plates $\chi^2 = 0.31, P = 1.0000$; LipiDex2 `NoBatch1` `9` plates $\chi^2 = 1.14, P = 0.9972$. | **CREDIT** |
| **June-2023 collection-tube QC cutoff** | Methods / `Figure S1`: excluded `32` post-cutoff (`PG_change_collection_cutoff = 1`) PASC samples | Verified essential: post-cutoff jumps `+0.66 vs -0.05 SD` platelet & `+1.22 vs -0.17 SD` hemolysis; `ag7` balanced (`P = 0.595 / 0.116`). | **CREDIT** |
| **High PASC prevalence (`0.76`) & demo baseline** | Fig 4B/D & Results p. 15: plotted `"Random guess rate = 0.76"`, demo PR-AUC `"0.78 ± 0.072"`, Sens `0.85`, Spec `0.77`, PPV `0.92`, NPV `0.61`, prevalence caveat | Disclosed accurately; however AUROC, per-ome CV, and `Collection_date`-only PR-AUC (`0.822`, AUROC `0.446`) were omitted. | **CREDIT + CONTEXT** |
| **`XIST` sex proxy & `POTEE/I/J` RNA drivers** | Results p. 11 & Discussion p. 18: explicitly noted `XIST` reflects female sex and `POTEE/I/J` drive actin-cytoskeleton GO (null in plasma proteome) | Disclosed gene roles, **but** did not know `POTEE/I/J` are driven by Run `125` vs Run `129` flowcell separation (null within Run `129`, `P = 0.412–0.798`). | **CREDIT + NEW CATCH** |
| **DIA proteomics hits (`FCN3`, etc.)** | Results p. 11 & Discussion p. 18: highlighted `FCN3` as top humoral-immune PASC protein | **HOLDS UP (shared-control caveat):** `FCN3`, `C4B`, `NOTCH3`, `NRP1` survive `M2`, `M3`, both PASC subsets (`first` `n=103` & `second` `n=52` vs the **same `44` controls**; `PASC_second P = 0.0403–0.0459` for 3/4), and `Acute_fu vs HC` null; DIA alone `AUROC = 0.889` (`0.830` overlap). | **CREDIT / REPLICATES** |
| **RNA-seq `100.0%` flowcell confounding** | **Undisclosed** (`0` RNA-seq rows in SQLite `rawfiles_all`; Methods p. 6 mentions no flowcell/run covariate; GEO mislabels NovaSeq 6000) | **`150/150` PASC on Run `125` vs `44/44` noPASC on Run `129` (`Fisher P = 1.143e-44`)**; proved causal by `PASC_fu` natural experiment & `46` paired crossovers. | **NEW FINDING (CRITICAL)** |
| **Published classifier detects flowcell** | **Undisclosed** (no held-out `PASC_fu` transfer test reported) | Exact `formula_id = 52` weights separate held-out `PASC_fu` by flowcell at **`AUROC = 0.9470` (`P = 6.13e-08`)**; 9-feature panel `AUROC = 0.9309` (`0.9200` pre-cutoff); 5 non-RNA features `AUROC = 0.5945` (`P = 0.321`). | **NEW FINDING (CRITICAL)** |
| **`#1 HBE1` omitted; `#2 RNR1` misidentified** | `HBE1`: **0 mentions** in PDF; `RNR1` (p. 17): described as *"RNA, ribosomal 45 S cluster 1 ... 45 S rRNA precursor"* | `HBE1` (`biomolecule_id = 21322`, `Entrez 3046`) is embryonic globin at `2.0 vs 8.0–10.0` median raw reads; `RNR1` (`biomolecule_id = 37456`, `Entrez 4549`) is mitochondrial `MT-RNR1` (12S `s-rRNA`, `chrM`), not nuclear `RNA45SN1` (`Entrez 6052`). | **NEW FINDING (HIGH)** |
| **Pooled cross-ome BH-FDR lipid inflation** | **Undisclosed** (Results claims `40` PASC lipids & *"highly unsaturated lipids were enriched"*, p. 11) | `SIA/04` pooled `24,868` features in one `p.adjust("BH")`. Within lipidomics (`1,729`), authors' own `p_value` column yields **`0 / 1,729`** (`min q = 0.0719`); `M2` = `0 / 1,729` (vs `696` in Acute COVID); PUFA gradient `P = 0.462`. | **NEW FINDING (HIGH)** |
| **Code vs. Methods discrepancies** | Methods pp. 6, 8 claim `edgeR` TMM/`limma-voom` & per-fold `C` tuning; Fig 4 labels `Analysis group 1` | `WFB/X06` stores raw `log2(Counts)` (`-Inf→0`, verified `0.00e+00` diff in SQLite); `SIA/04` runs `lm()/lrtest`; `BJA-5.3` (`Cell 1, 10, 11, 14, 20`) tunes `C` pre-CV without invoking `StandardScaler` and switches `ag1` (`210` rows / `11` repeats) to `ag7` (`136` unique). | **NEW FINDING (HIGH)** |

---

## Exact Live Output Summary (`reproduce.py`)

### 1. Paired Same-Patient RNA-seq Crossover (`n = 46`; All Baseline T1 on Run `125`) & QoL-Adjusted `PASC_fu`
| Gene | Same Flowcell `125 → 125` (`n = 15`) | Cross Flowcell `125 → 129` (`n = 31`) | `PASC_fu` Run `125` Effect (adj. QoL + Age + Sex + BMI + Tube) | `SF-36 QoL` `P` | Same-Flowcell Run `129` (`PASC_fu n=37 vs Ctrl n=45`) |
|---|---:|---:|---:|---:|---:|
| **`HBE1`** | `Δ = -0.12 (P = 0.734)` | **`Δ = -2.25 (P = 4.34e-08)`** | `β = +2.21 (P = 2.98e-07)` | `0.578` | `d = -0.000 (P = 0.999)` |
| **`RNR1` (`MT-RNR1`)** | `Δ = +0.09 (P = 0.824)` | **`Δ = +2.32 (P = 2.30e-07)`** | `β = -2.08 (P = 1.46e-03)` | `0.541` | `d = -0.279 (P = 0.412)` |
| **`POTEE`** | `Δ = -0.32 (P = 0.070)` | **`Δ = -1.31 (P = 2.43e-08)`** | `β = +0.77 (P = 3.79e-04)` | `0.441` | `d = +0.045 (P = 0.798)` |
| **`POTEI`** | `Δ = -0.31 (P = 0.046)` | **`Δ = -1.16 (P = 2.36e-10)`** | `β = +0.64 (P = 4.13e-05)` | `0.317` | `d = -0.082 (P = 0.509)` |
| **`POTEJ`** | `Δ = -0.39 (P = 0.041)` | **`Δ = -1.34 (P = 1.26e-10)`** | `β = +0.72 (P = 3.64e-05)` | `0.319` | `d = -0.103 (P = 0.412)` |
| **`MIR1244-2`** | `Δ = +0.11 (P = 0.566)` | **`Δ = -1.47 (P = 1.05e-13)`** | `β = +1.51 (P = 3.72e-24)` | `0.312` | — |
| **`RPL39`** | `Δ = -0.20 (P = 0.045)` | **`Δ = -1.41 (P = 4.81e-13)`** | `β = +1.12 (P = 2.85e-15)` | `0.409` | — |
| **`RPS18P9`** | `Δ = +0.27 (P = 0.110)` | **`Δ = -1.02 (P = 4.24e-08)`** | `β = +1.25 (P = 6.26e-14)` | `0.527` | — |

### 2. Strict Zero-Leakage Repeated 5-Fold Nested CV (`analysis_group_7`, `NoBatch1`)
| Model (In-Fold Screening + Scaling + Inner CV) | `N (pos/neg)` | Base Rate | AUROC | PR-AUC | PR-AUC Lift | Balanced Acc |
|---|---:|---:|---:|---:|---:|---:|
| `Collection_date` only (L2) | `136 (104/32)` | `0.765` | `0.446` | `0.822` | `+0.057` | `0.472` |
| Demographics only (`Age+Sex+BMI`, L2) | `136 (104/32)` | `0.765` | `0.491` | `0.774` | `+0.009` | `0.546` |
| LipiDex2 Lipidomics only *(randomized, L1)* | `136 (104/32)` | `0.765` | `0.701` | `0.882` | `+0.117` | `0.624` |
| **DIA Proteomics only *(randomized, L1)*** | `136 (104/32)` | `0.765` | **`0.889`** | **`0.962`** | `+0.198` | `0.786` |
| **DIA Proteomics — Calendar Overlap *(L1)*** | `63 (31/32)` | `0.492` | **`0.830`** | **`0.860`** | **`+0.368`** | `0.787` |
| Leukocyte RNA-seq only *(flowcell-confounded, L1)* | `136 (104/32)` | `0.765` | `0.994` | `0.998` | `+0.234` | `0.995` |
| RNA-seq excl. `HBE1`/`RNR1`/`XIST`/`USP32P1` *(L1)* | `136 (104/32)` | `0.765` | `0.992` | `0.998` | `+0.233` | `0.995` |
| Full Multi-Omics *(L1)* | `136 (104/32)` | `0.765` | `0.994` | `0.998` | `+0.234` | `0.986` |

### 3. Batch-Randomized DIA Proteomics Signals That Hold Up (`10` Randomized Plates)

*Note: `PASC_Cohort = 'first'` (`n = 103`) and `'second'` (`n = 52`) are each compared against the **same `44` `noPASC` controls** (shared control group, not independent control cohorts; `PASC_second` reaches `P = 0.0403–0.0459` for 3 of the 4 core proteins).*

| Protein | `M2 β` (`P`, `q27`) | `M3 (+gmed+Date)` | Calendar Overlap | `PASC first / second P` *(shared `44` ctrl)* | `Acute_fu vs HC` | Acute COVID `β` |
|---|---:|---:|---:|---:|---:|---:|
| **`FCN3`** | **`+1.409` (`0.0007`, `0.0070`)** | `+1.289` (`0.0025`) | `+1.176` (`0.0234`) | `0.0014 / 0.0457` | `P = 0.986` | `+0.701` |
| **`C4B`** | **`+0.606` (`0.0009`, `0.0070`)** | `+0.443` (`0.0147`) | `+0.417` (`0.0693`) | `0.0087 / 0.0034` | `P = 0.555` | `-0.464` |
| **`NOTCH3`** | **`+0.268` (`0.0012`, `0.0070`)** | `+0.230` (`0.0075`) | `+0.314` (`0.0075`) | `0.0020 / 0.0459` | `P = 0.534` | `-0.773` |
| **`NRP1`** | **`+0.307` (`0.0013`, `0.0070`)** | `+0.208` (`0.0254`) | `+0.172` (`0.1513`) | `0.0036 / 0.0403` | `P = 0.268` | `+0.827` |
| **`HSPG2`** | `+0.250` (`0.0054`, `0.0225`) | `+0.159` (`0.0993`) | `+0.095` (`0.4223`) | `0.0093 / 0.1136` | `P = 0.237` | `+1.954` |
| **`TF`** | `-0.255` (`0.0007`, `0.0070`) | `-0.238` (`0.0032`) | `-0.290` (`0.0008`) | `0.0000 / 0.6370` | `P = 0.247` | `-0.821` |
| **`HP`** | `-0.337` (`0.0058`, `0.0225`) | `-0.351` (`0.0062`) | `-0.550` (`0.0005`) | `0.0021 / 0.2573` | `P = 0.835` | `+0.828` |
| **`C3`** | `+0.275` (`0.0144`, `0.0484`) | `+0.272` (`0.0346`) | `+0.123` (`0.3760`) | `0.0369 / 0.1420` | `P = 0.523` | `+0.605` |

---

## Specific Questions for Authors and Reviewers

1. **RNA-seq sequencing-run confounding & `POTEE`/`POTEI`/`POTEJ` / classifier validity:** Because all `150/150` primary PASC RNA-seq libraries (`analysis_group_7`) were sequenced on NovaSeq X Plus Run `125` (`227Y3NLT4`) and all `44/44` `noPASC` libraries on Run `129` (`22C2T3LT4`), and because the `PASC_fu` crossover split (`16` vs `33`) demonstrates that `HBE1`, `MT-RNR1`, `POTEE`/`POTEI`/`POTEJ`, and the published `formula_id = 52` / Fig 4C classifier track sequencing run rather than clinical status or `SF-36 QoL`, should the leukocyte RNA-seq DEG claims and RNA-containing classifier be retracted or re-evaluated on a proteomics-only model?
2. **Gene annotation correction (`MT-RNR1` vs `RNA45SN1`) & `HBE1` reporting:** Can the Discussion be corrected to reflect that `biomolecule_id = 37456` (`Entrez 4549`) is mitochondrial 12S rRNA (`MT-RNR1`, `chrM`) rather than nuclear 45S rRNA (`RNA45SN1`, `Entrez 6052`), and can the trace-read profile of top-weighted `#1 HBE1` (`median 2.0 vs 8.0–10.0` raw reads) be documented?
3. **Within-ome BH-FDR correction for plasma lipidomics & unsaturation direction:** When BH-FDR is computed within the `1,729` lipids rather than pooled across `24,868` multi-omic features, `0 / 1,729` lipids remain significant (`min q = 0.0719` on the authors' own `p`-values; `0.1907` under `M2`), and Fig 2H shows a negative NES for `Unsaturation_Level_Very High`. Should the PASC lipidomics result be reported as null (in informative contrast to Acute COVID's `696 / 1,729` altered lipids)?
4. **Reconciling Methods text with deposited code (`edgeR`/`limma-voom`, nested `C` tuning, `StandardScaler`, `ag1` vs `ag7`):** Can the Methods section and Figure 4 legends be aligned with the exact `WFB/X06`, `SIA/04`, and `BJA-5.3` implementation, and can a proteomics-only classifier (`FCN3`, `C4B`, `NOTCH3`, `NRP1`, `ADAMTS2`, etc.) be benchmarked in an independent external Long COVID cohort?

---

## Run

Requires Python 3.10+ (`numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`) and NCBI SRA Toolkit `vdb-dump` (for live Illumina read-header parsing; or pass `--flowcell-tsv`).

```bash
# Fully automatic mode (streams 1.65 GB SQLite DB from MassIVE FTPS into a temp directory and cleans up automatically):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py

# Reuse an existing local copy of Long_Covid_Study_DB.sqlite (avoids re-downloading 1.65 GB):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py \
  --db-path /path/to/Long_Covid_Study_DB.sqlite

# Optional local cache directory (retains DB + GEO/flowcell metadata for fast re-runs):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py \
  --cache-dir /path/to/cache
```
