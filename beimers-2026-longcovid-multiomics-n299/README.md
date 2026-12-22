# Independent Multi-Omics & Sequencing-Batch Audit of Beimers *et al.* (*Scientific Reports*, Oct 2026; `N = 299` Long COVID / PASC)

> **Research use only — not clinical advice.** This audit evaluates technical, statistical, and reproducibility properties of published multi-omics datasets; it does not diagnose, treat, or provide medical guidance for any individual.

- **Target Paper:** Beimers WF, Balnis J, Abou Elhassan SI, Anderson BJ, Overmyer KA, Drake LA, Tiwari A, Patel VJ, Bossardi Ramos R, Feustel PJ, Singer HA, Coon JJ, Jaitovich A. *"Multi-omic analysis of post-acute sequelae of COVID-19 (PASC)."* *Scientific Reports* (Article in Press, accepted 16 Oct 2026, published online 21 Oct 2026; DOI [`10.1038/s41598-026-77064-w`](https://doi.org/10.1038/s41598-026-77064-w)).
- **Public Upstream Data & Code Verified Live:**
  - MassIVE [`MSV000098368`](https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?accession=MSV000098368) (`Long_Covid_Study_DB.sqlite`, `1.65 GB`, auto-fetched via MassIVE FTPS or supplied via `--db-path`)
  - NCBI GEO [`GSE295721`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295721) & SRA BioProject [`PRJNA1256254`](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1256254) (`300` leukocyte RNA-seq runs + raw count matrix)
  - Authors' public analysis code: [`wbeimers/2024_JaitovichLongCOVID_R_Analysis`](https://github.com/wbeimers/2024_JaitovichLongCOVID_R_Analysis) (`master`)
- **Reproduction Script:** [`reproduce.py`](reproduce.py) (standalone live verification, `OMP_NUM_THREADS=1`, `~2` download/SRA workers, peak RSS `< 1.0 GiB`, `rc = 0`, `0 B` stderr, zero raw participant/GSM/SRR IDs emitted).

---

## Plain-English Summary: What Is Confounded by Batch vs. What Is Not Explained by the RNA Batch

Beimers *et al.* profile plasma proteomics (Seer Proteograph DIA LC-MS/MS, `6,972` protein groups), plasma lipidomics (LipiDex2, `1,729` lipids), and peripheral-blood leukocyte RNA-seq (`16,167` transcripts) across `400` deposited plasma samples in SQLite `patient_metadata` across `6` `Cohort` labels (`187` `PASC`, `100` `Acute`, `49` `PASC_fu`, `27` `Healthy`, `20` `Acute_NC`, and `17` `Acute_fu`; `199` unique primary-analysis participants in `analysis_group_7` [`155` PASC vs `44` `noPASC`], plus `32` excluded post-cutoff tube-lot samples). Note also a sample-count discrepancy across deposits: the paper states RNA-seq on `221` samples from `221` individuals, whereas SQLite holds `269` matched RNA samples (`270` distinct `sample_id` entries incl. `NULL`) and GEO holds `300` runs (including `26` undescribed `PASC Trajectory` runs). They report `911` altered proteins, `40` altered lipids, `1,718` altered transcripts, an actin-cytoskeleton `POTEE`/`POTEI`/`POTEJ` RNA-seq signature, and a 9-feature L1 logistic classifier (`0.97 ± 0.027` PR-AUC). **In fairness to the authors**, the paper itself calls the classifier a *"robust exploratory framework"*, explicitly notes twice that it *"needs to be replicated in an independent cohort"* / *"will require future external validation"*, states it is *"better suited to confirming PASC than to excluding it"*, and notes that the groups were sampled at different times after infection (`~6` months vs `~1` year) so features may reflect slow recovery.

Auditing the authors' deposited SQLite database, raw SRA Illumina read headers (`300/300` runs), GEO count matrix (`300/300` columns after repairing `4` 1-character label typos), and GitHub scripts separates **complete leukocyte RNA-seq processing-batch confounding** from **what is not explained by the RNA batch**:

### What Is Not Explained by the RNA Batch (MS Randomization & Single-Site DIA Proteomics)
- **Batch-randomized plasma proteomics & lipidomics (credit):** Both DIA proteomics (`10` plates: $\chi^2 = 0.31, P = 1.0000$) and LipiDex2 lipidomics (`NoBatch1`, `9` plates: $\chi^2 = 1.14, P = 0.9972$) were rigorously randomized across diagnostic groups (note, however, that collection period, storage time, and site were not randomized — only `50/155` `analysis_group_7` PASC samples were collected inside the `noPASC` collection window `2021-04-01` to `2022-08-09`).
- **Pre-analytical tube-lot QC (`Figure S1`, credit):** The authors identified a June-2023 collection-tube lot shift (`PG_change_collection_cutoff = 1`, `n = 32` PASC samples jumping `+0.66 vs -0.05 SD` in platelet and `+1.22 vs -0.17 SD` in hemolysis indices) and excluded those samples from `analysis_group_7`, where platelet (`P = 0.595`) and hemolysis (`P = 0.116`) indices are balanced.
- **Moderate, single-site DIA proteomics signals (not independent replication):** Four core proteins — **`FCN3`** (`M2 +1.409 log2, P = 0.0007, q = 0.0070`; `formula 57` rank `308`), **`C4B`** (`+0.606, P = 0.0009, q = 0.0070`; rank `392`), **`NOTCH3`** (`+0.268, P = 0.0012, q = 0.0070`; rank `555`), and **`NRP1`** (`+0.307, P = 0.0013, q = 0.0070`; rank `311`) — survive `M2`, `M3` (`+ global median + Collection_date`), stay null in `Acute_fu vs Healthy` (`P = 0.268–0.986`), and reach `P < 0.05` in both PASC enrolment waves (`first` `n = 103`, `second` `n = 52`) compared against the **same `44` `noPASC` controls**. **Strength calibration:** because both subsets share one comparison group, **`864 / 6,972` (`12.4%`) of all proteins** pass the exact same `"p < 0.05 in both waves, same sign"` filter (while `722 / 6,972` proteins differ between the two PASC waves at `FDR < 0.05`, though not these four). Splitting the `44` controls into disjoint halves across `400` random splits, both waves pass `p < 0.05` with matching sign in **`68%` (`FCN3`), `63%` (`NRP1`), `60%` (`C4B`), and `36%` (`NOTCH3`)** of splits — consistent across enrolment waves in this single-site cohort, not an independent replication.
- **Classification accuracy without RNA depends sharply on the recipe:** Re-running the **authors' own unscaled L1 recipe** (`C` fixed on all data for ~8 features) yields `PR-AUC = 0.964 (SD 0.026)` with RNA (`AUROC = 0.883`), but drops close to chance **without RNA (`AUROC = 0.586`, `PR-AUC = 0.839` against a `0.765` base rate)**. By contrast, a **re-tuned nested-CV model** (in-fold scaling and inner-CV `C` selection) achieves **`AUROC = 0.889` (`PR-AUC = 0.962`)** on DIA proteomics alone (**`0.830`** in the balanced `49.2%` calendar-overlap window) and **`AUROC = 0.854` (`PR-AUC = 0.945`)** on `Proteins + Lipids + Demo` (`0.804` in the overlap window; external multi-center validation remains required).

### Six Technical & Statistical Findings
1. **100.0% library-preparation and sequencing-batch confounding in leukocyte RNA-seq (`Fisher P = 1.143e-44`):** Unlike the mass-spectrometry tables, SQLite `rawfiles_all` contains **`0` rows for RNA-seq**. Parsing raw Illumina read headers from all `300/300` public `PRJNA1256254` SRA runs (from an **`LH`-prefixed instrument**, whereas GEO states NovaSeq 6000) reveals complete alignment between diagnosis and processing batch (**visible as flowcell `227Y3NLT4` [Run `125`] vs `22C2T3LT4` [Run `129`]**, with sizes `96 + 96 + 108` matching three library plates and differing collection periods): **`150/150` `analysis_group_7` PASC** (`176/176` across all GEO PASC) sit on **Run `125`**, whereas **`44/44` `noPASC`** (`27` Healthy + `17` Acute_fu; `45/45` on GEO) sit on **Run `129`**. The authors' own longitudinal paired set (`analysis_group_2`, `17` pairs) is similarly split (`6` same-batch vs `11` cross-batch follow-ups).
   - **Paired crossover & follow-up split (`n = 46` pairs, all baseline T1 on Run `125`; `PASC_fu n = 49`: `16` Run `125` vs `33` Run `129`):** Across the paper's `1,718` significant transcripts (log2-CPM), **cross-batch follow-ups (`n = 31`) undo `+0.68 [+0.59, +0.77]`** of the PASC-minus-comparison difference while **same-batch follow-ups (`n = 15`) undo `-0.29 [-0.49, -0.09]`** (**difference `+0.97`, `5,000`-shuffle `P = 0.0002`**). On individual named genes, same-batch pairs stay near zero (`HBE1 Δ = -0.12, P = 0.734`; `RNR1 +0.09, P = 0.824`; `MIR1244-2 +0.11, P = 0.566`) while cross-batch pairs shift dramatically (`HBE1 -2.25, P = 4.34e-08`; `RNR1 +2.32, P = 2.30e-07`; `POTEE -1.31`; `POTEI -1.16`; `POTEJ -1.34`; `MIR1244-2 -1.47`; `RPL39 -1.41`; `RPS18P9 -1.02`, all `P <= 4.24e-08`).
   - **Follow-up controls:** The shift persists inside **both** identical tube lots (`PG_cutoff = 0`: `HBE1 P = 5.30e-03`, `MIR1244-2 P = 2.63e-03`; `PG_cutoff = 1`: `HBE1 P = 4.75e-06`, `MIR1244-2 P = 1.35e-13`) and after adjusting for `SF-36 QoL + Age + Sex + BMI + PG_cutoff` (`Run 125` ordinary OLS `P = 7.67e-03` to `1.88e-11`, `HC3` robust SE `P = 1.46e-03` to `3.72e-24`; `SF-36 QoL` ordinary `P = 0.241–0.584`, `HC3 P = 0.312–0.578`). On the exact same `PASC_fu` RNA-batch split (`n = 49`, tube-lot adjusted), **`0 / 6,972` plasma proteins** pass `BH q < 0.05` (`6.2%` at `p < 0.05`), versus **`5,257` transcripts at `FDR < 0.05`**. This shows that the shift follows the batch and not clinical change, interval, or tube lot (noting the follow-up split across batches was not randomized).
   - **Within Run `129` alone (`PASC_fu n = 37` vs `Ctrl n = 45`):** The five named genes **`HBE1`** (`d = -0.000, P = 0.999`), **`RNR1`** (`P = 0.412`), **`POTEE`** (`P = 0.798`), **`POTEI`** (`P = 0.509`), and **`POTEJ`** (`P = 0.412`) show no difference inside Run `129`, so the batch shift accounts for the whole difference at those loci. Other transcripts *do* differ inside Run `129` (`3,534` transcripts at `FDR < 0.05`; **`MIR1244-2 d = -0.542, P = 4.82e-06`** and **`RPL39 d = -0.396, P = 0.003`** differ in the opposite direction to the main comparison, while **`RPS18P9 d = -0.122, P = 0.296`** is null), and **`0.21`** (about a fifth) of the published `1,718`-gene difference remains in Run-`129` follow-ups (`0.49` in the `26` undescribed `PASC Trajectory` samples — noting Run `129` holds `108` libraries, i.e., more than one plate). Overall, the primary leukocyte RNA-seq DEGs **cannot be separated from batch**.
2. **The published classifier primarily tracks the RNA processing batch:**
   - Evaluating the authors' **exact published SQLite `formula_id = 52` weights** (`10` features incl. protein `RGPD3`, zero refitting, raw uncentered linear score) shows **`93.0%`** of the `PASC`-minus-`noPASC` gap comes from the four RNA features (`HBE1` `51.4%`, `RNR1` `32.4%`). On all `n = 45` `PASC_fu` samples (`10` of which were in the `analysis_group_1` fitting set), Run `125` (`n = 14`, mean `+0.364`) separates from Run `129` (`n = 31`, mean `-0.239`, vs `noPASC = -0.361`) at **`Batch AUROC = 0.9470` (`t = +7.00, P = 6.13e-08`)**; on the **`35 / 45` truly held-out `PASC_fu` samples not used in fitting (`9 vs 26`), `Batch AUROC = 0.9701` (`t = +7.32, P = 3.16e-07`)**. In paired follow-ups, the stored score drops by **`110%`** of the PASC-minus-noPASC gap across batches versus **`0%`** within the same batch. *(Note: subtracting the `ag1` training mean shifts all group means by a constant `-0.100` without changing differences or AUROC.)*
   - Refitting the **9-feature Fig 4C panel** on `analysis_group_7` classifies `13/14 (92.9%)` Run-`125` `PASC_fu` as PASC vs `11/31 (35.5%)` Run-`129` (`Batch AUROC = 0.9309, Fisher P = 3.56e-04`; pre-cutoff tube lot `PG_cutoff = 0`: `5/5` vs `2/5`, `AUROC = 0.9200`), driven entirely by the `4` RNA features (`AUROC = 0.9309, P = 7.54e-05`) while the `5` non-RNA features show no batch bias (`AUROC = 0.5945, P = 0.321`).
   - After repairing `4` 1-character label mismatches between GEO count columns and GEO titles (`300/300` matched), a full-transcriptome L1 RNA-seq model trained on `PASC(125) vs Ctrl(129)` classifies **`16/16 (100.0%)`** Run-`125` `PASC_fu` as PASC vs **`0/37 (0.0%)`** Run-`129` `PASC_fu` and **`0/26 (0.0%)`** Run-`129` `PASC Trajectory` (**`Batch AUROC = 1.0000`**).
3. **Top classifier feature `#1 HBE1` is omitted from text, and `#2 RNR1` has a symbol collision (`MT-RNR1` vs nuclear 45S cluster `RNR1`):**
   - **`#1 HBE1`** (`biomolecule_id = 21322`, `standardized_name = '3046'`, embryonic globin, largest weight in Fig 4C) has zero mentions in the text and sits at trace raw counts (`median 2.0` on Run `129` vs `8.0–10.0` on Run `125`).
   - **`#2 RNR1`** (`biomolecule_id = 37456`): the paper (p. 17) describes the nuclear 45S cluster gene that shares the symbol `RNR1` (`NCBI Gene 6052`, *"RNA, ribosomal 45 S cluster 1"*), whereas **the counted gene is `NCBI Gene 4549`, `MT-RNR1` (`chrM` mitochondrial 12S rRNA)** (`median 28.5–30.5` raw reads on Run `125` vs `100.0–176.0` on Run `129`).
4. **Lipids (`40` reported PASC lipids): pooled BH is valid for the pooled list and does not depend on RNA, but the lipid-specific FDR is nearer `15%–25%` than `5%`:**
   - `SIA/04_SIA_pvalues_STAT_Models.R` ran a single pooled BH-FDR across all `24,868` features (`2,669` pooled hits, cutoff `p <= 0.00537`; Fig 2D–F plot all `24,868` features on one adjusted axis, though pooling is not stated in words).
   - **None of the `40` lipids passes a `5%` FDR computed within lipidomics (`0 / 1,729`, smallest within-lipid `q = 0.0719`)**, whereas **`4` pass `10%`**, **`29` pass `20%`**, and `243 / 1,729` have `p < 0.05` (`86` expected). Crucially, **removing RNA completely (pooling proteins and lipids only, `n = 8,701`) still yields `40` lipids** (and `920` proteins) — so RNA hits did not create the `40` lipids. The pooled procedure is valid for the pooled list, but loses a lipid-specific `5%` guarantee: with Storey $\pi_0 \approx 0.59$ inside lipidomics, the lipid-specific false-discovery rate among the `40` is nearer **`14%–23%` (`15%–25%`)** than `5%`. Under batch/QC-adjusted `M2` (`n = 140`), `0 / 1,729` pass `q < 0.05` (`min q = 0.1907`), compared with **`637` within lipids / `673` pooled** in the authors' own Acute COVID vs Healthy `formula = 43` (`696` under `M2`). Moreover, the Results text (*"highly unsaturated lipids were enriched in PASC"*, p. 11) contrasts with Fig 2H (`Unsaturation_Level_Very High` is the sole negative bar) and the authors' own `formula = 57` effects (`Very High` mean `-0.068` vs `+0.115` for other annotated lipids, `MWU P = 1.25e-08`; phospholipid `M2` PUFA vs SFA gradient `P = 0.462`).
5. **PR-AUC base-rate context:** Although the authors disclosed the `0.76` prevalence and demographics baseline (`0.78 ± 0.072`), `PR-AUC` should be read alongside the `0.765` base rate and `AUROC` (e.g., `Collection_date` alone gives `PR-AUC = 0.822` despite `AUROC = 0.446`, and shuffled labels yield `PR-AUC ~ 0.80`).
6. **Code-vs-Methods discrepancies in `wbeimers/2024_JaitovichLongCOVID_R_Analysis`:**
   - *RNA-seq pipelines:* **The Methods describe two RNA pipelines (`edgeR`/`limma-voom` in the RNA paragraph and `lm()` in the statistics paragraph) and GEO states a third (`DESeq2 rlog`); the deposited code (`WFB/X06`, `SIA/04`) and SQLite database follow the `lm()` route on raw `log2(Counts)` (`0 → 0`, verified `max |diff| = 0.00e+00`) without library-size normalization.**
   - *ML tuning & cohorts:* `BJA-5.3` selects `C` once on all data (vs *"at each training fold"*, p. 8) without invoking `StandardScaler` (though re-running their recipe reproduces `PR-AUC = 0.964–0.971`), and Fig 4B/E/F & `formula_id = 52` (`10` features incl. protein `RGPD3`) reflect `analysis_group_1` (`210` rows / `199` patients / `11` repeat `PASC_fu` rows) while `BJA-5.3` uses `analysis_group_7` (`136` unique complete-case patients).

---

## Verbatim Disclosure Audit: What Authors Disclosed vs. What Is Newly Verified

| Audit Item | Author Disclosure in Paper / Code | Independent Verification Finding | Triage |
|---|---|---|---|
| **MS plate randomization** | Methods p. 4: *"randomized into 10 batches of 40"* | Verified: DIA `10` plates $\chi^2 = 0.31, P = 1.0000$; LipiDex2 `NoBatch1` `9` plates $\chi^2 = 1.14, P = 0.9972$. Collection period was not randomized (`50/155` PASC in `noPASC` window). | **CREDIT + CONTEXT** |
| **June-2023 collection-tube QC cutoff** | Methods / `Figure S1`: excluded `32` post-cutoff PASC samples | Verified essential: post-cutoff jumps `+0.66` platelet & `+1.22` hemolysis SD; `ag7` balanced (`P = 0.595 / 0.116`). | **CREDIT** |
| **Prevalence (`0.76`), hedges & external validation** | Fig 4B/D & Discussion: disclosed `0.76` base rate, demo `0.78 ± 0.072`, *"exploratory framework"*, *"needs to be replicated in an independent cohort"*, sampling-time difference | Disclosed accurately; adding AUROC and per-ome nested CV clarifies that the published recipe without RNA drops to `AUROC = 0.586` while a re-tuned proteomics model reaches `0.889` (`0.830` overlap). | **CREDIT + CONTEXT** |
| **DIA proteomics (`FCN3`, `C4B`, `NOTCH3`, `NRP1`)** | Results p. 11 & Discussion p. 18: highlighted `FCN3` | **Not explained by RNA batch (moderate, single-site):** survive `M2`/`M3` and both PASC waves vs the **same `44` controls** (`864/6,972 = 12.4%` of all proteins pass this filter; ranks `308–555`; disjoint control-half replication `68%`/`60%`/`36%`/`63%`). | **MODERATE / SINGLE-SITE** |
| **RNA-seq `100.0%` processing-batch confounding** | **Undisclosed** (`0` RNA rows in `rawfiles_all`; zero run/flowcell mentions in PDF; GEO states NovaSeq 6000) | **`150/150` PASC on Run `125` vs `44/44` `noPASC` on Run `129` (`P = 1.143e-44`)** on an `LH`-prefixed instrument; cross-batch pairs undo `0.68 [0.59, 0.77]` vs same-batch `-0.29` (`P = 0.0002`); `0/6,972` proteins vs `5,257` transcripts shift on the `PASC_fu` split; `ag2` mixes `6` same vs `11` cross pairs. | **NEW FINDING (CRITICAL)** |
| **Published classifier follows RNA batch** | **Undisclosed** (no `PASC_fu` transfer test reported) | `formula_id = 52` (`93.0%` of gap from `4` RNA features) separates `PASC_fu` by batch at **`AUROC = 0.9470`** all `45` and **`0.9701`** on the **`35/45` not used in fitting**; 9-feature panel `0.9309` (`5` non-RNA `0.5945`); whole-transcriptome `16/16` vs `0/37` & `0/26`. | **NEW FINDING (CRITICAL)** |
| **`#1 HBE1` omitted; `#2 RNR1` symbol collision** | `HBE1`: `0` mentions; `RNR1` (p. 17): describes nuclear 45S cluster `RNR1` (`NCBI Gene 6052`) | `HBE1` (`Entrez 3046`) sits at `2.0 vs 8.0–10.0` median raw reads; counted `RNR1` (`biomolecule_id = 37456`) is **`NCBI Gene 4549`, `MT-RNR1`** (`chrM` 12S rRNA). | **NEW FINDING (HIGH)** |
| **Lipidomics within-ome FDR & unsaturation** | Fig 2D–F plot `24,868` features together; prose states `40` lipids & *"highly unsaturated lipids enriched"* | `0/1,729` pass `5%` within-lipid FDR (`min q = 0.0719`; `4` at `10%`, `29` at `20%`; removing RNA still gives `40` pooled with proteins; lipid-specific FDR `~14%–23%`). `Very High` unsaturation mean effect is `-0.068` vs `+0.115` (`P = 1.25e-08`, matching Fig 2H). | **CALIBRATION + TEXT-FIG MISMATCH** |
| **Methods vs. code & deposit counts** | Methods describe `edgeR/voom` and `lm()`, GEO `DESeq2`; paper states `221` RNA samples | Code/DB use `lm()` on raw `log2(Counts)` (`0 → 0`), pre-CV `C` without `StandardScaler`, `ag1` (`210` rows / `11` repeats) vs `ag7`; `400` DB rows (`6` cohorts incl. `20` `Acute_NC`), `269` DB / `300` GEO RNA samples. | **NEW FINDING (HIGH)** |

---

## Exact Live Output Summary (`reproduce.py`)

### 1. Paired Same-Patient RNA-seq Crossover (`n = 46`; All Baseline T1 on Run `125`), Adjusted `PASC_fu`, & Within Run `129`
| Gene | Same Batch `125 → 125` (`n = 15`) | Cross Batch `125 → 129` (`n = 31`) | `PASC_fu` Run `125` `β` (`OLS P` / `HC3 P`) | `SF-36 QoL P` (`OLS / HC3`) | Inside Run `129` (`PASC_fu 37 vs Ctrl 45`) |
|---|---:|---:|---:|---:|---:|
| **`HBE1`** | `Δ = -0.12 (0.734)` | **`Δ = -2.25 (4.34e-08)`** | `+2.21 (4.32e-07 / 2.98e-07)` | `0.436 / 0.578` | `d = -0.000 (0.999)` |
| **`RNR1` (`MT-RNR1`)** | `Δ = +0.09 (0.824)` | **`Δ = +2.32 (2.30e-07)`** | `-2.08 (1.11e-04 / 1.46e-03)` | `0.584 / 0.541` | `d = -0.279 (0.412)` |
| **`POTEE`** | `Δ = -0.32 (0.070)` | **`Δ = -1.31 (2.43e-08)`** | `+0.77 (7.67e-03 / 3.79e-04)` | `0.361 / 0.441` | `d = +0.045 (0.798)` |
| **`POTEI`** | `Δ = -0.31 (0.046)` | **`Δ = -1.16 (2.36e-10)`** | `+0.64 (7.66e-04 / 4.13e-05)` | `0.246 / 0.317` | `d = -0.082 (0.509)` |
| **`POTEJ`** | `Δ = -0.39 (0.041)` | **`Δ = -1.34 (1.26e-10)`** | `+0.72 (4.27e-04 / 3.64e-05)` | `0.241 / 0.319` | `d = -0.103 (0.412)` |
| **`MIR1244-2`** | `Δ = +0.11 (0.566)` | **`Δ = -1.47 (1.05e-13)`** | `+1.51 (1.88e-11 / 3.72e-24)` | `0.344 / 0.312` | **`d = -0.542 (4.82e-06)`** *(opposite sign)* |
| **`RPL39`** | `Δ = -0.20 (0.045)` | **`Δ = -1.41 (4.81e-13)`** | `+1.12 (2.73e-08 / 2.85e-15)` | `0.402 / 0.409` | **`d = -0.396 (0.003)`** *(opposite sign)* |
| **`RPS18P9`** | `Δ = +0.27 (0.110)` | **`Δ = -1.02 (4.24e-08)`** | `+1.25 (3.22e-08 / 6.26e-14)` | `0.446 / 0.527` | `d = -0.122 (0.296)` |

### 2. Strict Zero-Leakage Nested 5-Fold CV & Published Unscaled Recipe (`analysis_group_7`, `NoBatch1`)
| Model | `N (pos/neg)` | Base Rate | AUROC | PR-AUC | PR-AUC Lift | Balanced Acc |
|---|---:|---:|---:|---:|---:|---:|
| `Collection_date` only (nested L2) | `136 (104/32)` | `0.765` | `0.446` | `0.822` | `+0.057` | `0.472` |
| Demographics only (`Age+Sex+BMI`, nested L2) | `136 (104/32)` | `0.765` | `0.491` | `0.774` | `+0.009` | `0.546` |
| **Authors' own unscaled L1 recipe — Without RNA (`nz=8`)** | `136 (104/32)` | `0.765` | **`0.586`** | `0.839` *(SD `0.048`)* | `+0.074` | — |
| **Authors' own unscaled L1 recipe — With RNA (`nz=7`)** | `136 (104/32)` | `0.765` | `0.883` | `0.964` *(SD `0.026`)* | `+0.199` | — |
| LipiDex2 Lipidomics only *(randomized, nested L1)* | `136 (104/32)` | `0.765` | `0.701` | `0.882` | `+0.117` | `0.624` |
| **Proteins + Lipids + Demo (no RNA, nested L1)** | `136 (104/32)` | `0.765` | **`0.854`** | **`0.945`** | `+0.181` | `0.801` |
| **Proteins + Lipids + Demo — Calendar Overlap (nested L1)** | `63 (31/32)` | `0.492` | **`0.804`** | **`0.840`** | `+0.348` | `0.768` |
| **DIA Proteomics only *(randomized, nested L1)*** | `136 (104/32)` | `0.765` | **`0.889`** | **`0.962`** | `+0.198` | `0.786` |
| **DIA Proteomics — Calendar Overlap *(nested L1)*** | `63 (31/32)` | `0.492` | **`0.830`** | **`0.860`** | **`+0.368`** | `0.787` |
| Leukocyte RNA-seq only *(batch-confounded, nested L1)* | `136 (104/32)` | `0.765` | `0.994` | `0.998` | `+0.234` | `0.995` |
| RNA-seq excl. `HBE1`/`RNR1`/`XIST`/`USP32P1` *(nested L1)* | `136 (104/32)` | `0.765` | `0.992` | `0.998` | `+0.233` | `0.995` |
| Full Multi-Omics *(nested L1)* | `136 (104/32)` | `0.765` | `0.994` | `0.998` | `+0.234` | `0.986` |

### 3. Batch-Randomized DIA Proteomics Not Explained by the RNA Batch (`10` Plates)

*Baseline context: `864 / 6,972` (`12.4%`) of all proteins pass `p < 0.05` in both PASC waves with matching sign against the **same `44` controls** (`722 / 6,972` differ between waves at `FDR < 0.05`). Disjoint control-half replication (`400` splits): `FCN3` `68%`, `NRP1` `63%`, `C4B` `60%`, `NOTCH3` `36%`.*

| Protein (`formula 57` rank) | `M2 β` (`P`, `q27`) | `M3 (+gmed+Date)` | Calendar Overlap | `PASC first / second P` *(shared `44` ctrl)* | `Acute_fu vs HC` | Acute COVID `β` |
|---|---:|---:|---:|---:|---:|---:|
| **`FCN3`** (`#308`) | **`+1.409` (`0.0007`, `0.0070`)** | `+1.289` (`0.0025`) | `+1.176` (`0.0234`) | `0.0014 / 0.0457` | `P = 0.986` | `+0.701` |
| **`C4B`** (`#392`) | **`+0.606` (`0.0009`, `0.0070`)** | `+0.443` (`0.0147`) | `+0.417` (`0.0693`) | `0.0087 / 0.0034` | `P = 0.555` | `-0.464` |
| **`NOTCH3`** (`#555`) | **`+0.268` (`0.0012`, `0.0070`)** | `+0.230` (`0.0075`) | `+0.314` (`0.0075`) | `0.0020 / 0.0459` | `P = 0.534` | `-0.773` |
| **`NRP1`** (`#311`) | **`+0.307` (`0.0013`, `0.0070`)** | `+0.208` (`0.0254`) | `+0.172` (`0.1513`) | `0.0036 / 0.0403` | `P = 0.268` | `+0.827` |
| **`HSPG2`** | `+0.250` (`0.0054`, `0.0225`) | `+0.159` (`0.0993`) | `+0.095` (`0.4223`) | `0.0093 / 0.1136` | `P = 0.237` | `+1.954` |
| **`TF`** | `-0.255` (`0.0007`, `0.0070`) | `-0.238` (`0.0032`) | `-0.290` (`0.0008`) | `0.0000 / 0.6370` | `P = 0.247` | `-0.821` |
| **`HP`** | `-0.337` (`0.0058`, `0.0225`) | `-0.351` (`0.0062`) | `-0.550` (`0.0005`) | `0.0021 / 0.2573` | `P = 0.835` | `+0.828` |
| **`C3`** | `+0.275` (`0.0144`, `0.0484`) | `+0.272` (`0.0346`) | `+0.123` (`0.3760`) | `0.0369 / 0.1420` | `P = 0.523` | `+0.605` |

---

## Specific Questions for Authors and Reviewers

1. **Batch-aware re-analysis of leukocyte RNA-seq and classifier:** Because all `150/150` primary PASC RNA-seq libraries (`analysis_group_7`) sit on Run `125` (`227Y3NLT4`) and all `44/44` `noPASC` libraries on Run `129` (`22C2T3LT4`), because cross-batch paired follow-ups undo `68%` of the published transcript difference (`P = 0.0002`), and because `formula_id = 52` separates the `35` held-out follow-ups by batch at `AUROC = 0.970`, could the authors publish a batch-aware re-analysis (including library plate / extraction / run metadata) and benchmark a non-RNA proteomics-plus-lipidomics classifier?
2. **Gene annotation clarification (`MT-RNR1` vs nuclear `RNR1`) & `HBE1`:** Can the Discussion be clarified to note that the counted `RNR1` feature (`biomolecule_id = 37456`, `NCBI Gene 4549`) is mitochondrial 12S rRNA (`MT-RNR1`) rather than the nuclear 45S cluster gene sharing the symbol `RNR1` (`NCBI Gene 6052`), and can the trace-read profile of `#1 HBE1` (`median 2.0 vs 8.0–10.0` raw reads) be documented?
3. **Within-lipidomics FDR and unsaturation text vs. Fig 2H:** Given that `0/1,729` lipids pass a within-lipidomics `5%` FDR (`min q = 0.0719`; `4` at `10%`, `29` at `20%`, estimated lipid-specific FDR `~14%–23%`) and `Unsaturation_Level_Very High` is negative in both Fig 2H and `formula = 57` (`-0.068 vs +0.115, P = 1.25e-08`), could the lipidomics text note the pooled cross-ome FDR procedure and align the unsaturation statement with Fig 2H?
4. **Reconciling Methods, GEO metadata, and sample counts:** Can the Methods (`edgeR/voom` vs `lm()`), GEO (`NovaSeq 6000` / `DESeq2 rlog`), Fig 4 labels (`analysis_group_1` vs `analysis_group_7`), and sample counts (`221` stated vs `269` SQLite / `300` GEO incl. `26` `PASC Trajectory`, plus `20` `Acute_NC` rows) be reconciled?

---

## Run

Requires Python 3.10+ (`numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`) and NCBI SRA Toolkit `vdb-dump` (for live Illumina read-header parsing; or pass `--flowcell-tsv`).

```bash
# Fully automatic mode (streams 1.65 GB SQLite DB from MassIVE FTPS + 300 SRA headers into a temp directory and cleans up automatically):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py

# Reuse an existing local copy of Long_Covid_Study_DB.sqlite (avoids re-downloading 1.65 GB):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py \
  --db-path /path/to/Long_Covid_Study_DB.sqlite

# Optional local cache directory (retains DB + GEO/flowcell metadata for fast re-runs):
OMP_NUM_THREADS=1 python beimers-2026-longcovid-multiomics-n299/reproduce.py \
  --cache-dir /path/to/cache
```
