# John et al. (2026) — Long COVID Potassium-Channel Drug Repurposing (`PMC13790015` / `js-iob/John_CovRec_longCovid`)

- **Publication:** John et al., *Frontiers in Bioinformatics* (Nov 2026), [`PMC13790015`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13790015/), BioProject `PRJNA1184005` (merged with two public cohorts, total `N = 132`: `62` recovered vs `70` Long COVID).
- **Author Code Repository:** [`github.com/js-iob/John_CovRec_longCovid`](https://github.com/js-iob/John_CovRec_longCovid) (`CocRec_vs_LC_processing_and_analysis_032626.R`, `Functional_enrichment_analysis_041026.R`, `WGCNA_to_network.R`).
- **Public Upstream Data (Auto-Downloaded Live, `~5 s`):** `PMC13790015` open-access JATS XML, all three GitHub R scripts, and the independent ME/CFS whole-blood RNA-seq cohort from [`uab-cgds-worthey/mecfs-cohort-analysis`](https://github.com/uab-cgds-worthey/mecfs-cohort-analysis) (`N = 29`, Zenodo `17612946`).

---

## Plain-English Summary

John et al. (*Frontiers in Bioinformatics*, Nov 2026) merged three blood RNA-sequencing cohorts (`N = 132`) and reported seven dysregulated potassium-channel genes (`KCNH4`, `KCNJ12`, `KCNG3`, `KCNN3`, `KCNA6`, `KCNJ10`, `KCTD4`), nominating the potassium-channel blocker **dalfampridine (4-aminopyridine)** as a repurposed therapy for Long COVID. Direct inspection of the authors' own public GitHub R scripts and published tables reveals four stacked analytical defects: (1) the pipeline passes the disease label into `ComBat_seq(..., group=group, full_mod=TRUE)` across three imbalanced studies and then fits `DESeq2(~condition)` without a batch term—a known double-dipping error that inflates false positives; (2) differential expression filters strictly on **raw unadjusted `pvalue <= 0.05`** (the adjusted column `padj` never appears in the script) and pathway enrichment (`gseGO` and `gseKEGG`) explicitly sets **`pAdjustMethod = "none"`**; (3) the headline drug hit **dalfampridine** in Table 2 has a reported `FDR_q_nlog10 = 0.0955`, which corresponds to a true false discovery rate of **`q = 10^(-0.0955) = 0.8026` (`80.3%` FDR — completely non-significant)**, while lenalidomide is misannotated with mode of action `"Carcinogen"`; and (4) five of the seven claimed potassium channels are essentially unexpressed in independent human whole-blood RNA-seq (`0%` of samples `>= 1 CPM`, median `<= 0.13 CPM`). *(Methodological audit only — not clinical or medical advice.)*

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - `CocRec_vs_LC_processing_and_analysis_032626.R` runs `ComBat_seq(countdata, batch=batch, group=group, full_mod=TRUE)` followed by `DESeq2(design = ~condition)` omitting batch, and selects DEGs via `res_x$pvalue <= 0.05` with zero reference to `padj`.
  - `Functional_enrichment_analysis_041026.R` hardcodes `pAdjustMethod = "none"` in both `gseGO` and `gseKEGG`, and `WGCNA_to_network.R` runs WGCNA and a second `DESeq2` fit exclusively on the pre-filtered unadjusted-p DEG count table.
  - Table 2 of `PMC13790015` prints `Dalfampridine` with `FDR_q_nlog10 = 0.0955` (`q = 0.8026`) and `Lenalidomide` with `Mode of action = "Carcinogen"`.
  - In independent whole-blood RNA-seq (`Worthey`, `N = 29`), `5 / 7` claimed `KCN*` channels (`KCNH4`, `KCNJ12`, `KCNG3`, `KCNJ10`, `KCTD4`) have `0.0%` of samples at `>= 1 CPM` (median `0.00–0.13 CPM`), while the only two channels with `>= 1 CPM` in any samples (`KCNN3` `13.8%`, `KCNA6` `93.1%`) are null and opposite in sign (`-0.442, p = 0.118`; `-0.183, p = 0.509`).
- **Remains open (not established by this check):**
  - This audit inspects the authors' published R scripts, tables, and an independent ME/CFS whole-blood dataset rather than re-quantifying the raw `PRJNA1184005` FASTQs from scratch; re-running `DESeq2(~batch + condition)` with Benjamini–Hochberg `padj < 0.05` and leukocyte-composition adjustment on the original counts would establish whether any non-`KCN` transcripts survive proper batch control.
  - Absence of a credible blood-transcriptomic signal for `KCN*` channels does not independently test whether central nervous system potassium-channel modulation could affect a specific neurological symptom in a randomized trial.

## Specific Questions for Authors / Reviewers

1. **Batch modeling and FDR control:** How many genes—and how many of the seven `KCN*` channels—survive `DESeq2(design = ~batch + condition)` on raw unadjusted counts (without passing `group` into `ComBat_seq`) under Benjamini–Hochberg `padj < 0.05`, and how many `gseGO`/`gseKEGG` pathways survive with `pAdjustMethod = "BH"`?
2. **Dalfampridine cMAP significance (`q = 0.803`):** Because `FDR_q_nlog10 = 0.0955` equals `FDR q = 0.8026`, why was dalfampridine highlighted as a top Connectivity Map repurposing candidate, and why is lenalidomide annotated with `Mode of action = "Carcinogen"` in Table 2?
3. **Blood expression floor:** What are the raw (pre-ComBat) read counts and CPM distributions of `KCNH4`, `KCNJ12`, `KCNG3`, `KCNJ10`, and `KCTD4` across the three merged cohorts, and do the apparent differences originate from one cohort or from low-count variance distortion?
4. **Cell-type composition:** Were whole-blood versus PBMC leukocyte proportions checked across the three merged cohorts (`5 vs 11`, `6 vs 7`, `51 vs 52`), given that `design = ~condition` omits age, sex, and cell-type covariates?

---

## Exact Numbers & Reproduction

### 1. Live-Parsed Table 1 (`KCN*` Channels) & Independent Whole-Blood Check (`Worthey`, `N = 29`)

| Gene | `PMC13790015` `log2FC` | `PMC13790015` Raw `p` (No FDR) | Worthey Blood Median CPM | Worthey `% >= 1 CPM` | Worthey Batch-Adj `log2FC` (`p`) |
|---|---:|---:|---:|---:|---:|
| `KCNH4` | `+1.292` | `3.59e-6` | `0.134` | **`0.0%`** | `+0.184` (`0.0026`)* |
| `KCNJ12` | `+1.677` | `0.00191` | `0.067` | **`0.0%`** | `-0.037` (`0.7792`) |
| `KCNG3` | `+1.787` | `0.03089` | `0.038` | **`0.0%`** | `+0.082` (`0.0133`)* |
| `KCNN3` | `+0.651` | `0.03441` | `0.479` | `13.8%` | `-0.442` (`0.1176`) *(opposite sign)* |
| `KCNA6` | `+0.814` | `0.04806` | `2.164` | `93.1%` | `-0.183` (`0.5087`) *(opposite sign)* |
| `KCNJ10` | `-1.270` | `0.00116` | `0.087` | **`0.0%`** | `+0.072` (`0.5428`) |
| `KCTD4` | `-1.051` | `0.03132` | `0.000` | **`0.0%`** | `-0.028` (`0.4816`) |

*\*Nominal fluctuations near the zero-expression floor (`0.04–0.13 CPM`, `0.0%` of samples `>= 1 CPM`).*

### 2. Table 2 cMAP Audit (`PMC13790015`)
- **`Dalfampridine` (`BRD-K22482860`):** Listed `FDR_q_nlog10 = 0.0955` → **`FDR q = 10^(-0.0955) = 0.8026` (`80.3%` false discovery rate; `NCS = -0.9713`)**.
- **`Lenalidomide` (`BRD-A17883755`):** Listed `Mode of action = "Carcinogen"`.

### Run

```bash
python john-2026-kcn-repurposing/reproduce.py
# Optional: --cache-dir /path/to/cache
```
