# Hunter et al. (2025 & Aug 2026) — Oxford BioDynamics EpiSwitch / Orion 3D-Genome ME/CFS Audit

- **Publications:**
  - **2025 Blood Test:** Hunter et al., *Journal of Translational Medicine* (2025) 23:1048, DOI [`10.1186/s12967-025-07203-w`](https://doi.org/10.1186/s12967-025-07203-w) ([`PMC12506310`](https://pmc.ncbi.nlm.nih.gov/articles/PMC12506310/))
  - **Aug 22, 2026 5-Disease Follow-Up:** Hunter, Akoulitchev & Pchejetski, *Journal of Translational Medicine* (2026), DOI [`10.1186/s12967-026-08874-9`](https://doi.org/10.1186/s12967-026-08874-9) ([`PMC13540934`](https://pmc.ncbi.nlm.nih.gov/articles/PMC13540934/))
- **Public Upstream Data (Auto-Downloaded Live, `~4 s`):** Full-text JATS XMLs of `PMC12506310` & `PMC13540934` (NCBI PMC OA S3 / E-utilities / EuropePMC), 2025 Figure 2 + `MOESM3–7_ESM.xlsx`, 2026 `MOESM1–5_ESM.xlsx`, and NCBI RefSeq `GRCh38.p14` primary-assembly autosomal protein-coding gene spans (`n = 18,970`). Raw microarray intensities, sample-level source/split labels, code, and the 200-marker list were withheld in both papers.

---

## Plain-English Summary

Oxford BioDynamics published a 2025 *Journal of Translational Medicine* study claiming a `95.7%` accurate (`66/69`) 3D-genome blood test (`EpiSwitch`) for ME/CFS, followed in August 2026 by a 5-disease `Orion` paper proposing shared 3D-genome hubs across ME/CFS, Long COVID, PTSD, MS, and RA. Checking the published tables and supplements directly reveals two severe study-design problems: in the 2025 test, **every ME/CFS patient (`47/47`) came from the LSHTM Biobank while `67.2%` of healthy controls (`41/61`) came from Oxford BioDynamics' own repository (`p = 8.28e-15`)**, alongside an **`8.64×` sex imbalance** (`83.0%` vs `36.1%` female) and `5` marker clusters on the X chromosome — so under the integer-matched split (`20 = 16 + 4`; `41 = 41`), a zero-biology `"from LSHTM = patient"` rule scores **`65/69` (`94.2%`, `p = 1.000` vs EpiSwitch)**, and under *any* split at least `25/45` validation controls come from the zero-case OBD repository. The 2026 follow-up adds **zero new clinical blood samples**, double-counts the 2025 validation subset (`108 → 177`), re-uploads the 2025 supplement verbatim (`861/861` identical cells), shows **`0/10` cross-disease overlaps above chance**, selects unusually long genes (`3.44×` genome median, `p = 4.23 × 10⁻²²⁷`), and highlights `10` "shared hubs" of which **`0/10` actually appear in ME/CFS Orion**. Because raw intensities and code were withheld, this check cannot test whether any true biological signal lies underneath, but shows that neither published paper validates an ME/CFS diagnostic or shared hub architecture.

## What Is Verified vs. What Remains Open

- **Verified directly from public files:**
  - **2025 paper (`PMC12506310`):** Table 1 biobank collinearity is `47/47` LSHTM cases vs `20/61` LSHTM and `41/61` OBD controls (`OR = ∞, Fisher p = 8.28e-15`), with sex `39/47 (83.0%)` vs `22/61 (36.1%)` female (`OR = 8.64, p = 8.74e-07`) and `5` red marker clusters on `chrX` in Figure 2. Under the inferred integer-matched split, `"Source == LSHTM"` scores `65/69 (94.2%)` vs EpiSwitch's `66/69 (95.7%, p = 1.000)`; under *any* split, `25–41/45` Table 2 controls must come from OBD (`p ≤ 8.50e-07`).
  - **2026 follow-up (`PMC13540934`):** Methods double-counts `47 + 61` plus `24 + 45` (`108 → 177`); `2026 MOESM3` matches `2025 MOESM4` on **`861/861 (100.00%)`** cells; `0/10` disease pairs exceed uniform random overlap (`min hypergeom p = 0.237`); every Orion gene set is `2.9–4.2×` longer than the RefSeq `GRCh38.p14` median (`Merged 5-disease p = 4.23 × 10⁻²²⁷`); and **`0/10`** headline "shared hubs" appear in ME/CFS Orion.
- **Remains open (not established by this check):**
  - Because raw array intensities, sample-level split/source labels, model code, and the 200-marker list were withheld in both publications, this audit cannot re-train the classifier, test same-biobank/sex-matched performance, or rule out residual biological signal in fresh matched cohorts.

## Specific Questions for Authors / Reviewers

1. **Same-biobank, sex-matched accuracy (2025):** Which specific controls (`LSHTM` vs `OBD`, and male vs female) were placed in Training (`n = 16`), Internal Test (`n = 4`), and Independent Validation (`n = 41`), and what is the classifier's accuracy when trained and tested strictly within same-biobank, sex-matched samples without `chrX` markers?
2. **Pre-split normalization & batch correction (2025):** Were quantile normalization and `ComBat` applied across the combined cohort before `createDataPartition`, and how does validation performance change when all preprocessing parameters are fit strictly inside training folds?
3. **Sample-size accounting & recycled supplement (2026):** Will the authors correct the Methods text describing the `24 + 45` validation subset of the `47 + 61` 2025 cohort as a *"separate independent validation cohort"*, and clarify why `2026 MOESM3` is cell-for-cell identical (`861/861`) to `2025 MOESM4`?
4. **Gene-length confounding & hub attribution (2026):** Given that `0/10` pairwise disease overlaps exceed random expectation and `0/10` headline hubs (`RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, `CSMD1`, `PIK3C3`, `HLA-DQA2`, `STAT1`, `EGFR`) are present in ME/CFS Orion, what remains of the 5-disease network claims after controlling for gene length?

---

## Exact Numbers & Reproduction

### Part A — 2025 Blood Test (`PMC12506310`)

| Characteristic (`PMC12506310` Table 1) | ME/CFS (`N = 47`) | Control (`N = 61`) | Exact Test |
|---|---:|---:|---|
| **Sample Source: LSHTM Biobank** | **`47 / 47` (`100.0%`)** | `20 / 61` (`32.8%`) | **`OR = ∞, Fisher p = 8.28e-15`** |
| **Sample Source: OBD Repository** | `0 / 47` (`0.0%`) | **`41 / 61` (`67.2%`)** | — |
| **Biological Sex: Female** | **`39 / 47` (`83.0%`)** | `22 / 61` (`36.1%`) | **`OR = 8.64, Fisher p = 8.74e-07`** |

- **Two-branch split audit (Table 2, `N = 69`):** Because the paper does not state which controls entered validation, assigning `20` LSHTM controls to Train/Test and `41` OBD controls to Independent Validation is an **inference from exact integer matching** (`20 = 16 + 4`; `41 = 41`) — and both logical branches fail:
  - **If that integer-aligned split holds:** Training was within a single source (LSHTM), so the validation set cannot separate disease from source (`41/45 = 91.1%` OBD controls, only `4` same-source LSHTM controls). A zero-biology `"Source == LSHTM"` rule achieves `Sens = 100.0% (24/24)` vs `91.7% (p = 0.489)`, `Spec = 91.1% (41/45)` vs `97.8% (p = 0.361)`, and `Acc = 94.2% (65/69)` vs `95.7% (66/69, p = 1.000)`.
  - **If that split does not hold:** Zero-case OBD controls entered training alongside `23/23 (100%)` LSHTM cases, allowing the classifier to learn sample source directly.
  - **Under ANY split (assumption-free pigeonhole bound):** At least **`25/45` (`55.6%`)** (`25–41/45`) of Table 2 controls must come from zero-case OBD (`worst-case Fisher p = 8.50e-07`).
- **Sex rebalancing trap & `chrX` clusters:** Training-set sex rebalancing forces Validation ME (`n = 24`) to `91.7%–100.0%` female and Validation Controls (`n = 45`) to `68.9%–86.7%` male; live pixel audit of Figure 2 detects **`5` red marker clusters on `chrX`**.
- **Pre-split preprocessing & non-statistical supplements:** Methods places quantile normalization and `ComBat` before `createDataPartition`; `MOESM3` top-10 whole-blood markers include granulocyte/NK loci (`PADI1–4, PADI6, LILRA/B, KIR, KLRG1`); `MOESM4–6` contain zero enrichment p-values/FDRs.

### Part B — Aug 22, 2026 5-Disease Follow-Up (`PMC13540934`)

Collects **zero new clinical blood samples** (reusing the exact 2025 LSHTM-vs-OBD confounded cohort) and **zero wet-lab 3D genomics on Long COVID, PTSD, MS, or RA** (running proprietary `Orion` in silico on public GWAS filtered at `p ≤ 0.01`):

1. **Phantom Sample-Size Inflation (`108 → 177`) & `100.00%` Recycled 2025 Supplement:**
   - Live XML extraction verifies Methods describes the 2025 cohort as *"a discovery cohort of 47 patients with severe ME/CFS and 61 age-matched healthy controls, together with a separate independent validation cohort comprising 24 ME/CFS cases and 45 controls"* — double-counting the `24 + 45 = 69` Table 2 subset of `47 + 61 = 108`!
   - Cell-for-cell diff of `2026 MOESM3_ESM.xlsx` vs `2025 MOESM4_ESM.xlsx` confirms **`861 / 861 (100.00%)` identical cells** (`123 × 7`, retaining `"Table S2"` and spurious LLM-generated edges).
   - Limitations also falsely asserts STRING default `0.4` excludes text-mining/co-expression channels (STRING default `0.400` pools all 7 channels).
2. **Zero Significant Cross-Disease Overlap (`0 / 10` Pairs Above Random Chance):**
   - Across `NCBI RefSeq GRCh38.p14` (`N = 18,970` autosomal protein-coding genes, median `24.86 kb`), **`0 / 10`** disease pairs exceed uniform random overlap (`min hypergeom p = 0.237`): `ME ∩ LC19 = 4` (`6.2` uniform `p = 0.870`; `27.1` length-null = `0.15×`), `ME ∩ PTSD = 1` (`2.0` uniform / `9.2` length-null), `ME ∩ MS = 5` (`6.0` uniform), `ME ∩ RA = 8` (`10.2` uniform).
3. **Extreme Gene-Length Confounding (`p = 4.23 × 10⁻²²⁷`) & Misattributed Headline Hubs:**
   - Every single Orion disease gene set is **`2.9–4.2×` longer** than the `24.86 kb` RefSeq GRCh38.p14 genome median: Merged 5-disease (`n = 1,902`, **`85.6 kb, 3.44×, MWU p = 4.23 × 10⁻²²⁷`**; `3.88 × 10⁻²³⁰` on GENCODE v47), Shared `≥2` diseases (`175.9 kb, 7.08×, p = 3.75 × 10⁻¹¹`), 5-disease `Top200` hubs (`117.3 kb, 4.72×, p = 2.65 × 10⁻²⁵`), and 3-disease `Top50` hubs (`208.1 kb, 8.37×, p = 2.57 × 10⁻¹²`).
   - Only **`9 / 200 (4.5%)`** Top-200 hubs come from ME/CFS (`RA = 112`, `MS = 57`), and only **`9 / 200 (4.5%)`** are shared by `≥2` diseases.
   - **`0 / 10` headline "shared hubs" appear in ME/CFS Orion:** `RUNX1`, `CDH2`, `PPARGC1A`, `NRP1`, `PLCG2`, `CSMD1` (`2,060 kb`) came from **RA alone**; `PIK3C3`, `HLA-DQA2` from **MS alone**; `STAT1` from **LC19 alone**; `EGFR` from **PTSD alone**!

### Run

```bash
python episwitch-2025-3dgenome/reproduce.py
```
